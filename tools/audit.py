"""Check saved evidence against source, tasks, numerical baselines and linked files."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from hashlib import sha256
from pathlib import Path
from urllib.parse import unquote, urlsplit

import numpy as np
from benchmarks.adaptive import selection as adaptive_selection
from benchmarks.adaptive import summarize as adaptive_summary
from benchmarks.resistors import analytic
from benchmarks.return_sweep import extract_intervals, scenario, setup, summarize
from jsonschema import Draft202012Validator

from pcbphys import __version__
from pcbphys.cli import _batch
from pcbphys.compare import compare_power
from pcbphys.contract import decode, digest
from pcbphys.evaluate import Network, _code_hash
from pcbphys.geometry import prepare
from pcbphys.limits import EnclosedNetwork, compare_voltage, enclosed_ranges
from pcbphys.ranges import RangeSpec, evaluate_ranges
from pcbphys.report_schema import report_schema
from pcbphys.schema import Job, load_job
from pcbphys.tolerance import ResistorSpec, resistor_limits
from tools.candidate_replay import audit as audit_candidates
from tools.caprange_audit import audit_caprange
from tools.core_audit import audit_core
from tools.coupling_audit import audit_coupling
from tools.loads_audit import audit_loads
from tools.loop_audit import audit_loop
from tools.multilayer_audit import audit_multilayer
from tools.overview import payload
from tools.physics_audit import audit_physics
from tools.review_audit import audit_review
from tools.s4p_replay import audit as audit_s4p
from tools.si_audit import audit_si
from tools.stream_audit import audit_stream

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts"
EX = ROOT / "examples"
DOCS = ROOT / "docs"


def require(ok, label):
    if not ok:
        raise ValueError(f"Evidence check failed: {label}")


def read(path):
    return decode(path.read_bytes())


def _validator(path, schema):
    require(read(path) == schema, f"Stale schema {path.name}")
    Draft202012Validator.check_schema(schema)
    return Draft202012Validator(schema)


def _check_report(r, validator, code):
    validator.validate(r)
    body = {k: v for k, v in r.items() if k != "result_sha256"}
    require(digest(body) == r["result_sha256"], f"{r['name']} report digest")
    require(r["provenance"]["code_sha256"] == code, f"{r['name']} solver sources")
    if r["status"] == "ok":
        net = Network.from_report(r)
        rows = r["cases"]
        response = net.batch([[row["currents_a"][p] for p in net.ports] for row in rows])
        require(response.accepted.all(), f"{r['name']} accepted cases")
        np.testing.assert_allclose(response.power_w, [row["input_power_w"] for row in rows], atol=1e-14)
        np.testing.assert_allclose(
            response.observation_v,
            [[row["observation_v"][p] for p in net.observations] for row in rows],
            atol=1e-14,
        )
        require(
            response.observation_sign_resolved.tolist()
            == [[row["observation_sign_resolved"][p] for p in net.observations] for row in rows],
            f"{r['name']} polarity",
        )
    return r


def _examples(code):
    task = _validator(DOCS / "dc.schema.json", Job.model_json_schema())
    result = _validator(DOCS / "dc.result.schema.json", report_schema())
    ranges = _validator(DOCS / "dc.range.schema.json", RangeSpec.model_json_schema())
    reports = {}
    for path in sorted(EX.rglob("*.json")):
        if path.name == "batch.json" or path.relative_to(EX).parts[0] in {
            "si",
            "loop",
            "multilayer",
            "coupling",
            "board",
            "planes",
            "bounce",
            "emi",
            "devices",
            "calibration",
        }:
            continue
        task.validate(read(path))
        job = load_job(path)
        board = prepare(job, path.parent)
        require(path.stem not in reports, f"Unique task name {path.name}")
        r = _check_report(read(OUT / path.name), result, code)
        for k, v in board.hashes.items():
            require(v == r["provenance"][k], f"{path.name} {k}")
        expected = "abstain" if path.stem == "underresolved" else "ok"
        require(expected == r["status"], path.name)
        reports[path.stem] = r
    for spec in sorted((EX / "ranges").glob("*.range")):
        ranges.validate(read(spec))
        target = OUT / "ranges" / (spec.stem + ".json")
        require(evaluate_ranges(reports[spec.stem], read(spec)) == read(target), str(target))
    for pair in [("dc_via", "dc_via_shell"), ("four_wire", "four_wire_shell")]:
        a, b = [reports[name]["provenance"] for name in pair]
        require(
            a["geometry_sha256"] == b["geometry_sha256"]
            and a["protocol_sha256"] != b["protocol_sha256"],
            f"Matched geometry {pair}",
        )
    batch = read(OUT / "batch.json")
    replay = _batch(OUT / "shared_return.json", EX / "batch.json")
    require(batch.keys() == replay.keys(), "Batch shape")
    for key, value in batch.items():
        if key in {"port_v", "observation_v", "power_w", "power_interval_w", "observation_change_v"}:
            np.testing.assert_allclose(value, replay[key], atol=1e-14)
        else:
            require(value == replay[key], f"Batch {key}")
    shared = reports["shared_return"]
    html = (OUT / "index.html").read_text(encoding="utf-8")
    rendered = re.search(r"const data=(\{.*?\}), el=id=>", html)
    require(rendered and decode(rendered[1]) == payload(), "C0 overview data")
    require(
        shared["result_sha256"] in (OUT / "shared-return.html").read_text(encoding="utf-8"), "Viewer"
    )
    with np.load(OUT / "strip.npz", allow_pickle=False) as fields:
        require(
            str(fields["geometry_sha256"]) == reports["strip"]["provenance"]["geometry_sha256"], "Fields"
        )
        require(
            math.isclose(
                fields["loss_w"].sum(), reports["strip"]["cases"][0]["dissipated_w"], rel_tol=1e-8
            ),
            "Field power",
        )
    folder = OUT / "compare"
    candidates = {
        key: _check_report(read(folder / (key + ".json")), result, code)
        for key in ("strip", "constriction", "slot", "side_notch")
    }
    for decision in ("left_lower", "abstain", "equivalent"):
        saved = read(folder / ("result_" + decision + ".json"))
        reconstructed = compare_power(
            candidates["strip"], candidates["constriction"], case_id="drive", margin_w=saved["margin_w"]
        )
        require(saved == reconstructed and saved["decision"] == decision, f"Power decision {decision}")
    return reports


def _benchmarks(code, reports):
    cross = read(OUT / "crosscheck.json")
    require(cross["provenance"] == code, "FVM solver version")
    fixtures = cross["fixtures"]
    require(len(fixtures) == 4, "Four distinct plates")
    methods = {
        "fvm": max(abs(v) for row in fixtures.values() for v in row["fine_delta_percent"].values())
    }
    for name in ("pypeec", "skfem"):
        ext = read(ROOT / "benchmarks/external" / (name + ".json"))
        deviations = []
        for key, ref in fixtures.items():
            group = ext["fixtures"][key]["series"]
            require(
                len(group) == 4
                and all(
                    abs(x["current_error_rel"]) < 1e-7 and abs(x["power_error_rel"]) < 1e-7
                    for x in group
                ),
                name,
            )
            for quantity in ("drive_ohm", "transfer_ohm"):
                deviations.append(abs(group[-1][quantity] / ref["fem"][-1][quantity] - 1) * 100)
        methods[name] = max(deviations)
    require(max(methods.values()) < 0.5, "Independent plate discrepancies")
    shell = read(OUT / "shell.json")
    references = read(ROOT / "benchmarks/via3d/shell_analytic.json")
    require(
        len(shell) == 8
        and [{k: v for k, v in row.items() if k != "fem"} for row in shell] == references,
        "Independent modal data",
    )
    require(all(r["fem"][-1]["status"] == "ok" for r in shell), "Shell checks")
    shell_difference = {
        kind: max(abs(row["fem"][-1]["model_ohm"] / row[kind + "_ohm"] - 1) * 100 for row in shell)
        for kind in ("shell", "solid")
    }
    require(shell_difference["shell"] < 0.5 and shell_difference["solid"] < 2.5, "Shell reference")
    analog = read(OUT / "analog.json")["runs"]
    require(len(analog) == 5 and all(r["code_sha256"] == code for r in analog), "Analog version")
    fine = analog[-1]
    require(
        fine["status"] == "ok"
        and fine["max_h_error_uohm"] < 0.05
        and fine["max_z_error_uohm"] < 0.5
        and not fine["cases"]["minus_5nV"]["pads_sign_resolved"],
        "Signed plate check",
    )
    windings = read(OUT / "windings.json")
    summary = windings["summary"]
    require(summary["code_sha256"] == code and summary["accepted"] == summary["total"] == 9, "Windings")
    for field, metric in [
        ("fem", "fem"),
        ("baseline", "baseline"),
        ("alternate_copper", "alternate_copper"),
    ]:
        value = (
            sum(abs(r[field + "_mohm"] / r["measured_mohm"] - 1) * 100 for r in windings["results"]) / 9
        )
        require(math.isclose(value, summary[metric + "_mape_pct"], abs_tol=1e-9), f"{field} MAPE")
    sweep = read(OUT / "coupon_sweep.json")["runs"]
    require(
        len(sweep) == 9 and all(r["code_sha256"] == code and r["status"] == "ok" for r in sweep),
        "Coupon scenarios",
    )
    c0 = read(OUT / "return_sweep.json")
    require(
        all(reports["return_coupon"]["provenance"][k] == v for k, v in c0["source"].items()), "C0 input"
    )
    require(all(r["code_sha256"] == code for r in c0["runs"]), "C0 code")
    require(c0["summary"] == summarize(c0["runs"]) and c0["summary"]["status"] == "ok", "C0 sweep")
    timings = read(OUT / "throughput.json")["tasks"]
    for label, stats in timings.items():
        require(stats["result_sha256"] == reports[Path(label).name]["result_sha256"], f"Timing {label}")
    return {
        "max_abs_difference_pct": methods,
        "shell_max_abs_difference_pct": shell_difference,
        "analytical_max_h_error_uohm": fine["max_h_error_uohm"],
        "published_low_frequency_comparison": summary,
        "process_scenarios": len(sweep),
        "return_scenarios": {k: v for k, v in c0["summary"].items() if k != "matched"},
        "shared_return_timing": timings["shared_return"],
    }


def _enclosures(code, reports):
    folder = OUT / "bounds"
    spec = read(EX / "ranges/return_coupon.range")

    def item(name):
        return read(folder / (name + ".json"))

    def check(r):
        require(r["provenance"]["code_sha256"] == code, "Enclosure version")
        model = EnclosedNetwork.from_report(r)
        cases = list(r["cases"].values())
        amps = [[case["currents_a"][k] for k in model.ports] for case in cases]
        replay = model.batch(amps)
        np.testing.assert_allclose(
            replay.power_interval_w, [case["power_interval_w"] for case in cases], rtol=1e-10, atol=1e-17
        )
        for i, case in enumerate(cases):
            for k, (kind, name) in enumerate(model.columns):
                if kind == "port":
                    continue
                np.testing.assert_allclose(
                    replay.voltage_interval_v[i, k],
                    case[kind + "_interval_v"][name],
                    rtol=1e-10,
                    atol=1e-17,
                )
                require((case[kind + "_sign"][name] or 0) == replay.voltage_sign[i, k], "Enclosed sign")
                flag = (
                    "observation_width_within_tolerance"
                    if kind == "observation"
                    else "kelvin_width_within_tolerance"
                )
                require(
                    case[flag][name] == replay.voltage_width_within_tolerance[i, k], "Enclosed width"
                )

    standard = {
        "return_coupon": "return_coupon",
        "return_coupon_fine": "return_coupon",
        "return_power": "return_power",
        "return_analog": "return_analog",
        "return_opposed": "return_opposed",
        "four_wire": "four_wire",
        "four_wire_shell": "four_wire_shell",
        "strip": "strip",
        "kelvin_terminal": "kelvin",
    }
    single = ("return_power", "return_analog", "return_opposed")
    standard.update({k + "_adaptive": k for k in ("return_coupon", *single)})
    for name, source in standard.items():
        r = item(name)
        check(r)
        require(r["result_sha256"] == reports[source]["result_sha256"], "Enclosure parent " + name)
        require(r["provenance"] == reports[source]["provenance"], "Enclosure provenance " + name)
        require(r["extra_levels"] == int(name.endswith("_fine")), "Enclosure refinement")
        if name.endswith("_adaptive"):
            require(
                r["method"] == "p2_hybrid_bdm1" and r["checks"]["completed_steps"] == 8,
                "Adaptive enclosure " + name,
            )
            if source in single:
                require(
                    all(r["cases"]["forward"]["observation_width_within_tolerance"].values()),
                    "Single-source interval widths " + name,
                )
                for k, interval in r["cases"]["forward"]["observation_interval_v"].items():
                    lo, hi = item(source)["cases"]["forward"]["observation_interval_v"][k]
                    require(lo < interval[0] < interval[1] < hi, "Single-source refinement " + name)
    for port in ("power", "analog", "opposed"):
        cases = item("return_" + port)["cases"]
        remote, local = (cases["forward"]["observation_interval_v"][k] for k in ("remote", "local"))
        for k, interval in (("remote", remote), ("local", local)):
            np.testing.assert_allclose(
                cases["reverse"]["observation_interval_v"][k],
                -np.array(interval[::-1]),
                atol=1e-16,
                rtol=1e-10,
            )
        if port == "opposed":
            require(local[1] < remote[0] < remote[1] < 0, "Single-source C0 reversed ranking")
        else:
            require(remote[0] > max(map(abs, local)), "Single-source C0 local magnitude")
            require(local[1] < 0 if port == "power" else local[0] > 0, "Single-source C0 sign")
    a, b = item("return_coupon"), item("return_coupon_fine")
    for key in ("lower_ohm", "upper_ohm"):
        delta = np.array(b[key]) - np.array(a[key])
        sign = 1 if key.startswith("lower") else -1
        require(np.linalg.eigvalsh(sign * delta).min() >= -1e-13, "C0 enclosure tightened")
    adaptive = item("return_coupon_adaptive")
    for x, suffix in [(a, ""), (b, "_fine"), (adaptive, "_adaptive")]:
        require(item("return_limits" + suffix) == enclosed_ranges(x, spec), "C0 budget " + suffix)
    tighter = read(EX / "ranges/return_coupon.range")
    tighter["targets"][1]["limit_v"] = 6e-6
    require(item("return_limits_6uv") == enclosed_ranges(b, tighter), "C0 ambiguous budget")
    resolved = enclosed_ranges(adaptive, tighter)
    require(
        item("return_limits_6uv_adaptive") == resolved
        and resolved["targets"][1]["budget"] == "exceeded"
        and all(t["width_check"]["status"] == "within" for t in resolved["targets"]),
        "C0 continuous-box accuracy and stricter decision",
    )
    require(adaptive["cases"]["balanced"]["observation_sign"]["local"] is None, "Adaptive near zero")
    require(item("batch") == _batch(folder / "return_coupon.json", EX / "batch.json"), "Interval batch")
    axial, wall = (
        item(k)["cases"]["all_forward"]["observation_interval_v"]["B"]
        for k in ("four_wire", "four_wire_shell")
    )
    require(axial[1] < wall[0], "D0 model distinction")
    record = read(OUT / "return_sweep.json")
    require(record["range"] == spec, "Current box")
    all_rows = item("c0_scenarios")
    source = setup().job
    ambiguous = {}
    for row, r in zip(record["runs"], all_rows, strict=True):
        check(r)
        board = prepare(scenario(source, row["neck_mm"], row["top_copper_um"], row["contact"]))
        require(
            all(r["provenance"][k] == v == row[k] for k, v in board.hashes.items()), "Scenario inputs"
        )
        require(r["result_sha256"] == row["result_sha256"] and r["extra_levels"] == 0, "Scenario report")
        require(all(row[k] == v for k, v in extract_intervals(r, spec).items()), "Scenario interval")
        if row["top_copper_um"] == 35 and row["contact"] == "ideal_pad":
            require(r == item("c0_width_" + str(row["neck_mm"])), "Width snapshot")
        if "undecided" in row["budgets"].values():
            ambiguous[row["enclosure_sha256"]] = row
    refined = item("c0_refinements")
    for short, full in zip(record["refinements"], refined, strict=True):
        require(short == {k: v for k, v in full.items() if k != "enclosure"}, "Refinement summary")
        old = ambiguous.pop(short["coarse_enclosure_sha256"])
        r = full["enclosure"]
        check(r)
        require(
            r["result_sha256"] == old["result_sha256"] and r["extra_levels"] == 1, "Refinement inputs"
        )
        new = extract_intervals(r, spec)
        for k in ("budgets", "worst_abs_uv"):
            require(
                new[k] == short["refined_" + k] and old[k] == short["original_" + k],
                "C0 one-level upgrade",
            )
        require("undecided" not in new["budgets"].values(), "Refined C0 budgets")
    require(not ambiguous and len(refined) == 3, "C0 refinement coverage")
    for margin, status in [(1, "abstain"), (5, "ok")]:
        result = compare_voltage(item("c0_width_1"), item("c0_width_3"), spec, margin_v=margin * 1e-6)
        require(
            result == item(f"compare_{margin}uv") and result["status"] == status, "Margin comparison"
        )
    bench = read(OUT / "throughput.json")["return_coupon"]
    extra = bench["adaptive"]
    require(
        extra["enclosure_sha256"] == adaptive["enclosure_sha256"]
        and extra["range_sha256"] == resolved["range_sha256"]
        and extra["interval_batch"]["all_observation_widths_within_tolerance"] == 100000,
        "C0 adaptive benchmark",
    )
    high = item("c0_adaptive")
    eligible = adaptive_selection()
    require(len(eligible) == len(high) == 45, "Adaptive sweep selection")
    for r in high:
        check(r)
    summary = adaptive_summary(eligible, high, spec)
    require(summary == item("adaptive_summary"), "Adaptive paired results")
    require(
        summary["summary"]["both_widths_after_subdivision"] == 45
        and summary["summary"]["paired_decisions"]
        == {"remote": {"right_lower": 15}, "local": {"equivalent": 15}},
        "Adaptive interval coverage and decisions",
    )
    require(
        bench["enclosure_sha256"] == a["enclosure_sha256"]
        and bench["range_sha256"] == item("return_limits")["range_sha256"],
        "C0 timing",
    )
    return {
        "examples": list(standard),
        "scenarios": len(all_rows),
        "additional_refinements": len(refined),
        "adaptive_sweep": summary["summary"],
        "comparison_margins_uv": [1, 5],
        "return_coupon_timing": bench,
    }


def _resistors(code, reports):
    example = read(EX / "ranges/bridge.resistance")
    _validator(DOCS / "dc.resistance.schema.json", ResistorSpec.model_json_schema()).validate(example)
    folder = OUT / "bounds"
    basis = read(folder / "bridge_basis.json")
    limits = read(folder / "bridge_limits.json")
    require(
        basis["original_input_sha256"] == reports["bridge"]["provenance"]["input_sha256"],
        "Bridge origins",
    )
    require(limits == resistor_limits(basis, example), "Bridge reduction")
    data = read(folder / "resistor_check.json")
    require(data["code_sha256"] == code and len(data["bridge_fresh_solves"]) == 7, "Bridge direct check")
    for row in data["bridge_fresh_solves"]:
        v = analytic(row["resistance_ohm"]["RA"], row["resistance_ohm"]["RB"], 2.0)
        np.testing.assert_allclose(v, row["direct_voltage_v"], rtol=0, atol=1e-13)
        require(v == row["analytic_voltage_v"], "Bridge reference")
        if row["corner_intervals_v"]:
            for x, (a, b) in zip(v, row["corner_intervals_v"], strict=True):
                require(a <= abs(x) <= b, "Independent bridge reference inside interval")
    control = data["device_only_control"]
    sheet = ROOT / "validation/results/kelvin.csv"
    require(sha256(sheet.read_bytes()).hexdigest() == control["table_sha256"], "Shunt data source")
    result = control["limits"]
    require(
        result == resistor_limits(control["basis"], result["specification"]),
        "Ideal device-only calculation",
    )
    low, high = control["ideal_outer_interval_mv"]
    np.testing.assert_allclose(
        [low, high], np.array(result["targets"][0]["signed_outer_interval_v"]) * 1e3, rtol=1e-13
    )
    with sheet.open("r", encoding="utf-8-sig", newline="") as src:
        for raw, stored in zip(csv.DictReader(src), control["readings"], strict=True):
            require(
                raw["footprint"] == stored["footprint"]
                and raw["sense"] == stored["sense"]
                and float(raw["observed_mV"]) == stored["published_mv"],
                "Published shunt table",
            )
    n = sum(not low <= r["published_mv"] <= high for r in control["readings"])
    elapsed = read(OUT / "throughput.json")["resistor_bridge"]
    require(
        elapsed["basis_sha256"] == basis["basis_sha256"]
        and elapsed["evaluation_sha256"] == limits["evaluation_sha256"],
        "Resistor timing",
    )
    require(
        n == control["outside_count"] == 8 and len(control["readings"]) == 10, "Published shunt control"
    )
    return {
        "bridge_worst_abs_v": limits["targets"][0]["worst_abs_interval_v"],
        "direct_checks": len(data["bridge_fresh_solves"]),
        "outside_ideal_shunt_range": n,
    }


def _c0_solid(reports):
    path = ROOT / "benchmarks/external/c0_solid.json"
    data = read(path)
    for label, source in {
        "script": path.with_suffix(".py"),
        "spec": EX / "return_coupon/return_coupon.json",
        "board": EX / "return_coupon/return_coupon.kicad_pcb",
        "sheet_report": OUT / "return_coupon.json",
    }.items():
        require(sha256(source.read_bytes()).hexdigest() == data["files_sha256"][label], "C0 3D " + label)
    reference = reports["return_coupon"]
    for key in ("h_ohm", "z_ohm"):
        require(reference[key] == data["sheet_report"][key], "C0 3D paired input " + key)
    require(
        data["direct_modal_check"]["checks"]["max_direct_prism_difference_v"] < 1e-12,
        "3D modal reduction",
    )
    levels = data["levels"]
    require(len(levels) == 4, "C0 3D mesh levels")
    for row in levels:
        c = row["solid"]["checks"]
        require(
            max(
                c["max_terminal_error_a"],
                c["max_power_mismatch_relative"],
                c["max_interior_and_bottom_residual_a"],
            )
            < 1e-7,
            "C0 3D balance",
        )
        require(
            math.isclose(row["mesh"]["integrated_area_mm2"], data["copper_area_mm2"], rel_tol=1e-8),
            "3D input area",
        )
        dz = np.asarray(row["solid"]["z_ohm"]) - np.asarray(row["paired_sheet"]["z_ohm"])
        require(np.linalg.eigvalsh(dz).min() > 0, "Top contact vs volume constraints")
        for label, amps in data["cases_a"].items():
            calc = np.array(row["solid"]["h_ohm"]) @ amps * 1e6
            np.testing.assert_allclose(calc, row["solid"]["observations_uv"][label], atol=1e-11)
    values = levels[-1]["solid"]["observations_uv"]
    require(
        values["power_only"][1] < 0 < values["analog_only"][1]
        and abs(values["opposed"][0]) < abs(values["opposed"][1]),
        "3D ordering",
    )
    balanced = [x["solid"]["observations_uv"]["balanced"][1] for x in levels]
    require(min(balanced) < 0 < max(balanced), "3D cancellation")
    fine = read(OUT / "bounds/return_coupon_fine.json")
    deviations = []
    for key in ("power_only", "analog_only", "opposed"):
        for i, name in enumerate(("remote", "local")):
            value = values[key][i]
            lo, hi = fine["cases"][key]["observation_interval_v"][name]
            require(lo * 1e6 <= value <= hi * 1e6, "C0 selected solid result inside sheet bracket")
            ref = data["sheet_report"]["observations_uv"][key][i]
            deviations.append(abs(value / ref - 1) * 100)
    return {
        "levels": len(levels),
        "fine_volume_nodes": levels[-1]["mesh"]["volume_nodes"],
        "six_readings_max_relative_difference_pct": max(deviations),
        "balanced_local_uv": balanced,
        "solid_observations_uv": values,
    }


def _c0_quadratic():
    path = ROOT / "benchmarks/external/c0_quadratic.json"
    data = read(path)
    for label, source in {
        "script": path.with_suffix(".py"),
        "c0_solid": path.with_name("c0_solid.py"),
        "spec": EX / "return_coupon/return_coupon.json",
        "board": EX / "return_coupon/return_coupon.kicad_pcb",
    }.items():
        require(sha256(source.read_bytes()).hexdigest() == data["files_sha256"][label], "C0 P2 " + label)
    previous = read(path.with_name("c0_solid.json"))
    require(
        data["cases_a"] == previous["cases_a"]
        and math.isclose(data["copper_area_mm2"], previous["copper_area_mm2"], rel_tol=1e-10),
        "Independent P2 board and drives",
    )
    require(
        data["direct_modal_check"]["checks"]["max_direct_prism_difference_v"] < 1e-12,
        "C0 P2 direct prism comparison",
    )
    records = data["levels"]
    require(len(records) == 4, "C0 P2 levels")
    for row in records:
        require(
            math.isclose(row["mesh"]["copper_area_mm2"], data["copper_area_mm2"], rel_tol=1e-9),
            "P2 triangulation",
        )
        for kind in ("paired_sheet", "solid"):
            r = row[kind]
            for name, vector in data["cases_a"].items():
                np.testing.assert_allclose(
                    np.array(r["h_ohm"]) @ vector * 1e6,
                    r["observations_uv"][name],
                    rtol=1e-10,
                    atol=1e-11,
                )
            require(
                max(abs(v) for k, v in r["checks"].items() if k.startswith("max_")) < 1e-7,
                "P2 contact and energy residuals",
            )
    high = read(OUT / "bounds/return_coupon_adaptive.json")
    newer = records[-1]["solid"]["observations_uv"]
    older = previous["levels"][-1]["solid"]["observations_uv"]
    errors = []
    misses = []
    for case in ("power_only", "analog_only", "opposed"):
        for i, key in enumerate(("remote", "local")):
            lo, hi = np.asarray(high["cases"][case]["observation_interval_v"][key]) * 1e6
            require(lo <= newer[case][i] <= hi, "P2 solid outside paired adaptive interval")
            if not lo <= older[case][i] <= hi:
                misses.append([case, key])
            errors.append(abs((lo + hi) / 2 - newer[case][i]) * 1000)
    balanced = [row["solid"]["observations_uv"]["balanced"][1] for row in records]
    require(min(balanced) < 0 < max(balanced) and max(errors) < 1.0, "P2 polarity and differences")
    require(misses == [["power_only", "remote"], ["analog_only", "remote"]], "Earlier P1 limitations")
    return {
        "volume_dofs": records[-1]["mesh"]["volume_dofs"],
        "levels": len(records),
        "six_readings_max_abs_difference_from_adaptive_midpoint_nv": max(errors),
        "p1_outside_adaptive_intervals": misses,
        "balanced_local_uv": balanced,
        "solid_observations_uv": newer,
    }


def local_links():
    files = [
        ROOT / "README.md",
        ROOT / "README.en.md",
        ROOT / "GUIDE.md",
        ROOT / "THIRD_PARTY.md",
        ROOT / "CONTRIBUTING.md",
        *(ROOT / "docs").glob("*.md"),
        *EX.rglob("*.md"),
        *(ROOT / "validation").rglob("*.md"),
    ]
    count = 0
    for path in files:
        for url in re.findall(r"\[[^\]\n]*\]\(([^)\s]+)\)", path.read_text(encoding="utf-8")):
            parsed = urlsplit(url)
            if parsed.scheme or not parsed.path:
                continue
            dest = (path.parent / unquote(parsed.path)).resolve()
            require(dest.is_relative_to(ROOT) and dest.exists(), f"{path.name} -> {url}")
            count += 1
    return count


def audit():
    code = _code_hash()
    examples = _examples(code)
    drc = {}
    for path in [
        EX / "coupon/four_wire.drc-report",
        OUT / "dc-via-drc.json",
        *sorted((EX / "return_coupon").glob("*.drc-report")),
    ]:
        d = read(path)
        require(not d["unconnected_items"] and not d["violations"], str(path))
        drc[d["source"]] = d["kicad_version"]
    return {
        "format": "pcbphys.audit/1",
        "status": "ok",
        "version": __version__,
        "code_sha256": code,
        **audit_si(),
        **audit_loop(),
        **audit_stream(),
        **audit_caprange(),
        **audit_multilayer(),
        **audit_coupling(),
        **audit_candidates(),
        **audit_loads(),
        **audit_s4p(),
        **audit_review(),
        **audit_core(),
        **audit_physics(),
        "examples": {key: r["status"] for key, r in examples.items()},
        "drc_saved_reports": drc,
        "benchmarks": _benchmarks(code, examples),
        "enclosures": _enclosures(code, examples),
        "resistor_sweep": _resistors(code, examples),
        "return_top_contact_3d": _c0_solid(examples),
        "return_top_contact_3d_p2": _c0_quadratic(),
        "local_markdown_links": local_links(),
        "hardware_validation": "not_established",
        "scope": "Saved numerical evidence and file consistency. No fabrication or measurement.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", type=Path)
    args = parser.parse_args()
    data = json.dumps(audit(), indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if args.o:
        args.o.write_text(data, encoding="utf-8")
    else:
        print(data)


if __name__ == "__main__":
    main()
