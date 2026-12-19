"""Audit local results, independent comparisons and raw U/I traces offline."""

from __future__ import annotations

import math
from hashlib import sha256

import numpy as np
from benchmarks import loop_fullwave as fw
from benchmarks import loop_population, loop_pulse, loop_reference, loop_tail, loop_throughput, loop_vna
from jsonschema import Draft202012Validator

from pcbphys import __version__
from pcbphys.contract import decode, digest
from pcbphys.loops.evaluate import evaluate, loop_code_hash, verify_result
from pcbphys.loops.observe import observe, read_s2p
from pcbphys.loops.schema import BatchSpec, CompareSpec, load_job, schema_for
from pcbphys.loops.variants import compare
from tools.loop_lab import Trial
from tools.loop_replay import (
    EX,
    OUT,
    REF,
    REFUSE,
    ROOT,
    SCHEMAS,
    SINGLE_PAGES,
    TRIALS,
    read,
    tasks,
    viewer_data,
)
from tools.loop_report import render


def require(condition, label):
    if not condition:
        raise ValueError("Loop evidence check failed: " + label)


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def _hash(row, code, name):
    require(
        row["provenance"]["version"] == __version__ and row["provenance"]["code_sha256"] == code,
        name + " source",
    )
    require(row["hardware_validation"] == "not_established", name + " evidence class")
    require(
        row["result_sha256"] == digest({k: v for k, v in row.items() if k != "result_sha256"}),
        name + " result hash",
    )


def _same(a, b, where):
    """Tolerate BLAS roundoff on independently recomputed arrays only."""
    if isinstance(a, dict):
        require(a.keys() == b.keys(), where + " fields")
        for k in a:
            _same(a[k], b[k], where + "." + k)
    elif isinstance(a, list):
        require(len(a) == len(b), where + " length")
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            _same(x, y, where + "." + str(i))
    elif isinstance(a, float):
        require(math.isclose(a, b, rel_tol=1e-7, abs_tol=2e-9), where + " replay")
    else:
        require(a == b, where + " value")


def _reports(code, validators):
    results = {}
    for path in tasks():
        validators["task"].validate(read(path))
        job = load_job(path)
        row = read(OUT / path.name)
        validators["result"].validate(row)
        _hash(row, code, path.stem)
        require(row["specification"] == job.model_dump(), path.stem + " input")
        verify_result(row, accepted=path.stem not in REFUSE)
        if hasattr(job.geometry, "path"):
            require(
                row["geometry"]["board_sha256"] == file_hash(EX / job.geometry.path),
                path.stem + " board",
            )
        if path.stem in REFUSE:
            require(
                row["quality"]["reasons"] == [REFUSE[path.stem]]
                and row["metrics"] is None
                and row["fields"] is None,
                path.stem + " abstention",
            )
        else:
            m = row["metrics"]
            q = row["quality"]
            require(
                q["max_relative_change"] <= job.settings.relative_change
                and q["max_fraction_change"] <= job.settings.fraction_change
                and q["electrical_length"] <= 0.05,
                path.stem + " gate",
            )
            if m["quantity"] == "slot_excess_nh":
                if path.stem == "slot-solid":
                    require(m["value_nh"] == 0 and m["negative_fraction"] is None, "control")
                else:
                    f = row["fields"]
                    s = row["resolved"]["aperture"]
                    x = np.asarray(f["x_mm"])
                    y = np.asarray(f["y_mm"])
                    g = np.asarray(f["return_cumulative"])
                    mask = (x[:, None] <= s["along_mm"] / 2 + 1e-9) & (
                        abs(y[None, :] - s["offset_mm"]) <= s["across_mm"] / 2 + 1e-9
                    )
                    require(
                        g.shape == (len(x), len(y))
                        and np.all(np.diff(x) > 0)
                        and np.all(np.diff(y) > 0),
                        path.stem + " axes",
                    )
                    np.testing.assert_allclose(g[mask], m["negative_fraction"], atol=1e-9)
                    np.testing.assert_allclose(g[:, -1] - g[:, 0], 1.0, atol=1e-11)
                    require(
                        abs(m["negative_fraction"] + m["positive_fraction"] - 1) < 1e-10,
                        path.stem + " current",
                    )
            else:
                split = m["return_fractions"]
                require(abs(sum(split.values()) - 1) < 1e-10, path.stem + " bonded return")
                density = row["fields"]["signed_current_per_rad"]
                wire = row["resolved"]["signal"]["id"]
                require(set(density) == set(split) | {wire}, path.stem + " identifiers")
                for name, v in density.items():
                    require(
                        abs(2 * np.pi * np.mean(v) - (1 if name == wire else -split[name])) < 1e-10,
                        path.stem + " angular integral",
                    )
            np.testing.assert_allclose(
                m["sensitivity"]["reactance_ohm"],
                2 * np.pi * job.test_frequency_hz * m["value_nh"] * 1e-9,
                atol=1e-12,
            )
        results[path.stem] = row
    require(
        len(results) == 12
        and {p.stem for p in EX.glob("*.json")} == set(results) | set(TRIALS) | {"batch"},
        "examples",
    )
    require(
        results["slot"]["geometry"]["board_sha256"]
        == read(OUT.parent / "si/split.json")["geometry"]["board_sha256"],
        "identical split board",
    )
    return results


def _variants(code, validators, results):
    decisions = {}
    for label, (a, b, answer) in TRIALS.items():
        spec = read(EX / (label + ".json"))
        validators["compare"].validate(spec)
        saved = read(OUT / (label + ".json"))
        _hash(saved, code, label)
        rerun = compare(
            load_job(EX / (a + ".json")), load_job(EX / (b + ".json")), spec, base_dirs=(EX, EX)
        )
        require(
            saved["decision"] == rerun["decision"] == answer
            and saved["inputs"]["spec"] == CompareSpec.model_validate(spec).model_dump(),
            label + " decision",
        )
        require(
            saved["inputs"] == rerun["inputs"]
            and saved["provenance"]["input_sha256"] == digest(saved["inputs"]),
            label + " input pair",
        )
        for k in ("left_geometry", "right_geometry", "rows", "status", "reason"):
            _same(saved[k], rerun[k], label + " " + k)
        decisions[label] = answer
    request = read(EX / "batch.json")
    validators["batch"].validate(request)
    spec = BatchSpec.model_validate(request)
    group = read(OUT / "batch.json")
    _hash(group, code, "batch")
    ordered = [results[case.path.removesuffix(".json")] for case in spec.cases]
    inputs = {"spec": request, "tasks": [r["specification"] for r in ordered]}
    require(
        group["spec"] == request and group["provenance"]["input_sha256"] == digest(inputs),
        "batch inputs",
    )
    require(
        group["status"] == "abstain"
        and group["accepted"] == 9
        and group["total"] == 12
        and group["coverage"] == 0.75,
        "coverage",
    )
    for case, row, result in zip(spec.cases, group["rows"], ordered, strict=True):
        require(
            case.id == row["id"] and row["board_sha256"] == result["geometry"].get("board_sha256"),
            "batch case",
        )
        require(all(result[k] == row[k] for k in ("status", "quality", "metrics")), "batch metrics")
        subset = {**result, "fields": None}
        subset.pop("result_sha256")
        require(digest(subset) == row["result_sha256"], case.id + " scalar report")
    return decisions


def _independent(code):
    source = read(REF / "independent.json")
    require(
        source["processor_sha256"] == fw.sha(loop_reference.__file__) and source["code_sha256"] == code,
        "independent scripts",
    )
    require(
        len(source["slots"]) == 3 and len(source["barrels"]) == 5 and len(source["bipolar"]) == 5,
        "independent coverage",
    )
    panel = []
    posts = []
    for k, row in source["slots"].items():
        a, b = row["stream"], row["collocation"]
        require(
            [r["order"] for r in a] == [6, 12, 20] and [r["n"] for r in b] == [6, 10, 16],
            k + " refinement",
        )
        require(all(r["energy_decrease_nh"] >= -1e-12 for r in a), k + " mobile trace energy")
        diff = a[-1]["frozen_trace_nh"] / b[-1]["frozen_trace_nh"] - 1
        line = row["straight"]
        require(
            abs(diff) < 0.003
            and abs(diff - row["relative_difference_frozen"]) < 1e-12
            and abs(a[-1]["negative_fraction"] - b[-1]["negative_fraction"]) < 0.001
            and line["max_fraction_difference"] < 1e-4,
            k + " panel agreement",
        )
        require(abs(line["pulse_nh_per_mm"] / line["spectral_nh_per_mm"] - 1) < 1e-4, k + " line")
        panel.append(abs(diff))
    for k, row in source["barrels"].items():
        diff = row["fourier"]["section_nh"] / row["collocation"][-1]["section_nh"] - 1
        require(
            abs(diff) < 1e-8
            and row["max_fraction_difference"] < 1e-8
            and row["collocation"][-1]["surface_relative"] < 1e-6,
            k + " line sources",
        )
        posts.append(abs(diff))
    _same(source["bipolar"], loop_reference._bipolar(), "unequal cylinders")
    return {
        "max_panel_relative_difference_frozen": max(panel),
        "max_post_relative_difference": max(posts),
    }


def _em(code, validators):
    data = read(REF / "fullwave.json")
    require(data["code_sha256"] == code and data["processor_sha256"] == fw.sha(fw.__file__), "EM source")
    # Includes XML, actual probe clocks, per-file hashes, transforms, sensitivity and comparisons.
    check = fw.evaluate()
    _same(data, check, "EM")
    slot = data["slot"]["cases"]
    controls = data["slot"]["controls"]
    require(
        len(slot) == 7
        and controls["slot_reduction_fdtd_nh"] > 0
        and controls["slot_reduction_fast_nh"] > 0,
        "short slot trend",
    )
    require(max(x["max_window_change_nh"] for x in slot.values()) < 0.01, "slot window spread")
    reference = OUT / "observation"
    req = read(reference / "manifest.json")
    validators["observe"].validate(req)
    result = read(reference / "result.json")
    _hash(result, code, "observation")
    require(
        result["specification"] == req and req["provenance"] == "numerical" and result["status"] == "ok",
        "numerical S2P replay",
    )
    baseline = read(OUT / "slot-control.json")
    fresh = observe(baseline, req, base_dir=reference)
    _same(result["quality"], fresh["quality"], "observation checks")
    _same(result["metrics"], fresh["metrics"], "observation metrics")
    for side, key in (("left", "two_port_slot"), ("right", "two_port_solid")):
        src = req["pairs"][0][side]
        f, s, r = read_s2p(reference / src["path"], src["sha256"])
        _, probes, _ = fw.read_case(REF / "fdtd", key)
        port = fw.scattering(fw.transform(probes, 2j * np.pi * f))
        require(r == 50.0 and len(f) == 21, "S2P grid")
        for i, j in ((0, 0), (1, 1), (1, 0), (0, 1)):
            v = np.array(port["s11" if i == j else "s21"])
            np.testing.assert_allclose(s[:, i, j], v[:, 0] + 1j * v[:, 1], atol=1e-10, rtol=1e-10)
    require(
        abs(result["metrics"]["observed_delta_nh"] - slot["two_port"]["excess_nh"]) < 0.001,
        "odd impedance normalization",
    )
    return {
        "slot_runs": 2 * len(slot),
        "stepped_coupon_runs": 2 * len(data["holdout"]["cases"]),
        "stepped_coupon": {k: v for k, v in data["holdout"].items() if k != "cases"},
        "stepped_excess_nh": {k: v["excess_nh"] for k, v in data["holdout"]["cases"].items()},
        "via_runs": sum(len(v["cases"]) for v in data["via"]["levels"].values()),
        "slot_controls": controls,
        "via_controls": data["via"]["controls"],
        "observation": result["metrics"],
    }


def _pulse_check(code):
    data = read(REF / "pulse.json")
    require(
        data["code_sha256"] == code and data["processor_sha256"] == fw.sha(loop_pulse.__file__),
        "pulse processor",
    )
    _same(data, loop_pulse.evaluate(), "pulse")
    require(len(data["cases"]) == 8 and len(data["changes"]) == 6, "pulse cases")
    extended = read(REF / "tail.json")
    _same(extended, loop_tail.evaluate(), "extended time record")
    _same(extended["parent_moment_nh"], data["changes"]["uniform"]["moment_nh"], "parent pulse")
    require(
        extended["hardware_validation"] == "not_established" and extended["common_end_ns"] > 10,
        "tail run scope",
    )
    return {
        "runs": len(data["cases"]),
        "extended_uniform_runs": len(extended["fixtures"]),
        "extended_moment_change_nh": extended["moment_drift_nh"],
        "extended_frequency_change_nh": extended["frequency_drift_nh"],
        "before_time_cap": sum(r["reference"]["stop"] == "before_cap" for r in data["cases"].values()),
        "max_method_change_nh": max(c["max_method_change_nh"] for c in data["changes"].values()),
        "max_cross_pulse_change_nh": max(
            abs(c["moment_minus_short_pulse_nh"]) for c in data["changes"].values()
        ),
        "within_repeatability_target": {
            k: r["within_repeatability_target"] for k, r in data["changes"].items()
        },
    }


def _measured_lines(code):
    data = read(REF / "vna-lines.json")
    require(
        data["code_sha256"] == code
        and data["processor_sha256"] == fw.sha(loop_vna.__file__)
        and data["evidence"] == "measured_uniform_lines_only"
        and data["hardware_validation"] == "not_established",
        "VNA evidence scope",
    )
    require(
        data["calibration_lengths_mm"] == [0.0, 2.5, 50.0]
        and data["held_out_lengths_mm"] == [15.0, 10.0]
        and set(data["calibrations"]) == {"TUG", "NIST"},
        "VNA calibration split",
    )
    # Includes source hashes from the published kit, fresh calibrations and fits.
    _same(data, loop_vna.evaluate(), "VNA")
    matched = data["matched_control"]
    require(
        all(abs(matched[k] - 30.0) < 1e-5 for k in ("odd_ps", "forward_ps", "chain_ps")),
        "matched line scale",
    )
    summary = {}
    for label, item in data["calibrations"].items():
        d = {k: v["intercept_ps"] for k, v in item["fits"].items()}
        require(
            abs(d["odd"] - d["reflection_effect"] - d["zero_reflection_diagnostic"]) < 1e-10
            and abs(d["odd"] - d["chain_eigenphase"] - item["odd_minus_chain_ps"]) < 1e-10,
            label + " reflection diagnostic",
        )
        summary[label] = d
    return summary


def _survey(code):
    record = read(REF / "survey.json")
    jobs = list(loop_population.tasks())
    rows = record["rows"]
    require(
        record["evidence"] == "deterministic_numerical_challenge_only"
        and record["hardware_validation"] == "not_established"
        and record["code_sha256"] == code
        and record["processor_sha256"] == fw.sha(loop_population.__file__)
        and record["collocation_sha256"] == fw.sha(loop_reference.__file__)
        and record["inputs_sha256"] == digest([job.model_dump() for job in jobs])
        and len(rows) == len(jobs) == 112,
        "survey identity",
    )
    retries = record["retries"]
    eligible = {j.name for j, r in zip(jobs, rows, strict=True) if r["status"] == "abstain"}
    require(set(retries) == eligible, "survey retry set")
    cases = list(zip(jobs, rows, strict=True))
    cases.extend((loop_population.retry_job(j), retries[j.name]) for j in jobs if j.name in eligible)
    for job, row in cases:
        g = job.geometry
        require(row["input"] == job.model_dump(), job.name + " survey task")
        result = evaluate(job, g, {"type": "explicit"})
        retry = job.settings.refine_on_failure
        if retry:
            _same(row["refinement"], result["quality"]["refinement"], job.name + " refinement")
        require(
            row["status"] == result["status"] and row["reasons"] == result["quality"]["reasons"],
            job.name + " survey gate",
        )
        if row["status"] == "abstain":
            keys = {"input", "status", "reasons"}
            if retry:
                keys.add("refinement")
            require(set(row) == keys and row["reasons"], "survey abstention")
            continue
        _same(
            row["numerical_changes"],
            {k: result["quality"][k] for k in ("max_fraction_change", "max_relative_change")},
            job.name + " survey quality",
        )
        m = result["metrics"]
        for key in ("slot",) if g.kind == "slot" else ("barrel", "aperture"):
            sample = row[key]
            primary = m if key != "aperture" else m["alternative_aperture_source"]
            reference = sample["reference"]
            if key == "slot":
                method = "higher_order"
                fractions = [m["negative_fraction"], m["positive_fraction"]]
                expected = [(28, 3.0), (32, 4.5)] if retry else [(20, 3.0), (24, 4.5)]
                require(
                    [(v["order"], v["extent"]) for v in reference] == expected,
                    job.name + " survey grid",
                )
            else:
                method = "circle_collocation"
                fractions = [primary["return_fractions"][v.id] for v in g.returns]
                resolved = loop_population.compare(sample["primary"], reference[:2], method)[
                    "reference_resolved"
                ]
                require(
                    [v["sources_per_circle"] for v in reference]
                    == ([32, 64] if resolved else [32, 64, 96, 128]),
                    job.name + " survey sources",
                )
            require(
                all(t["inductance_nh"] > 0 and abs(sum(t["fractions"]) - 1) < 1e-9 for t in reference),
                job.name + " survey conservation",
            )
            _same(
                sample["primary"],
                {"inductance_nh": primary["value_nh"], "fractions": fractions},
                job.name + " survey model",
            )
            _same(
                sample,
                loop_population.compare(sample["primary"], reference, method),
                job.name + " survey statistic",
            )
    _same(record["summary"], loop_population.summarize(rows), "survey summary")
    final = loop_population.with_retries(rows, retries)
    _same(record["summary_after_refinement"], loop_population.summarize(final), "refined survey summary")
    return {"default": record["summary"], "refined": record["summary_after_refinement"]}


def _timing(code, results):
    data = read(OUT / "timing.json")
    require(
        data["code_sha256"] == code and data["script_sha256"] == fw.sha(loop_throughput.__file__),
        "timing code",
    )
    ms = {}
    for label, stats in data["boards"].items():
        for mode, values in stats.items():
            r = {**results[label], "fields": None}
            r.pop("result_sha256")
            require(values["result_sha256"] == digest(r), label + " timing task")
            ms[label + "_" + mode] = values
    for kind, count in [("slot", 8), ("via", 100)]:
        values = data["batches"][kind]
        require(
            values["distinct_geometries"] == count
            and digest(loop_throughput.jobs(kind, count)) == values["tasks_sha256"],
            kind + " timing variants",
        )
        ms[kind + "_batch"] = values
    for label, v in ms.items():
        require(
            0 < v["min_ms"] <= v["median_ms"] <= v["max_ms"] and v["repetitions"] >= 5, label + " timing"
        )
    return {label: values["median_ms"] for label, values in ms.items()}


def audit_loop():
    code = loop_code_hash()
    trial = Trial.model_json_schema()
    Draft202012Validator.check_schema(trial)
    require(trial == read(ROOT / "docs/loop.trial.schema.json"), "trial schema")
    template_plan = read(ROOT / "docs/loop-trial.example.json")
    Draft202012Validator(trial).validate(template_plan)
    require(Trial.model_validate(template_plan).provenance == "numerical", "trial classification")
    validators = {}
    for kind in SCHEMAS:
        schema = schema_for(kind)
        Draft202012Validator.check_schema(schema)
        require(read(ROOT / f"docs/loop.{kind}.schema.json") == schema, kind + " schema")
        validators[kind] = Draft202012Validator(schema)
    results = _reports(code, validators)
    decisions = _variants(code, validators, results)
    independent = _independent(code)
    fullwave = _em(code, validators)
    pulses = _pulse_check(code)
    measured_lines = _measured_lines(code)
    survey = _survey(code)
    timing = _timing(code, results)
    template = (ROOT / "tools/loop_viewer.template.html").read_text(encoding="utf-8")
    head, tail = template.split("@@LOOP_DATA@@")
    page = (OUT / "index.html").read_text(encoding="utf-8")
    require(page.startswith(head) and page.endswith(tail), "viewer template")
    require(decode(page[len(head) : -len(tail)]) == viewer_data(), "viewer data")
    single_pages = {}
    for name in SINGLE_PAGES:
        path = OUT / "reports" / (name + ".html")
        require(path.read_text(encoding="utf-8") == render(results[name]), "single report " + name)
        single_pages[name] = file_hash(path)
    return {
        "loop_code_sha256": code,
        "loop": {
            "examples": {k: v["status"] for k, v in results.items()},
            "decisions": decisions,
            "independent": independent,
            "fullwave": fullwave,
            "slow_pulse": pulses,
            "measured_line_intercepts_ps": measured_lines,
            "survey": survey,
            "timing_medians_ms": timing,
            "viewer_sha256": file_hash(OUT / "index.html"),
            "single_page_sha256": single_pages,
        },
    }
