"""Verify the multilayer evidence against the delivered boards, raw probes and solvers."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import numpy as np
from benchmarks import multilayer_dc as copper
from benchmarks import multilayer_launch as launch
from benchmarks import multilayer_modes as modes
from benchmarks import multilayer_native as demos
from benchmarks import multilayer_native_timing as speed
from benchmarks import multilayer_reference as triangles
from benchmarks import multilayer_sampling as sampling
from benchmarks import multilayer_via as via
from benchmarks import multilayer_wave as wave
from benchmarks import multilayer_window_fields as fields
from benchmarks.external import multilayer_spice as spice
from jsonschema import Draft202012Validator
from skrf import Network

from pcbphys import caprange, si
from pcbphys.contract import decode, digest
from pcbphys.si.analysis import si_code_hash
from pcbphys.si.export import accepted_arrays
from pcbphys.stackup import inspect_board
from pcbphys.stream import Evaluator, stream_code_hash
from pcbphys.transition import RESULT, TransitionTask
from tools import line_windows as windows
from tools.multilayer_replay import (
    DC,
    EX,
    OUT,
    RANGES,
    REF,
    REJECT,
    ROOT,
    SI,
    _native_vector,
    compare_cases,
    compute,
    mixed,
    read,
    sha,
)
from tools.multilayer_view import assemble, render


def require(value, label):
    if not value:
        raise ValueError("Multilayer evidence check failed: " + label)


def verify_digest(data):
    body = {k: v for k, v in data.items() if k != "result_sha256"}
    require(digest(body) == data["result_sha256"], data["format"] + " digest")


def _schemas():
    validators = {}
    for family, request in {
        "dc": "dc",
        "si": "si.task",
        "loop": "loop.task",
        "transition": "transition.task",
        "caprange": "caprange.request",
    }.items():
        request = read(ROOT / f"docs/{request}.schema.json")
        result = read(ROOT / f"docs/{family}.result.schema.json")
        if family == "transition":
            require(request == TransitionTask.model_json_schema(), "transition task schema")
            require(result == RESULT.json_schema(), "transition result schema")
        for schema in (request, result):
            Draft202012Validator.check_schema(schema)
        validators[family] = Draft202012Validator(request), Draft202012Validator(result)
    return validators


def _native(code):
    native = read(REF / "native.json")
    verify_digest(native)
    boards = {p.stem: p for p in (EX / "boards").glob("*.kicad_pcb")}
    require(native["code_sha256"] == code, "KiCad version of engine")
    require(native["boards"].keys() == boards.keys() and len(boards) == 15, "native inventory")
    counts = Counter()
    for name, board in boards.items():
        meta = native["boards"][name]
        stack = inspect_board(board)
        counts[str(stack["copper_count"])] += 1
        require(
            meta["version"]
            and meta["violations"] == meta["unconnected"] == 0
            and meta["before"] == sha(board)
            and len(bytes.fromhex(meta["after"])) == 32
            and meta["copper_count"] == stack["copper_count"],
            "native KiCad " + name,
        )
        if name in ("buried-4", "buried-6"):
            n = stack["copper_count"]
            require(stack == read(OUT / f"stackup-{n}.json"), "stack report " + name)
            centres = np.array([c["z_mm"] for c in stack["layers"]])
            expected = [0.0, 0.235, 0.47, 1.565] if n == 4 else [0, 0.195, 0.41, 0.745, 1.37, 1.565]
            np.testing.assert_allclose(centres, expected, rtol=0, atol=1e-12)
    require(counts == {"4": 4, "6": 11}, "board mix")
    return native, dict(counts)


def _dc(r, n):
    z = np.asarray(r["z_ohm"])
    require(z.shape == (n - 1, n - 1) and np.linalg.eigvalsh(z)[0] > 0, "DC positive definite")
    np.testing.assert_allclose(z, z.T, rtol=1e-10, atol=1e-14)
    layers = ["F.Cu", *(f"In{i}.Cu" for i in range(1, n - 1)), "B.Cu"]
    require(len(r["cases"]) == 2, "two DC excitations")
    largest = 0.0
    for case in r["cases"]:
        through = case["currents_a"]["through"]
        currents = [case["currents_a"][port["id"]] for port in r["ports"]]
        np.testing.assert_allclose(
            np.dot(currents, z @ currents),
            [case["dissipated_w"], case["input_power_w"]],
            rtol=2e-9,
        )
        for i in range(n - 1):
            paths = [v for v in case["links"] if v["layers"] == layers[i : i + 2]]
            require(
                {v["id"] for v in paths} == {"V1", "V2"} and len(paths) == 2, "two posts per section"
            )
            measured = sum(v["current_a"] for v in paths)
            expected = through + sum(case["currents_a"][f"tap{j}"] for j in range(i + 1, n - 1))
            largest = max(largest, abs(measured - expected))
    require(largest < 1e-8, "DC through-cut balance")
    return largest


def _touchstone(name, r):
    path = OUT / (name + ".s4p")
    require(
        "! result_sha256 " + r["result_sha256"] in path.read_text("ascii"), name + " Touchstone hash"
    )
    f, s = accepted_arrays(r)
    data = Network(str(path))
    np.testing.assert_array_equal(f, data.f)
    np.testing.assert_allclose(s, data.s, rtol=0, atol=1e-14)
    np.testing.assert_allclose(data.z0, r["reference_ohm"], rtol=0, atol=1e-14)
    np.testing.assert_allclose(s, s.transpose(0, 2, 1), rtol=0, atol=1e-12)
    np.testing.assert_allclose(np.linalg.svd(s, compute_uv=False), 1, rtol=0, atol=1e-10)
    return len(f)


def _jobs(code):
    schemas = _schemas()
    native, counts = _native(code)
    paths = sorted(EX.glob("*.json"))
    require(native["tasks"].keys() == {p.stem for p in paths} and len(paths) == 28, "native task count")
    families = Counter()
    points, balances = {}, {}
    refused = {}
    for path in paths:
        name = path.stem
        task = read(path)
        family, r = compute(path)
        families[family] += 1
        schemas[family][0].validate(task)
        schemas[family][1].validate(r)
        require(r == read(OUT / path.name), "recompute " + name)
        verify_digest(r)
        require(r["hardware_validation"] == "not_established", "hardware status " + name)
        require(r["quality"]["passed"] == (r["status"] == "ok"), "quality " + name)
        entry = native["tasks"][name]
        require(
            entry["input_sha256"] == sha(path)
            and entry["original_result_sha256"] == r["result_sha256"]
            and entry["status"] == r["status"]
            and entry["reasons"] == r["quality"]["reasons"]
            and entry["original"] == _native_vector(family, r),
            "native replay " + name,
        )
        np.testing.assert_allclose(entry["resaved"], entry["original"], rtol=1e-7, atol=1e-11)
        if name in REJECT:
            require(
                r["metrics"] is None and "sweep" not in r and not (OUT / (name + ".s4p")).exists(),
                "no score on abstention " + name,
            )
            refused[name] = r["quality"]["reasons"][0]
            if family == "si":
                require(
                    r["geometry"]["affected_reference"] and r["quality"]["coordinates_mm"],
                    "gap localization",
                )
        elif family == "si":
            points[name] = _touchstone(name, r)
        elif family == "dc":
            balances[name] = _dc(r, int(name.split("-")[1]))
        elif family == "loop":
            i = int(name[-1])
            require(
                r["geometry"]["layers"] == [f"In{i}.Cu", f"In{i + 1}.Cu"], "reference planes " + name
            )
            np.testing.assert_allclose(
                sum(r["metrics"]["return_fractions"].values()), 1, atol=1e-11, rtol=0
            )
        elif name == "transition-hop-6":
            mid = r["markers"][1]
            require(
                mid["at_mm"] == [125, 76]
                and mid["layers"] == ["In1.Cu", "In3.Cu"]
                and [s["to_outer_face_mm"] for s in mid["stubs"]] == [0.2125, 0.8375]
                and mid["direct_returns"][0]["distance_mm"] == 1.0
                and r["metrics"]["stub_count"] == 4,
                "internal transition geometry",
            )
    require(refused == REJECT and set(points) == set(SI) and set(balances) == set(DC), "job inventory")
    caps = []
    for name in RANGES:
        path = EX / (name + ".range")
        schemas["caprange"][0].validate(read(path))
        r = caprange.solve_file(path)
        schemas["caprange"][1].validate(r)
        require(
            r == read(OUT / ("caprange-" + name + ".json")) and r["status"] == "ok",
            "capacitance range " + name,
        )
        caps.append(r["metrics"])
    require(caps[0]["screened_floor_v"] > caps[1]["screened_ceiling_v"], "sampled ranking")
    pair = compare_cases()
    require(pair == read(OUT / "compare.json") and pair["decision"] == "right_lower", "SI pair")
    stats, blob = mixed()
    require(blob == (OUT / "evaluations.jsonl").read_bytes(), "mixed evaluations")
    return {
        "boards_by_layer_count": counts,
        "kicad_version": sorted({m["version"] for m in native["boards"].values()}),
        "task_counts": dict(families),
        "accepted": len(paths) - len(refused),
        "abstained": refused,
        "stream": stats,
        "max_dc_kcl_residual_a": max(balances.values()),
        "touchstone_points": points,
        "capacitance_ranges": len(caps),
    }


def _check_triangles():
    data = read(REF / "triangles.json")
    require(
        data["code_sha256"] == si_code_hash()
        and data["script_sha256"] == sha(Path(triangles.__file__))
        and data["records"].keys() == triangles.CASES.keys()
        and data["length_mm"] == triangles.LENGTH_MM
        and data["thickness_mm"] == triangles.T
        and data["extent_h"] == triangles.EXTENT
        and data["resolution"] == triangles.RESOLUTION,
        "P2 triangulation identity",
    )
    errors = []
    for name, geo in triangles.CASES.items():
        row = data["records"][name]
        require(digest(geo) == digest(row["geometry"]), "triangulation geometry " + name)
        fast = triangles.predicted(geo)
        np.testing.assert_allclose(fast, row["fast"], rtol=1e-12, atol=0)
        if name in SI:
            si = read(OUT / (name + ".json"))
            (section,) = si["sections"]
            np.testing.assert_allclose(
                fast,
                np.column_stack([section["z_quasistatic_ohm"], section["flight_ps"]]),
                rtol=1e-11,
                atol=0,
            )
            require(
                section["length_mm"] == data["length_mm"]
                and si["specification"]["settings"]["extent_h"] == data["extent_h"],
                "published window " + name,
            )
        levels = row["triangles"]
        require([r["n"] for r in levels] == list(triangles.REFINEMENTS), "P2 refinement sequence")
        previous, nodes = float("inf"), 0
        for ref in levels:
            values = np.asarray(ref["values"])
            require(
                values.shape == (2, 2) and np.all(values > 0) and np.all(np.isfinite(values)),
                "P2 values",
            )
            relative = fast / values - 1
            np.testing.assert_allclose(relative, ref["relative"], atol=1e-12, rtol=0)
            worst = np.max(abs(relative))
            require(worst < previous and ref["dofs"] > nodes, "P2 refinement " + name)
            previous, nodes = worst, ref["dofs"]
        errors.append(np.max(abs(relative), axis=0))
    maximum = np.max(errors, axis=0)
    require(max(maximum) < 1e-4, "P2 numerical regression")
    return {
        "sections": len(errors),
        "levels": len(triangles.REFINEMENTS),
        "max_relative_z": float(maximum[0]),
        "max_relative_delay": float(maximum[1]),
    }


def _check_reference(module, name):
    record = read(REF / (name + ".json"))
    replay = module.benchmark()
    require(record == replay, "probe replay " + name)
    if "result_sha256" in record:
        verify_digest(record)
    return record


def _check_copper():
    saved = read(REF / "dc.json")
    require(saved["script_sha256"] == sha(Path(copper.__file__)), "DC reference source")
    levels = saved["levels"]
    require(set(map(int, levels)) == set(copper.SIZES), "DC sheet refinement inventory")
    for size, entry in levels.items():
        sheets = entry["sheets"]
        require(copper.reduced(sheets) == entry, "reconnect axial network at " + size)
        for name, sheet in sheets.items():
            y = np.asarray(sheet["admittance_s"])
            require(np.linalg.eigvalsh(y)[1] > 0 and sheet["residual"] < 1e-9, "electrode check")
            np.testing.assert_allclose(y.sum(axis=0), 0, atol=1e-8, rtol=0)
            np.testing.assert_allclose(y, y.T, atol=1e-12, rtol=0)
            if name == "lead":
                np.testing.assert_allclose(sum(sheet["probe"]), 1, atol=1e-9, rtol=0)
    summary = copper.summary(levels)
    require(
        summary == saved["summary"]
        and summary["fine_ring_relative"] < 1e-4
        and summary["max_refinement_z_ohm"] < 1e-7
        and summary["max_z_relative"] < 1e-3
        and summary["max_sense_relative"] < 1e-3
        and summary["max_current_difference_a_per_a"] < 1e-3,
        "independent axial response",
    )
    return summary


def _check_windows():
    data = read(REF / "windows.json")
    verify_digest(data)
    code = si_code_hash()
    require(
        data["code_sha256"] == code
        and data["script_sha256"] == sha(Path(demos.__file__))
        and set(data["controls"]) == set(demos.CONTROLS)
        and set(data["demos"]) == set(demos.DEMOS)
        and data["stack_checked_with_full_reader"] == list(demos.DEMOS)
        and data["hardware_validation"] == "not_established",
        "native windows inventory",
    )
    for name, r in {**data["controls"], **data["demos"]}.items():
        verify_digest(r)
        control = name in demos.CONTROLS
        prov = r["provenance"]
        expected = demos.control_options(name) if control else demos.CONFIG
        require(
            r["input"] == {"reference": "GND", **expected}
            and prov["adapter_sha256"] == sha(Path(windows.__file__))
            and prov["capture_sha256"] == sha(windows.NATIVE)
            and prov["code_sha256"] == code
            and prov["native"].startswith("10.0")
            and type(prov["has_physical_text"]) is bool
            and windows._native_messages(prov) == prov["native_messages"]
            and set(prov["files"]) <= {".kicad_pcb", ".kicad_pro", ".kicad_dru"}
            and len(bytes.fromhex(prov["files"][".kicad_pcb"])) == 32
            and r["whole_route_evaluated"] is False
            and r["hardware_validation"] == "not_established"
            and r["evaluated"] == len(r["windows"]) == min(r["eligible"], r["input"]["limit"])
            and r["accepted"] == sum(w["status"] == "ok" for w in r["windows"])
            and (r["accepted"] > 0) == (r["status"] == "ok"),
            "native adapter provenance " + name,
        )
        if control:
            src = EX / "boards" / (name + ".kicad_pcb")
            require(
                sha(src) == prov["files"][".kicad_pcb"]
                and inspect_board(src)["result_sha256"] == r["stackup_sha256"],
                "native control " + name,
            )
            demos.verify_control(name, r)
        else:
            require(
                len(r["layers"]) == demos.DEMOS[name][1] and r["selection"] == "longest_clear_subwindow",
                "demo stack " + name,
            )
        for w in r["windows"]:
            idx = r["layers"].index(w["layer"])
            refs = [r["layers"][k] for k in (idx - 1, idx + 1) if 0 <= k < len(r["layers"])]
            stack = w["stackup"]
            upper = sum(p["height_mm"] for p in (stack["upper_plies"] or []))
            guard = w["guard_mm"]
            require(
                w["reference_layers"] == refs
                and w["reference_net"] == "GND"
                and (w["reference_via"] is not None) == (len(refs) == 2)
                and w["length_mm"] >= r["input"]["minimum"]
                and min(w["excluded_ends_mm"]) >= guard >= 5 * max(stack["height_mm"], upper)
                and (len(w["ports"]) == 2) == (w["gap_mm"] is not None)
                and w["task"] == windows.explicit_request(w, r["input"]["stop_hz"]),
                "native geometry " + name,
            )
            np.testing.assert_allclose(
                w["length_mm"] + sum(w["excluded_ends_mm"]), w["common_overlap_mm"], atol=3e-9, rtol=0
            )
            for port in w["ports"]:
                length = np.linalg.norm(np.subtract(port["end_mm"], port["start_mm"]))
                np.testing.assert_allclose(length, w["length_mm"], atol=3e-9, rtol=0)
            if len(w["ports"]) == 2:
                p, q = w["ports"]
                require(p["net"] != q["net"], "distinct window nets")
                for end in ("start_mm", "end_mm"):
                    np.testing.assert_allclose(
                        np.linalg.norm(np.subtract(p[end], q[end])),
                        w["width_mm"] + w["gap_mm"],
                        rtol=0,
                        atol=3e-9,
                    )
            solved = si.solve(w["task"])
            require(
                solved["result_sha256"] == w["si_sha256"]
                and solved["status"] == w["status"]
                and solved["quality"] == w["quality"]
                and solved["metrics"] == w["metrics"],
                "window SI " + name,
            )
            if w["status"] == "ok":
                section = solved["sections"][0]
                require(
                    section["z_quasistatic_ohm"] == w["z_quasistatic_ohm"]
                    and section.get("differential_ohm") == w["differential_ohm"],
                    "native window fields",
                )
    summary = demos.summary(data["demos"])
    blob = demos.REQUESTS.read_bytes()
    require(
        summary == data["summary"]
        and summary["with_accepted_windows"] == 5
        and summary["accepted_by_kind"] == {"single": 18, "pair": 4}
        and summary["accepted_by_layer"] == {"F.Cu": 14, "B.Cu": 8}
        and data["jsonl_sha256"] == sha(demos.REQUESTS)
        and demos.task_bytes(data["demos"]) == blob,
        "window task export",
    )
    engine = Evaluator()
    ids = set()
    for line in blob.splitlines():
        expected = decode(line)
        r = engine.evaluate(line)
        ids.add(expected["id"])
        require(
            r["status"] == "ok"
            and r["metrics"] == si.solve(expected["task"])["metrics"]
            and r["provenance"]["board_sha256"] is None,
            "window batch replay",
        )
    require(len(ids) == summary["accepted"], "distinct accepted tasks")
    return summary


def _check_inner():
    baseline = read(REF / "windows.json")["demos"]["CM5_MINIMA_3"]
    totals = {}
    for label, er in (("unknown", None), ("4.45", 4.45), ("4.60", 4.6)):
        counts = Counter()
        for n in (2, 3):
            r = read(REF / f"inner/cm5-in{n}-{label}.json")
            verify_digest(r)
            require(
                r["provenance"] == baseline["provenance"]
                and r["layers"] == baseline["layers"]
                and r["stackup_sha256"] == baseline["stackup_sha256"]
                and r["input"]
                == {
                    **baseline["input"],
                    "layer": f"In{n}.Cu",
                    "side_er": er,
                    "inset": None,
                    "nets": [],
                    "uuids": [],
                }
                and r["status"] == "abstain"
                and r["eligible"] == r["evaluated"] == r["accepted"] == 0
                and r["windows"] == []
                and windows.task_lines(r) == b""
                and not r["whole_route_evaluated"]
                and r["hardware_validation"] == "not_established",
                "CM5 inner-layer hypotheses " + str(n) + " " + label,
            )
            counts.update(r["blocked_candidates"])
        totals[label] = dict(counts)
    require(
        totals["unknown"]
        == {"unknown_side_dielectric": baseline["blocked_candidates"]["unknown_side_dielectric"]}
        and totals["4.45"] == totals["4.60"]
        and set(totals["4.45"]) == {"short_overlap", "obstacle", "reference_obstructed"}
        and sum(totals["4.45"].values()) == sum(totals["unknown"].values()),
        "CM5 rejection counts",
    )
    return totals


def _check_window_fields():
    source = read(REF / "windows.json")
    data = read(REF / "window-fields.json")
    verify_digest(data)
    groups = fields.groups(source)
    records = data["records"]
    require(
        data["script_sha256"] == sha(Path(fields.__file__))
        and data["windows_sha256"] == source["result_sha256"]
        and data["hardware_validation"] == "not_established"
        and groups.keys() == records.keys()
        and data["assumptions"]["coating_mm"] == fields.COATING_MM
        and data["assumptions"]["coating_er"] == fields.COATING_ER
        and data["assumptions"]["extent_h"] == fields.EXTENT,
        "window P2 provenance",
    )
    for key, r in records.items():
        require(
            {k: v for k, v in r.items() if k != "levels"} == groups[key]
            and [v["n"] for v in r["levels"]] == list(fields.N),
            "window P2 geometry",
        )
        previous = 0
        for v in r["levels"]:
            require(v["dofs"] > previous and v["modes"] == fields.mode_values(v), "window P2 replay")
            previous = v["dofs"]
            count = len(r["fast_z_ohm"])
            require(
                set(v["plates"]) == {"vacuum", "bare", "coated", "guard", "guard_vacuum"}, "P2 scenarios"
            )
            for plate in v["plates"].values():
                m = np.array(plate["pf_per_m"])
                require(
                    m.shape == (count, count)
                    and np.linalg.eigvalsh(m).min() > 0
                    and 0 <= plate["residual"] < 1e-7,
                    "P2 capacitance",
                )
                np.testing.assert_allclose(m, m.T, atol=1e-7, rtol=0)
                np.testing.assert_allclose(m, m[::-1, ::-1], atol=1e-7, rtol=0)
    summary = fields.summary(records)
    require(
        summary == data["summary"]
        and summary["unique_sections"] == 10
        and summary["accepted_windows"] == 22
        and summary["max_bare_z_relative"] < 1e-4
        and summary["max_final_grid_z_relative"] < 1e-4
        and summary["max_guard_delta_grid_change_ohm"] < 1e-3
        and summary["max_coated_delta_grid_change_ohm"] < 2e-3,
        "independent real-window sections",
    )
    return summary


def _native_timing():
    source = read(REF / "windows.json")
    record = read(speed.DEST)
    verify_digest(record)
    engine = Evaluator(cache_size=0)
    require(
        record["script_sha256"] == sha(Path(speed.__file__))
        and record["windows_sha256"] == source["result_sha256"]
        and record["threads"] == dict.fromkeys(speed.THREADS, "1")
        and record["versions"] == engine.provenance
        and set(record["batch"]) == set(speed.KINDS)
        and set(record["native"]) == set(demos.DEMOS),
        "native timer identity",
    )
    rows = speed.replay(demos.REQUESTS.read_bytes(), engine)
    require(
        record["stream_rows"] == len(rows) == 22
        and record["stream_sha256"] == digest(rows)
        and not engine.hits,
        "window batch timing inputs",
    )
    for key in speed.KINDS:
        saved = record["batch"][key]
        require(
            len(saved["samples_ms"]) == speed.STREAM_REPEATS
            and saved == speed.timings(saved["samples_ms"]),
            "batch times " + key,
        )
    for name, entry in record["native"].items():
        require(
            entry["report_sha256"] == source["demos"][name]["result_sha256"]
            and entry["tracks"] >= source["demos"][name]["accepted"],
            "native timed board " + name,
        )
        for key in ("read", "search_and_solve", "total"):
            saved = entry[key]
            require(
                len(saved["samples_ms"]) == speed.CAD_REPEATS
                and saved == speed.timings(saved["samples_ms"]),
                "native times " + name,
            )
        np.testing.assert_allclose(
            np.add(entry["read"]["samples_ms"], entry["search_and_solve"]["samples_ms"]),
            entry["total"]["samples_ms"],
            atol=1e-8,
            rtol=0,
        )
    return {
        "native_trials": speed.CAD_REPEATS * len(demos.DEMOS),
        "tasks_per_batch": len(rows),
        "median_batch_ms": {k: v["median_ms"] for k, v in record["batch"].items()},
    }


def _modes():
    data = read(REF / "modes.json")
    verify_digest(data)
    records = data["records"]
    require(
        data["script_sha256"] == sha(Path(modes.__file__))
        and data["geometry"] == modes.GEOMETRIES
        and data["fast"] == modes.nominal_lines()
        and data["dimensions_mm"]
        == {"width": modes.WIDTH, "gap": modes.GAP, "copper": modes.THICK, "length": modes.LENGTH}
        and data["hardware_validation"] == "not_established"
        and set(records) == set(dict(modes.cases())),
        "guided mode provenance",
    )
    for label, (name, n, ids, wall, reverse) in modes.cases():
        rec = records[label]
        require(
            rec["section"] == name
            and rec["n"] == n
            and rec["sidewall_mm"] == wall
            and rec["reflected_diagonal"] == reverse
            and set(rec["modes"]) == {"even", "odd"}
            and rec["skew_ps"] == modes.skew(rec["modes"]).tolist(),
            "mode comparison " + label,
        )
        for kind in ("even", "odd"):
            values = rec["modes"][kind]
            require(len(values) == len(ids), "modes frequency coverage")
            for i, q in zip(ids, values, strict=True):
                f = modes.FREQ[i]
                require(
                    q["frequency_ghz"] == f
                    and q["dofs"] > 0
                    and q["denominator"] > 0
                    and q["curl_energy"] >= 0
                    and q["transverse_dielectric_energy"] > 0
                    and min(q["residual"]) >= 0
                    and max(q["residual"]) < 5e-5,
                    "mode residuals " + label,
                )
                k = 2 * np.pi * f * 1e6 / modes.c
                beta2 = (k * k * q["transverse_dielectric_energy"] - q["curl_energy"]) / q["denominator"]
                np.testing.assert_allclose(
                    q["residual"][2], abs(beta2 / q["beta_eigenvalue_per_mm2"] - 1), atol=1e-14, rtol=0
                )
                np.testing.assert_allclose(
                    [beta2 / k**2, np.sqrt(beta2) * modes.LENGTH / (2 * np.pi * f) * 1e3],
                    [q["effective_er"], q["phase_delay_ps"]],
                    rtol=1e-13,
                    atol=0,
                )
    stats = modes.summary(records, data["fast"])
    require(
        data["summary"] == stats
        and stats["max_bare4_analytic_error_ps"] < 1e-5
        and stats["medium_change_ps"]["skew"] < stats["coarse_change_ps"]["skew"]
        and stats["mirror_change_ps"]["skew"] < 1e-5,
        "port-free Maxwell controls",
    )
    return stats


def _check_via_windows(record):
    # Rebuild the layout contrasts from the individual window series. A negative
    # contrast is an admissible observation, never suppress it or force a pass.
    keys = ("far", "near", "double")
    cuts = record["truncation_end_ns"]
    require(
        cuts == [1.5, 1.75, 2.0, 2.25, 2.5]
        and record["tail_length_ns"] == 0.25
        and record["frequency_hz"] == [1e8, 2e8, 3e8, 4e8, 5e8]
        and set(record["levels"]) == {"2", "4", "6"},
        "via observation lengths and band",
    )
    diffs = []
    tails = []
    for n in ("2", "4", "6"):
        level = record["levels"][n]
        rows = [level["cases"][k] for k in keys]
        for row in rows:
            tail = row["tail_fraction"]
            require(
                set(tail) == {f"port_{k}_{i}" for k in ("ut", "it") for i in (1, 2)}
                and all(0 <= x <= 1 for x in tail.values())
                and len(row["truncation_nh"]) == len(cuts)
                and row["truncation_nh"][-1] == row["total_fixture_nh"],
                "via probes, tail and full record",
            )
            tails.extend(tail.values())
        a = np.asarray([row["truncation_nh"] for row in rows])
        d = a[:-1] - a[1:]
        require(np.isfinite(d).all(), "via truncated estimates")
        for label, diff in zip(("far_minus_near", "near_minus_double"), d, strict=True):
            delta = level["deltas"][label]
            require(
                delta["truncation_nh"] == diff.tolist()
                and delta["truncation_ranking_agrees"] == bool(np.all(diff > 0)),
                "via truncation ranking " + n + " " + label,
            )
        diffs.append(d)
    deltas = np.asarray(diffs)
    summary = record["summary"]
    require(
        summary["all_cut_rankings"] == bool(np.all(deltas > 0))
        and summary["max_tail_fraction"] == max(tails)
        and summary["max_delta_cut_change_nh"] == np.max(abs(deltas - deltas[:, :, -1:]))
        and summary["max_delta_final_cut_change_nh"] == np.max(abs(np.diff(deltas[:, :, -2:])))
        and summary["max_delta_last_grid_change_nh"]
        == np.max(abs(deltas[-1, :, -1] - deltas[-2, :, -1])),
        "via tail and mesh summary",
    )


def _crosscheck():
    field = _check_triangles()
    independent = _check_reference(sampling, "sampling")
    circuit = _check_reference(spice, "ngspice")
    guide = _check_reference(wave, "fullwave")
    offsets = _check_reference(launch, "launch")
    transition = _check_reference(via, "via")
    _check_via_windows(transition)
    require(
        len(independent["rows"]) == 6
        and independent["summary"]["all_meshes_wide_lower"]
        and independent["summary"]["max_quadrature_change_v"] < 1e-9
        and independent["summary"]["peak_difference_v"] < 1e-6,
        "loaded independent response",
    )
    require(
        len(circuit["manifest"]["records"]) == 12 and circuit["summary"]["peak_difference_v"] < 1e-6,
        "ngspice peak",
    )
    require(
        guide["summary"]["count"] == 24
        and offsets["summary"]["additional_runs"] == 12
        and len(guide["frequency_hz"]) == 13
        and transition["summary"]["count"] == 9,
        "full-wave inventory",
    )
    return {
        "demo_windows": _check_windows(),
        "inner_candidates": _check_inner(),
        "demo_fields": _check_window_fields(),
        "demo_timing": _native_timing(),
        "dc_sheets": _check_copper(),
        "p2": field,
        "independent_sampling": independent["summary"],
        "ngspice": circuit["summary"],
        "uniform_fullwave": guide["summary"],
        "port_distance": offsets["summary"],
        "port_free_modes": _modes(),
        "transition_fullwave": transition["summary"],
    }


def _timing(code):
    saved = read(OUT / "timing.json")
    verify_digest(saved)
    service = Evaluator(EX)
    require(
        saved["code_sha256"] == code
        and saved["versions"] == service.provenance
        and set(saved["threads"].values()) == {"1"}
        and set(saved["tasks"])
        == {"surface-4", "buried-6", "transition-hop-6", "barrel-6-near-2", "supply-6"},
        "timing conditions",
    )
    for name, row in saved["tasks"].items():
        request = {"id": name, "path": name + ".json"}
        check = service.evaluate(request)
        kinds = {"reuse_field", "repeat_result"}
        if name in SI:
            kinds.add("cold_section")
        require(
            set(row["timings"]) == kinds
            and row["input_sha256"] == sha(EX / (name + ".json"))
            and row["evaluation_sha256"] == check["evaluation_sha256"]
            and check["status"] == "ok",
            "timing input " + name,
        )
        for kind, series in row["timings"].items():
            x = np.asarray(series["samples_ms"])
            require(
                len(x) == series["n"] == (100 if kind == "repeat_result" else 7)
                and np.all(np.isfinite(x))
                and np.all(x > 0)
                and np.median(x) == series["median_ms"]
                and np.percentile(x, 95) == series["p95_ms"]
                and np.min(x) == series["min_ms"],
                "timing samples " + name,
            )
    return len(saved["tasks"])


def audit_multilayer():
    code = stream_code_hash()
    jobs = _jobs(code)
    reference = _crosscheck()
    timings = _timing(code)
    data = assemble()
    require(data == read(OUT / "summary.json"), "viewer inputs")
    require(render(data) == (OUT / "index.html").read_text(encoding="utf-8"), "offline viewer")
    for filename in ("preview.png", "mobile.png", "windows.png"):
        require((OUT / filename).read_bytes().startswith(b"\x89PNG\r\n\x1a\n"), filename)
    return {
        "multilayer": {
            **jobs,
            **reference,
            "timed_tasks": timings,
            "hardware_validation": "not_established",
        }
    }


if __name__ == "__main__":
    import json

    print(json.dumps(audit_multilayer(), indent=2, allow_nan=False))
