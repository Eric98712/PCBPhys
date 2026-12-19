"""Independent replay of the uncertain-load examples, timings and numerical checks."""

from __future__ import annotations

from itertools import pairwise
from pathlib import Path

import numpy as np
from benchmarks import (
    loads_circuit,
    loads_direct,
    loads_dominance,
    loads_feedback,
    loads_frequency,
    loads_terminations,
)
from jsonschema import Draft202012Validator

from pcbphys.contract import decode, digest
from pcbphys.loads import LoadCase, code_hash
from pcbphys.loads.report import RESULT
from pcbphys.loads.stream import RESPONSE, Request
from tools import loads_replay as replay
from tools.coupling_replay import OUT, REF, ROOT, read, sha


def require(ok, name):
    if not ok:
        raise ValueError("Receiver load evidence: " + name)


def validated(item):
    require(
        item["result_sha256"] == digest({k: v for k, v in item.items() if k != "result_sha256"}),
        "result digest",
    )
    require(item["hardware_validation"] == "not_established", "validation scope")
    return item


def stream_check(studies):
    source = (replay.EX / "loads/requests.jsonl").read_bytes().splitlines()
    body = (OUT / "loads.jsonl").read_bytes()
    require(body == replay.stream(), "resident outputs changed")
    schema_in = Draft202012Validator(Request.model_json_schema())
    schema_out = Draft202012Validator(RESPONSE.json_schema())
    rows = []
    for a, b in zip(source, body.splitlines(), strict=True):
        task, answer = decode(a), decode(b)
        schema_in.validate(task)
        schema_out.validate(answer)
        report = validated(answer["result"])
        require(
            task["id"] == answer["id"]
            and report["conditions"] == task["conditions"]
            and report["status"] == answer["status"]
            and report["code_sha256"] == code_hash(),
            "request/answer identity",
        )
        rows.append(report)
    rc, disk, strict, near = rows
    require(
        rc == studies["spacing"]["comparison"]
        and disk == studies["spacing"]["common_passive"]
        and strict["metrics"] is None
        and strict["baseline"]["quality"]["reasons"] == ["load_numerical_sensitivity"]
        and strict["candidate"]["quality"]["reasons"] == ["load_numerical_sensitivity"]
        and near["conditions"]["receiver"] == "near2"
        and near["metrics"]["direction"] == "never_higher",
        "resident comparison, refusal and recovery",
    )
    return {"ok": 3, "abstain": 1, "invalid": 0, "total": len(rows)}


def examples():
    for name, schema in (
        ("task", LoadCase.model_json_schema()),
        ("result", RESULT.json_schema()),
        ("stream.request", Request.model_json_schema()),
        ("stream.result", RESPONSE.json_schema()),
    ):
        require(schema == read(ROOT / f"docs/loads.{name}.schema.json"), "load schema " + name)
        Draft202012Validator.check_schema(schema)
    result = Draft202012Validator(RESULT.json_schema())
    demo = validated(read(OUT / "loads.json"))
    require(demo == replay.studies(), "RC examples changed")
    for name, record in demo["studies"].items():
        comparison = validated(record["comparison"])
        result.validate(comparison)
        conditions = comparison["conditions"]
        diag = comparison["quality"]["diagnostics"]
        for side, design in zip(("baseline", "candidate"), replay.SETS[name], strict=True):
            report = validated(comparison[side])
            model = validated(read(OUT / (design + ".json")))
            require(
                report["design"]["result_sha256"] == model["result_sha256"]
                and report["conditions"] == conditions
                and report["quality"]["passed"],
                "network or load provenance",
            )
            worst = report["metrics"]["worst"]
            require(
                worst["peak_v_per_v"] >= max(record["curves"][design]["peak_v_per_v"]) - 1e-13,
                "missed capacitor maximum",
            )
        if name == "band":
            require(
                comparison["metrics"] is None
                and comparison["quality"]["reasons"] == ["load_reversal"]
                and {x["direction"] for x in diag["witnesses"]} == {"higher", "lower"}
                and 1.12 < comparison["baseline"]["metrics"]["worst"]["c_pf"] < 1.13,
                "shared load reversal",
            )
        else:
            require(
                comparison["metrics"]["direction"] == "lower"
                and diag["unresolved_intervals"] == 0
                and diag["resolved_intervals"] > 1,
                "common capacitor coverage",
            )
            a, b = (
                np.asarray(r["peak_v_per_v"]) for r in (record["curves"][k] for k in replay.SETS[name])
            )
            lo, hi = comparison["metrics"]["delta_window_v_per_v"]
            require(
                lo <= float((b - a).min()) <= float((b - a).max()) <= hi < 0, "paired capacitor bound"
            )
            for k in replay.SETS[name]:
                disk = validated(record["curves"][k]["passive"])
                result.validate(disk)
                m = disk["metrics"]
                require(
                    m["worst"]["peak_v_per_v"] > m["matched_receiver"]["peak_v_per_v"]
                    and abs(abs(complex(*m["worst"]["reflection_ri"])) - 1) < 1e-10,
                    "passive disk witness",
                )
    disk_pair = validated(demo["studies"]["spacing"]["common_passive"])
    result.validate(disk_pair)
    require(
        disk_pair["metrics"]["direction"] == "never_higher"
        and disk_pair["quality"]["diagnostics"]["positive_points_including_midpoints"] == 320,
        "common disk check",
    )
    return demo["studies"]


def references(studies, reports):
    ac = validated(read(REF / "loads-ac.json"))
    direct = validated(read(REF / "loads-direct.json"))
    require(
        ac == loads_circuit.benchmark(reports) and direct == loads_direct.benchmark(reports),
        "ngspice or direct voltage solver",
    )
    s = ac["summary"]
    require(
        s["runs"] == 80 and s["complex_max_abs"] < 2e-5 and s["peak_error_abs"] < 2e-6,
        "ladder complex response",
    )
    for row in ac["cases"].values():
        require(
            all(
                0 < y["complex_max_abs"] < 0.35 * x["complex_max_abs"]
                for x, y in pairwise(row["levels"])
            ),
            "ladder refinement",
        )
    max_diff = 0.0
    for kind, names in replay.SETS.items():
        item = studies[kind]
        require(item["caps_pf"] == direct["caps_pf"], "shared capacitances")
        for name in names:
            a = item["curves"][name]
            b = direct["cases"][name]
            diff = abs(np.subtract(a["peak_v_per_v"], b["peaks_v_per_v"]))
            max_diff = max(max_diff, float(diff.max()))
            if kind == "spacing":
                x = a["passive"]["metrics"]["worst"]
                record = ac["cases"][name + "-shuntL"]["levels"][-1]
                require(
                    record["frequency_hz"] == x["frequency_hz"]
                    and abs(x["peak_v_per_v"] - record["peak_v_per_v"]) < 2e-6,
                    "loaded passive witness",
                )
    q = direct["summary"]
    require(
        q["phase_delta_min"] < -0.01
        and q["phase_delta_max"] > 0.04
        and q["spacing_delta_max"] < -0.004
        and max_diff < 0.001,
        "P2 termination check",
    )
    ratio = validated(read(REF / "loads-dominance.json"))
    pair = studies["spacing"]["common_passive"]
    limit = pair["metrics"]["smaller_over_larger_max"]
    nominal = pair["quality"]["diagnostics"]["candidate_over_baseline"]["nominal_factor"]
    require(
        ratio == loads_dominance.benchmark(reports)
        and all(0.58 < x < limit for x in ratio["summary"].values())
        and abs(ratio["summary"]["model"] - nominal) < 1e-4
        and abs(ratio["summary"]["independent_p2"] - nominal) < 0.001
        and nominal < limit < 0.60,
        "passive-load sign bisection",
    )
    return {
        "voltage_boundary": {**q, "max_sampled_peak_difference_v_per_v": max_diff},
        "ngspice": s,
        "same_passive": {"numerical_multiplier": limit, "independent_checks": ratio["summary"]},
    }


def timing():
    data = validated(read(OUT / "loads-timing.json"))
    tests = loads_feedback
    require(
        data["script_sha256"] == sha(Path(tests.__file__))
        and data["code_sha256"] == code_hash()
        and data["count"] == tests.COUNT
        and set(data["measurements"]) == set(data["summary"]) == set(tests.GROUPS),
        "timing source",
    )
    boards = tests.prepared()
    for name, row in data["measurements"].items():
        require(
            row["distinct"] == len(row["samples_ms"]) == tests.COUNT
            and min(row["samples_ms"]) > 0
            and tests.statistics(row) == data["summary"][name],
            "time distribution",
        )
        again = tests.trial(name, boards)
        require(
            all(row[k] == again[k] for k in ("inputs_sha256", "results_sha256")),
            "timed requests and replies",
        )
    child = data["resident"]
    pair = data["measurements"]["compare"]
    require(
        child["first_response_ms"] > 0
        and child["distinct"] == len(child["samples_ms"]) == tests.COUNT
        and min(child["samples_ms"]) > 0
        and child["summary"] == tests.statistics(child)
        and all(child[k] == pair[k] for k in ("inputs_sha256", "results_sha256")),
        "resident timing and direct replies",
    )
    return {
        **data["summary"],
        "resident": {**child["summary"], "first_response_ms": child["first_response_ms"]},
    }


def audit_loads():
    studies = examples()
    reports = replay.reports()
    data = references(studies, reports)
    data["stream"] = stream_check(studies)
    wave = validated(read(REF / "loads-wave.json"))
    require(
        wave == replay.loaded_wave(validated(read(REF / "multiport.json")), reports),
        "loaded four-drive replay",
    )
    perturbations = {}
    rows = wave["cases"]
    for i, mesh in enumerate(("medium", "fine"), 1):
        info = wave["numerical_sensitivity"][mesh]
        disk, rc = info["passive"], info["rc"]
        forward = disk["diagnostics"]["candidate_over_baseline"]
        nominal = wave["common_passive"][mesh]["upper_factor"]
        if forward["nominal_factor"] is not None:
            require(
                abs(forward["nominal_factor"] - nominal) < 1e-10, "loaded bisection and disk maximum"
            )
        lo, hi = np.asarray(rc["lower_v_per_v"]), np.asarray(rc["upper_v_per_v"])
        interval = info["continuous_rc"]
        lower, upper = (np.asarray(interval[k + "_v_per_v"]) for k in ("lower", "upper"))
        require(
            len(lower) == len(upper) == interval["intervals"] == 180
            and interval["min_pf"] == 0.5
            and interval["max_pf"] == 5
            and np.all(lower <= upper)
            and interval["delta_window_v_per_v"] == [float(lower.min()), float(upper.max())]
            and interval["resolved_lower"] + interval["resolved_higher"] + interval["unresolved"] == 180,
            "continuous capacitor intervals",
        )
        require(
            len(lo) == len(hi) == 181
            and np.all(lo <= hi)
            and rc["resolved_lower"] + rc["resolved_higher"] + rc["unresolved"] == len(lo),
            "perturbed voltage inventory",
        )
        for a in (i - 1, i):
            for b in (i - 1, i):
                first, last = replay.SETS["spacing"]
                v = np.subtract(
                    rows[last]["levels"][b]["peaks_v_per_v"], rows[first]["levels"][a]["peaks_v_per_v"]
                )
                require(
                    np.all((v >= lo - 1e-13) & (v <= hi + 1e-13)),
                    "loaded mesh combinations outside estimate",
                )
                require(
                    np.all((np.minimum(v[1:], v[:-1]) >= lower) & (np.maximum(v[1:], v[:-1]) <= upper)),
                    "mesh endpoint outside continuous interval",
                )
        perturbations[mesh] = {
            "common_passive": disk,
            "rc": {k: v for k, v in rc.items() if not isinstance(v, list)},
            "continuous_rc": {
                k: v for k, v in interval.items() if k not in ("lower_v_per_v", "upper_v_per_v")
            },
        }
    data["loaded_sensitivity"] = perturbations
    study = validated(read(REF / "termination-results.json"))
    require(
        study == loads_terminations.benchmark(read(REF / "multiport.json"), reports),
        "simultaneous termination solutions",
    )
    result = study["summary"]
    require(
        sum(result[k] for k in loads_terminations.LABELS) == result["cases"] == 36
        and result["solver_abstained"] + result["resolved_by_fast"] == 36,
        "missing termination trials",
    )
    for row in study["rows"]:
        require(
            (row["solver_status"] == "abstain") == (row["solver_direction"] is None)
            and (row["solver_status"] == "ok") == (row["solver_metrics"] is not None),
            "termination decision",
        )
        lo, hi = row["reference_window_v_per_v"]
        for base in ("medium", "fine", "cut"):
            for variant in ("medium", "fine", "cut"):
                x = row["baseline"]["peaks"][base]["peak_v_per_v"]
                y = row["candidate"]["peaks"][variant]["peak_v_per_v"]
                require(lo <= y - x <= hi, "termination mesh/time combination outside window")
    data["termination_study"] = result
    dense = validated(read(REF / "termination-frequency.json"))
    require(
        dense == loads_frequency.benchmark(read(REF / "multiport.json"), reports, study)
        and dense["frequency_hz"][::8] == study["frequency_hz"]
        and dense["summary"]["cases"] == 36,
        "nested DFT and terminal recomputation",
    )
    for old, new in zip(study["rows"], dense["rows"], strict=True):
        require(
            old["comparison_sha256"] == new["original_comparison_sha256"]
            and old["solver_direction"] == new["original_verdict"],
            "changed original termination outcome",
        )
        for side in ("baseline", "candidate"):
            peaks = new[side]["fine"]["nested_peaks_v_per_v"]
            sample = new[side]["fine"]["peak_window"]
            curve = sample["magnitude_v_per_v"]
            pos, at = sample["start_index"], sample["peak_index"]
            require(
                pos % 8 == 0
                and len(curve) == 33
                and len(dense["frequency_hz"]) >= pos + len(curve)
                and dense["frequency_hz"][pos] == sample["start_hz"]
                and sample["step_hz"] == 1562500
                and dense["frequency_hz"][pos + at] == new[side]["fine"]["frequency_hz"]
                and curve[at] == max(curve) == peaks[-1]
                and max(curve[::8]) <= peaks[0] + 1e-12,
                "dense peak window",
            )
            require(
                len(peaks) == 4
                and np.min(np.diff(peaks)) >= -1e-12
                and abs(peaks[-1] - new[side]["fine"]["peak_v_per_v"]) < 1e-10,
                "missing or decreasing nested peak",
            )
    data["termination_frequency"] = dense["summary"]
    data.update(fullwave=wave["ranking"], common_passive_3d=wave["common_passive"], timing=timing())
    return {"loads_code_sha256": code_hash(), "loads": data}
