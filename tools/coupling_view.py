"""Build a self-contained two-line explorer from the public evaluation records."""

from __future__ import annotations

import argparse
import json

import numpy as np
from benchmarks import coupling_refinement, coupling_survey
from benchmarks.coupling_feedback import candidate
from benchmarks.coupling_windows import metrics

from pcbphys import __version__
from pcbphys.contract import decode, digest
from pcbphys.coupling import code_hash
from tools.candidate_replay import FIXTURES, TIMING
from tools.coupling_replay import OUT, REF, ROOT, read, signed, write


def load_studies():
    info = read(OUT / "loads.json")["studies"]
    timing = read(OUT / "loads-timing.json")
    direct = read(REF / "loads-direct.json")
    views = {}
    for k, study in info.items():
        comp = study["comparison"]
        keys = [comp[side]["design"]["name"] for side in ("baseline", "candidate")]
        if study["caps_pf"] != direct["caps_pf"]:
            raise ValueError("Display capacitances differ")
        views[k] = {
            "caps": study["caps_pf"],
            "keys": keys,
            "decision": comp["status"],
            "diagnostics": comp["quality"]["diagnostics"],
            "reason": comp["quality"]["reasons"],
            "conditions": comp["conditions"],
            "metrics": comp["metrics"],
            "traces": [
                {
                    **study["curves"][key],
                    "checks": direct["cases"][key]["peaks_v_per_v"],
                    "maximum": comp[side]["metrics"]["worst"],
                    "comparison_points": direct["cases"][key]["points"],
                }
                for key, side in zip(keys, ("baseline", "candidate"), strict=True)
            ],
        }
    return {
        "studies": views,
        "shared_passive": info["spacing"]["common_passive"]["metrics"],
        "ac": read(REF / "loads-ac.json")["summary"],
        "timing": timing["summary"],
        "resident": timing["resident"]["summary"],
    }


def proposals():
    data = {}
    for name, (base, source, method, coated) in FIXTURES.items():
        requests = (
            (ROOT / "examples/coupling/candidates" / (source + ".jsonl")).read_bytes().splitlines()
        )
        reports = (OUT / "candidates" / (name + ".jsonl")).read_bytes().splitlines()
        rows = []
        for req, report in zip(map(decode, requests), map(decode, reports), strict=True):
            result = report["result"]
            if req["id"] != report["id"] or not result["candidate_evaluated"]:
                raise ValueError("Unpaired or skipped candidate")
            rows.append(
                {
                    "request": req,
                    "status": report["status"],
                    **{k: result[k] for k in ("metrics", "reasons", "metric")},
                    "scenarios": [
                        {
                            "reasons": v["candidate"]["reasons"],
                            "point": v["candidate"]["coordinates_mm"],
                            "layer": v["candidate"]["affected_reference"],
                            "change": v["change"],
                            "witnesses": [[w["c_pf"], w["delta_v_per_v"]] for w in v["witnesses"]],
                        }
                        for v in result["scenarios"]
                    ],
                }
            )
        args = " --metric next" if method == "next" else f" --load examples/coupling/loads/{method}.load"
        if source == "boards":
            args += " --boards examples/coupling/boards"
        if coated:
            args += ' --add-film 0.015 3.4 "Assumed 15 um"'
        data[name] = {
            "source": source,
            "rows": rows,
            "command": f"python -m pcbphys.feedback.stream examples/coupling/{base}.json" + args,
        }
    measured = read(TIMING)["measurements"]
    return {
        "sets": data,
        "timing": {key: row["median_ms"] for key, row in measured.items() if row.get("evaluated")},
    }


def transfer_samples():
    """Count every decision, retaining a separate denominator for the follow-up."""
    original, retry = read(coupling_survey.RESULT), read(coupling_refinement.DEST)
    if retry["survey_sha256"] != original["result_sha256"]:
        raise ValueError("Stale follow-up")
    groups = {}
    for change in ("all", *original["summary"]["by_change"]):
        a, b = (
            [r for r in result["rows"] if change == "all" or r["change"] == change]
            for result in (original, retry)
        )
        before, after = coupling_survey.summary(a), coupling_survey.summary(b)
        if before["all"]["solver_abstained"] != len(b):
            raise ValueError("Different populations")
        groups[change] = {
            "counts": before["all"],
            "metrics": before["by_metric"],
            "retry": after["all"],
            "reversals": sum(row["reference_direction"] == "reversal" for row in b),
        }
    return groups


def termination_data(raw):
    study = read(REF / "termination-results.json")
    dense = read(REF / "termination-frequency.json")
    if (
        study["multiport_sha256"] != raw["result_sha256"]
        or dense["termination_results_sha256"] != study["result_sha256"]
        or len(study["rows"]) != 36
        or dense["frequency_hz"][::8] != study["frequency_hz"]
        or study["frequency_hz"] != raw["frequency_hz"]
    ):
        raise ValueError("Inconsistent termination data")
    rows = []
    for r, s in zip(study["rows"], dense["rows"], strict=True):
        case = r["case"]
        if s["case_sha256"] != digest(case) or s["original_comparison_sha256"] != r["comparison_sha256"]:
            raise ValueError("Mismatched shunts")
        row = {
            "rs": case["source_ohm"],
            "far": case["far1"]["r_ohm"],
            "near": case["other_victim"]["r_ohm"],
            "pf": case["unknown"]["min_pf"],
            "original": r["solver_direction"],
            "reasons": r["solver_reasons"],
            "reference": r["reference_direction"],
            "comparison": r["comparison"],
            "dense": s["dense_verdict"],
            "recheck": s["original_vs_expanded_reference"],
            "window": r["reference_window_v_per_v"],
        }
        for side in ("baseline", "candidate"):
            peaks = r[side]["peaks"]
            row[side] = {
                "fast": peaks["model"]["peak_v_per_v"] if r["solver_direction"] else None,
                "fine": peaks["fine"]["peak_v_per_v"],
                "dense": s[side]["fine"]["peak_v_per_v"],
                "dense_hz": s[side]["fine"]["frequency_hz"],
                "window": s[side]["fine"]["peak_window"],
            }
        rows.append(row)
    if len({(r["rs"], r["far"], r["near"], r["pf"]) for r in rows}) != 36:
        raise ValueError("Duplicate termination")
    return {"summary": study["summary"], "frequency": dense["summary"], "rows": rows}


def multiport_data():
    raw = read(REF / "multiport.json")
    loads = read(REF / "loads-wave.json")
    check = {k: read(REF / f"spacing-{k}.json") for k in ("next", "fext")}
    if (
        loads["capacitance_pf"] != read(OUT / "loads.json")["studies"]["spacing"]["caps_pf"]
        or loads["multiport_sha256"] != raw["result_sha256"]
        or loads["frequency_hz"] != raw["frequency_hz"]
    ):
        raise ValueError("Different data in loaded and unloaded four-port studies")
    cases = {}
    for name, rows in raw["cases"].items():
        full = read(OUT / (name + ".json"))["sweep"]
        f = np.asarray(full["frequency_hz"])
        idx = np.searchsorted(f, raw["frequency_hz"])
        np.testing.assert_array_equal(f[idx], raw["frequency_hz"])
        s = np.asarray(full["s_real"]) + 1j * np.asarray(full["s_imag"])
        cases[name] = {
            "model": {"next": abs(s[idx, 1, 0]).tolist(), "fext": abs(s[idx, 3, 0]).tolist()},
            "levels": [],
        }
        for row in rows:
            m = np.asarray(row["s_ri"])
            val = abs(m[..., 0] + 1j * m[..., 1])
            cases[name]["levels"].append(
                {
                    "mesh": row["mesh"],
                    "grid": row["grid_points"],
                    "ports": row["ports"],
                    "next": val[:, 1, 0].tolist(),
                    "fext": val[:, 3, 0].tolist(),
                    "checks": row["checks"],
                    "openems": row["openems"],
                }
            )
    return {
        "summary": raw["summary"],
        "cases": cases,
        "frequency": raw["frequency_hz"],
        "ranking": raw["ranking"],
        "loaded": loads["ranking"],
        "terminations": termination_data(raw),
        "same_passive": loads["common_passive"],
        "passive_sensitivity": loads["numerical_sensitivity"]["fine"]["passive"],
        "rc_sensitivity": loads["numerical_sensitivity"]["fine"]["rc"],
        "rc_intervals": {
            k: v
            for k, v in loads["numerical_sensitivity"]["fine"]["continuous_rc"].items()
            if k not in ("lower_v_per_v", "upper_v_per_v", "scope")
        },
        "sampled_rc": {
            k: {"model": v["fast_peaks_v_per_v"], "fine": v["levels"][-1]["peaks_v_per_v"]}
            for k, v in loads["cases"].items()
        },
        "observation": {
            k: {s: v[s] for s in ("status", "reasons", "metrics", "diagnostics")}
            for k, v in check.items()
        },
    }


def assemble(*, draft=False):
    def by_id(path):
        entries = [decode(line) for line in path.read_bytes().splitlines()]
        return {entry["id"]: entry for entry in entries}

    sample = ROOT / "examples/coupling"
    requests = by_id(sample / "tasks.jsonl")
    film_requests = by_id(sample / "coating.jsonl")
    film_results = by_id(OUT / "coating.jsonl")
    if film_results.keys() != film_requests.keys():
        raise ValueError("Coating cases differ")
    runs = [decode(line) for line in (OUT / "evaluations.jsonl").read_bytes().splitlines()]
    if set(requests) != {r["id"] for r in runs}:
        raise ValueError("Cases differ")
    curves = {}
    for item in runs:
        key = item["id"]
        full = read(OUT / (key + ".json"))
        if item["metrics"] != full["metrics"] or item["intervals"] != full["intervals"]:
            raise ValueError(key)
        sweep = full["sweep"]
        if sweep is not None:
            s = np.asarray(sweep["s_real"]) + 1j * np.asarray(sweep["s_imag"])
            curves[key] = {
                "ghz": (np.array(sweep["frequency_hz"]) * 1e-9).round(9).tolist(),
                "next": abs(s[:, 1, 0]).tolist(),
                "fext": abs(s[:, 3, 0]).tolist(),
            }
    study = read(REF / "windows.json")
    records = []
    if not draft or (REF / "public-fields.json").exists():
        fields = read(REF / "public-fields.json")
        for x in fields["records"]:
            b = study["demos"][x["board"]]["windows"][x["number"] - 1]
            records.append(
                {
                    "board": x["board"],
                    "number": x["number"],
                    "length": b["length_mm"],
                    "gap": b["gap_mm"],
                    "widths": b["widths_mm"],
                    "layer": b["layer"],
                    "fast": x["nominal"],
                    "triangles": metrics(x["levels"][-1]),
                }
            )
    wave = None
    if not draft or (REF / "fullwave.json").exists():
        raw = read(REF / "fullwave.json")
        wave = {
            "summary": raw["summary"],
            "frequency": raw["frequency_hz"],
            "cases": {
                key: [
                    {
                        "mesh": v["mesh"],
                        "grid": v["grid_points"],
                        "checks": v["checks"],
                        "next": v["ports"]["next"]["peak_abs"],
                        "fext": v["ports"]["fext"]["peak_abs"],
                        "next_model": v["ports"]["next"]["model_peak_abs"],
                        "fext_model": v["ports"]["fext"]["model_peak_abs"],
                        "openems": v["openems"],
                    }
                    for v in values
                ]
                for key, values in raw["cases"].items()
            },
        }
    sweep = read(OUT / "variations.json")
    ranking = read(REF / "ranking.json")
    grid = [
        {
            "s": v["gap_mm"],
            "l": v["length_mm"],
            "cm": v["integrated_cm_pf"],
            "lm": v["integrated_lm_nh"],
            "next": v["next"],
            "fext": v["fext"],
            "kc": v["max_k_c"],
            "kl": v["max_k_l"],
            "sensitivity": v["sensitivity_abs"],
        }
        for v in sweep["records"]
    ]
    data = {
        "format": "pcbphys.coupling.viewer/1",
        "version": __version__,
        "code": code_hash(),
        "gaps": sweep["gaps_mm"],
        "lengths": sweep["lengths_mm"],
        "grid": grid,
        "example": candidate(0.27, 12),
        "runs": {item["id"]: item for item in runs},
        "coated": film_results,
        "requests": {**requests, **film_requests},
        "curves": curves,
        "timing": read(OUT / "timing.json")["summary"],
        "ranking": {
            "spacing": ranking["spacing"],
            "reversal": ranking["reversal"][0]["comparison"],
            "summary": ranking["summary"],
        },
        "direct": read(REF / "direct.json")["summary"],
        "ac": read(REF / "ngspice.json")["summary"],
        "public": records,
        "summary": study["summary"],
        "survey": transfer_samples(),
        "proposals": proposals(),
        "wave": wave,
        "loads": load_studies(),
        "multiport": multiport_data()
        if not draft or ((REF / "multiport.json").exists() and (REF / "loads-wave.json").exists())
        else None,
    }
    return signed(data)


def render(data):
    template = (ROOT / "tools/coupling_viewer.template.html").read_text(encoding="utf8")
    if template.count("@@COUPLING_DATA@@") != 1:
        raise ValueError("Expected one payload slot")
    payload = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":")).replace(
        "<", r"\u003c"
    )
    return template.replace("@@COUPLING_DATA@@", payload)


def build(draft=False):
    payload = assemble(draft=draft)
    write(OUT / "summary.json", payload)
    (OUT / "index.html").write_text(render(payload), encoding="utf8", newline="\n")
    print(len(payload["grid"]), len(payload["runs"]), payload["result_sha256"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--draft",
        action="store_true",
        help="Allow not-yet-collected external datasets for local UI development",
    )
    build(parser.parse_args().draft)
