"""Revisit all eligible C0 contact scenarios with local P2/BDM1 refinement."""

from __future__ import annotations

import json
from collections import Counter
from itertools import product
from pathlib import Path

from benchmarks.return_sweep import BOUNDS, RANGE, WIDTHS, scenario, setup
from pcbphys.contract import decode
from pcbphys.enclosure import enclose
from pcbphys.evaluate import solve
from pcbphys.limits import compare_voltage, enclosed_ranges

OUT = Path(__file__).resolve().parents[1] / "artifacts"


def selection():
    rows = decode((OUT / "return_sweep.json").read_bytes())["runs"]
    return [r for r in rows if not r["contact"].startswith("rho_")]


def _partition(report, spec, regular):
    """Re-use one matrix to tighten the sufficient width check over four sub-boxes."""
    if not any(t["width_check"]["status"] == "undetermined" for t in regular["targets"]):
        return []
    pieces = {}
    for port, (lo, hi) in spec["currents_a"].items():
        mid = lo / 2 + hi / 2
        pieces[port] = [[lo, mid], [mid, hi]]
    checks = []
    for choice in product(*pieces.values()):
        partial = {**spec, "currents_a": dict(zip(pieces, choice, strict=True))}
        result = enclosed_ranges(report, partial)
        checks.append(
            {
                "currents_a": partial["currents_a"],
                "evaluation_sha256": result["evaluation_sha256"],
                "width_check": {t["id"]: t["width_check"] for t in result["targets"]},
            }
        )
    return checks


def row_summary(row, report, spec):
    if report["result_sha256"] != row["result_sha256"] or report["method"] != "p2_hybrid_bdm1":
        raise ArithmeticError("Changed input on the paired C0 scenario")
    regular = enclosed_ranges(report, spec)
    tighter = decode(json.dumps(spec))
    tighter["targets"][1]["limit_v"] = 6e-6
    strict = enclosed_ranges(report, tighter)
    pieces = _partition(report, spec, regular)
    whole = {r["id"]: r["width_check"] for r in regular["targets"]}
    widths = {
        k: v["status"] == "within"
        or bool(pieces)
        and all(p["width_check"][k]["status"] == "within" for p in pieces)
        for k, v in whole.items()
    }
    intervals = {
        k: {name: [v * 1e6 for v in pair] for name, pair in case["observation_interval_v"].items()}
        for k, case in report["cases"].items()
    }
    for key, values in intervals.items():
        for name, (lo, hi) in values.items():
            a, b = row["intervals_uv"][key][name]
            if max(a, lo) > min(b, hi):
                raise ArithmeticError("Disjoint uniform and adaptive intervals")
    return {
        **{k: row[k] for k in ("neck_mm", "top_copper_um", "contact", "result_sha256")},
        "enclosure_sha256": report["enclosure_sha256"],
        "active_triangles": report["checks"]["active_triangles"],
        "adaptive_steps": report["adaptive_steps"],
        "intervals_uv": intervals,
        "budgets": {r["id"]: r["budget"] for r in regular["targets"]},
        "worst_abs_uv": {
            r["id"]: [v * 1e6 for v in r["worst_abs_interval_v"]] for r in regular["targets"]
        },
        "width_check": whole,
        "width_subboxes": pieces,
        "width_verified": widths,
        "near_6uv": strict["targets"][1]["budget"],
    }


def summarize(rows, reports, spec):
    short = [row_summary(row, r, spec) for row, r in zip(rows, reports, strict=True)]
    grouped = {}
    for row, r in zip(short, reports, strict=True):
        by_width = grouped.setdefault((row["contact"], row["top_copper_um"]), {})
        by_width[row["neck_mm"]] = r
    pairs = []
    for (contact, t), g in grouped.items():
        if set(g) != set(WIDTHS):
            raise ArithmeticError("Each group needs all three widths")
        diff = compare_voltage(g[1], g[3], spec, margin_v=1e-6)
        pairs.append(
            {
                "contact": contact,
                "top_copper_um": t,
                "left_enclosure_sha256": g[1]["enclosure_sha256"],
                "right_enclosure_sha256": g[3]["enclosure_sha256"],
                "targets": diff["targets"],
            }
        )
    return {
        "scope": "45 C0 scenarios with ideal or uniform contacts. The other 27 include interface resistance and stay on P1/RT0. No hardware data.",
        "range": spec,
        "runs": short,
        "one_vs_three_margin_v": 1e-6,
        "paired": pairs,
        "summary": {
            "total": len(rows),
            "both_widths_within": sum(
                all(v["status"] == "within" for v in r["width_check"].values()) for r in short
            ),
            "subdivided_boxes": sum(bool(r["width_subboxes"]) for r in short),
            "both_widths_after_subdivision": sum(all(r["width_verified"].values()) for r in short),
            "near_6uv_counts_by_thickness": {
                str(t): dict(Counter(r["near_6uv"] for r in short if r["top_copper_um"] == t))
                for t in sorted({r["top_copper_um"] for r in short})
            },
            "paired_decisions": {
                name: dict(Counter(pair["targets"][i]["decision"] for pair in pairs))
                for i, name in enumerate(("remote", "local"))
            },
            "unresolved_balanced_local": sum(
                r["intervals_uv"]["balanced"]["local"][0]
                <= 0
                <= r["intervals_uv"]["balanced"]["local"][1]
                for r in short
            ),
            "sign_reversed": sum(
                r["intervals_uv"]["power_only"]["local"][1]
                < 0
                < r["intervals_uv"]["analog_only"]["local"][0]
                for r in short
            ),
        },
    }


def run():
    job = setup().job
    rows = selection()
    spec = decode(RANGE.read_bytes())
    results = []
    for row in rows:
        a = solve(scenario(job, row["neck_mm"], row["top_copper_um"], row["contact"]))
        r = enclose(a, adaptive_steps=8)
        row_summary(row, r, spec)
        results.append(r)
        if len(results) % 5 == 0:
            print(len(results), "paired adaptive solves", flush=True)
    save(rows, results, spec)


def save(rows, results, spec):
    report = summarize(rows, results, spec)
    for name, data in [("c0_adaptive", results), ("adaptive_summary", report)]:
        (BOUNDS / (name + ".json")).write_text(
            json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
        )
    print(report["summary"], flush=True)


if __name__ == "__main__":
    run()
