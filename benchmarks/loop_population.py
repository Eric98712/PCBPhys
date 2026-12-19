"""Deterministic geometry survey. Numerical challenge, not a hardware accuracy sample.

Keep every generated task, including model abstentions. No fast result is
used to choose the parameters of a reference problem or its acceptance limits.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

from benchmarks.loop_reference import cylinder_collocation
from pcbphys.contract import digest
from pcbphys.loops import barrels, slot
from pcbphys.loops.evaluate import clear_cache, loop_code_hash
from pcbphys.loops.evaluate import evaluate as evaluate_local
from pcbphys.loops.schema import LoopJob, Slot, Via

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "artifacts/loop/reference/survey.json"
SLOT_COUNT = 48
VIA_COUNT = 64
VIA_RETURNS = (1, 2, 3, 4, 6, 8, 10, 12)


def _radical(i, base):
    x, power = 0, 1.0
    while i:
        i, digit = divmod(i, base)
        power /= base
        x += power * digit
    return x


def _logscale(low, high, fraction):
    return low * (high / low) ** fraction


def _opening(i):
    u = [_radical(i, p) for p in [2, 3, 5, 7, 11, 13, 17]]
    h = _logscale(0.065, 0.9, u[0])
    w = _logscale(0.09, 7.8, u[1]) * h
    x = _logscale(0.27, 93.0, u[2]) * h
    # Uncovered slot length and unequal lateral projection beyond the trace.
    spare = _logscale(0.55, 129.0, u[3]) * h
    share = 0.1 + 0.8 * u[4]
    left = w / 2 + share * spare
    right = w / 2 + (1 - share) * spare
    return {
        "kind": "slot",
        "height_mm": h,
        "width_mm": w,
        "negative_mm": max(w / 2 + 2.01 * h, left + h * _logscale(0.26, 110, u[5])),
        "positive_mm": max(w / 2 + 2.01 * h, right + h * _logscale(0.26, 110, u[6])),
        "aperture": {"along_mm": x, "across_mm": left + right, "offset_mm": (right - left) / 2},
    }


def _group(i):
    count = VIA_RETURNS[(i - 1) % len(VIA_RETURNS)]
    u = [_radical(i, p) for p in [3, 5, 7, 11, 13, 17]]
    h = _logscale(0.13, 2.4, u[0])
    rs = _logscale(0.065, 0.32, u[1])
    ap = (1.5 + 1.8 * u[2]) * rs
    rmax = _logscale(0.085, 0.26, u[3])
    # Fixed angular separation sets a lower radius for any two ground barrels.
    minimum = (1.12 * rmax / math.sin(math.pi / count)) if count > 1 else 0
    clearance = rmax * _logscale(0.12, 19, u[4])
    ground = []
    for j in range(count):
        radius = rmax * (0.54 + 0.46 * _radical(i * 13 + j, 2))
        angle = 2 * math.pi * (u[5] + j / count)
        distance = max(minimum, ap + radius + clearance) * (1 + 0.25 * (j % 3))
        ground.append(
            {
                "id": f"g{j}",
                "x_mm": distance * math.cos(angle),
                "y_mm": distance * math.sin(angle),
                "radius_mm": radius,
            }
        )
    return {
        "kind": "via",
        "height_mm": h,
        "antipad_radius_mm": ap,
        "signal": {"id": "s", "x_mm": 0.0, "y_mm": 0.0, "radius_mm": rs},
        "returns": ground,
    }


def _rounded(value):
    if isinstance(value, float):
        return round(value, 10)
    if isinstance(value, list):
        return [_rounded(q) for q in value]
    if isinstance(value, dict):
        return {k: _rounded(q) for k, q in value.items()}
    return value


def tasks():
    for family, count, build in [("slot", SLOT_COUNT, _opening), ("via", VIA_COUNT, _group)]:
        for i in range(1, count + 1):
            geometry = _rounded(build(i))
            yield LoopJob(
                name=f"{family}_{i:03d}",
                geometry=geometry,
                format="pcbphys.loop/1",
                test_frequency_hz=10e6,
                reference_ohm=50.0,
                er=4.2,
                source="Deterministic numerical survey. Explicit ideal geometry, no hardware.",
            )


def _higher_order(g, retry=False):
    trials = []
    levels = ((28, 3.0), (32, 4.5)) if retry else ((20, 3.0), (24, 4.5))
    for n, extent in levels:
        r = slot.solve_level(g, n, extent)
        trials.append(
            {
                "order": n,
                "extent": extent,
                "inductance_nh": r["excess_nh"],
                "fractions": [r["negative_fraction"], r["positive_fraction"]],
                "residual": r["residual"],
            }
        )
    return trials


def _point_sources(g, use_aperture, levels=(32, 64)):
    if use_aperture:
        # Independent method receives the effective conductor radius directly.
        fields = g.model_dump()
        fields["signal"]["radius_mm"] = fields.pop("antipad_radius_mm")
        g = Via.model_validate(fields)
    trials = []
    for n in levels:
        r = cylinder_collocation(g, n)
        trials.append(
            {
                "sources_per_circle": n,
                "inductance_nh": r["section_nh"],
                "fractions": r["return_fractions"],
                "surface_relative": r["surface_relative"],
            }
        )
    return trials


def _fraction_diff(left, right):
    return max(abs(u - v) for u, v in zip(left, right, strict=True))


def compare(primary, reference, method):
    first, last = reference[-2:]
    drift = abs(first["inductance_nh"] / last["inductance_nh"] - 1)
    split_drift = _fraction_diff(first["fractions"], last["fractions"])
    if method == "higher_order":
        steady = max(r["residual"] for r in reference) <= 1e-7
    else:
        steady = last["surface_relative"] <= 2e-4
    steady &= drift <= 0.003 and split_drift <= 0.002
    row = {
        "method": method,
        "primary": primary,
        "reference": reference,
        "reference_relative_change": drift,
        "reference_fraction_change": split_drift,
        "reference_resolved": bool(steady),
        "relative_difference": None,
        "max_fraction_difference": None,
    }
    if steady:
        row["relative_difference"] = primary["inductance_nh"] / last["inductance_nh"] - 1
        row["max_fraction_difference"] = _fraction_diff(primary["fractions"], last["fractions"])
    return row


def row_for(job):
    g = job.geometry
    is_slot = isinstance(g, Slot)
    if (slot if is_slot else barrels).screen(g):
        raise ValueError("The survey generator left the geometric domain: " + job.name)
    fast = evaluate_local(job, g, {"type": "explicit"})
    row = {"input": job.model_dump(), "status": fast["status"], "reasons": fast["quality"]["reasons"]}
    if job.settings.refine_on_failure:
        row["refinement"] = fast["quality"]["refinement"]
    if fast["status"] != "ok":
        return row
    m = fast["metrics"]
    row["numerical_changes"] = {
        k: fast["quality"][k] for k in ("max_fraction_change", "max_relative_change")
    }
    if is_slot:
        primary = {
            "inductance_nh": m["value_nh"],
            "fractions": [m["negative_fraction"], m["positive_fraction"]],
        }
        row["slot"] = compare(primary, _higher_order(g, job.settings.refine_on_failure), "higher_order")
    else:
        for label, data, use_ap in [
            ("barrel", m, False),
            ("aperture", m["alternative_aperture_source"], True),
        ]:
            primary = {
                "inductance_nh": data["value_nh"],
                "fractions": [data["return_fractions"][v.id] for v in g.returns],
            }
            ref = _point_sources(g, use_ap)
            comparison = compare(primary, ref, "circle_collocation")
            if not comparison["reference_resolved"]:
                # Keep the inconclusive low-order results. The external reference
                # resolution changes only when its own checks fail.
                ref += _point_sources(g, use_ap, levels=(96, 128))
                comparison = compare(primary, ref, "circle_collocation")
            row[label] = comparison
    return row


def summarize(rows):
    report = {}
    for group in ("slot", "barrel", "aperture"):
        family = "slot" if group == "slot" else "via"
        sample = [r for r in rows if r["input"]["geometry"]["kind"] == family]
        accepted = [r for r in sample if r["status"] == "ok"]
        paired = [r for r in accepted if r[group]["reference_resolved"]]
        report[group] = {
            "generated": len(sample),
            "accepted": len(accepted),
            "reference_resolved": len(paired),
            "reasons": dict(Counter(reason for row in sample for reason in row["reasons"])),
        }
        for measure in ("relative_difference", "max_fraction_difference"):
            values = [abs(r[group][measure]) for r in paired]
            if not values:
                raise ArithmeticError("No stable reference pairs in " + group)
            report[group][measure] = {
                "median_abs": float(np.median(values)),
                "p95_abs": float(np.quantile(values, 0.95)),
                "max_abs": max(values),
                "worst": paired[int(np.argmax(values))]["input"]["name"],
            }
    return report


def retry_job(job):
    settings = job.settings.model_copy(update={"refine_on_failure": True})
    return job.model_copy(update={"settings": settings})


def with_retries(rows, retries):
    return [retries.get(r["input"]["name"], r) for r in rows]


def evaluate():
    clear_cache()
    jobs = list(tasks())
    rows = []
    for i, job in enumerate(jobs, 1):
        rows.append(row_for(job))
        if i % 8 == 0:
            print(f"Numerical survey {i}/{len(jobs)}", flush=True)
    retries = {
        job.name: row_for(retry_job(job))
        for job, row in zip(jobs, rows, strict=True)
        if row["status"] == "abstain"
    }
    return {
        "format": "pcbphys.loop.survey/1",
        "processor_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "collocation_sha256": hashlib.sha256(
            (ROOT / "benchmarks/loop_reference.py").read_bytes()
        ).hexdigest(),
        "code_sha256": loop_code_hash(),
        "inputs_sha256": digest([j.model_dump() for j in jobs]),
        "hardware_validation": "not_established",
        "evidence": "deterministic_numerical_challenge_only",
        "limitations": [
            "This is a deterministic design, not a random sample of manufactured PCBs.",
            "Aperture stream checks reuse the same equations and code at higher orders and a larger window.",
            "Both barrel variants use the same 64 input geometries. Count each transition only once.",
            "Quantiles exclude abstentions and unresolved reference changes. Counts retained separately.",
            "The optional retry policy was explored on these same cases. This is not a blinded score.",
        ],
        "summary": summarize(rows),
        "rows": rows,
        "retries": retries,
        "summary_after_refinement": summarize(with_retries(rows, retries)),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("-o", type=Path, default=OUTPUT)
    args = cli.parse_args()
    data = evaluate()
    args.o.parent.mkdir(parents=True, exist_ok=True)
    args.o.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(data["summary"], indent=2))
