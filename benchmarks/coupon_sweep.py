"""Finite process scenarios on D0. All inputs are illustrative, without probability weights."""

from __future__ import annotations

import json
from itertools import product
from pathlib import Path

import numpy as np

from pcbphys.evaluate import solve
from pcbphys.schema import load_job

ROOT = Path(__file__).resolve().parents[1]
COUPON = ROOT / "examples/coupon/four_wire.json"


def simulate(thickness: float, plating: float, temp: float) -> dict:
    job = load_job(COUPON)
    for layer in job.layers:
        layer.thickness_um = thickness
    # Center spacing is held at 1.565 mm to isolate the sheet-thickness term.
    job.kicad.plating_um = plating
    job.temperature_c = temp
    a = solve(job, base_dir=COUPON.parent)
    report = a.report
    cal, neck, vias = np.diag(a.solution.h)
    return {
        "status": report["status"],
        "reasons": report["quality"]["reasons"],
        "copper_um": thickness,
        "plating_um": plating,
        "temperature_c": temp,
        "cal_mohm": cal * 1000,
        "neck_mohm": neck * 1000,
        "vias_mohm": vias * 1000,
        "neck_over_cal": neck / cal,
        "vias_over_cal": vias / cal,
        "via_path_excess_mohm": 1000 * (vias - cal),
        "input_sha256": report["provenance"]["input_sha256"],
        "result_sha256": report["result_sha256"],
        "code_sha256": report["provenance"]["code_sha256"],
        "mesh_change_uohm": report["quality"]["levels"][-1]["changes"]["h_ohm"]["max_abs_change"] * 1e6,
    }


def run() -> dict:
    points = [(35, 25, 20), *product([30, 40], [20, 30], [20, 50])]
    records = []
    for copper, plating, temp in points:
        row = simulate(copper, plating, temp)
        records.append(row)
        print(
            f"{copper:2} um, {plating:2} um via, {temp:2} C  {row['status']:7}"
            f"  CAL {row['cal_mohm']:.5f}   A {row['neck_mohm']:.5f}   B {row['vias_mohm']:.5f}"
            f"   A/CAL {row['neck_over_cal']:.6f}  B/CAL {row['vias_over_cal']:.6f}",
            flush=True,
        )
    accepted = all(r["status"] == "ok" for r in records)
    fields = [
        "cal_mohm",
        "neck_mohm",
        "vias_mohm",
        "neck_over_cal",
        "vias_over_cal",
        "via_path_excess_mohm",
    ]
    envelope = (
        {name: [min(r[name] for r in records), max(r[name] for r in records)] for name in fields}
        if accepted
        else None
    )
    return {
        "scope": "Nominal plus eight illustrative combinations. No probability or coverage claim.",
        "status": "ok" if accepted else "abstain",
        "sampled_range": envelope,
        "runs": records,
    }


if __name__ == "__main__":
    result = run()
    target = ROOT / "artifacts/coupon_sweep.json"
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    if result["status"] != "ok":
        raise SystemExit("One or more numerical checks failed")
