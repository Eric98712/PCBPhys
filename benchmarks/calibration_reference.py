"""Recreate two published hardware holdouts. No new board or blind measurement is claimed."""

from __future__ import annotations

import argparse
import csv
from hashlib import sha256
from pathlib import Path

import numpy as np

from pcbphys import calibration
from pcbphys.contract import decode, digest
from pcbphys.evaluate import _code_hash
from pcbphys.review import check_outputs, emit

ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "benchmarks/data/windings.csv"
FEM = ROOT / "artifacts/windings.json"
TASK = ROOT / "examples/calibration/windings.json"


def winding_task(evidence=FEM):
    """Group by turn count. Three and ten turns fit, the entire middle geometry is held out."""
    dataset = decode(evidence.read_bytes())
    summary = dataset["summary"]
    if summary["code_sha256"] != _code_hash() or summary["accepted"] != 9 or summary["total"] != 9:
        raise ValueError("Recompute the nine DC winding predictions first")
    rows = CSV.read_bytes().splitlines()
    plan = {
        "format": "pcbphys.calibration.plan/1",
        "name": "Within-family printed spiral holdout",
        "protocol": {
            "board_family": "Nguyen and Blanchette printed spirals, 70 um copper",
            "source": summary["source"],
            "instrument": "VNA, published 5 to 7 kHz mean",
            "calibration": "Published table only. Raw instrument calibration and uncertainty unavailable.",
            "fixture": "Terminal contacts not de-embedded here. Full-width radial DC contacts assumed.",
            "conditions": "70 um nominal copper, 6 mm pitch. 50.65 MS/m DC sheet model. Same paper, no new hardware.",
            "model_revision": summary["code_sha256"],
            "evidence": "published",
            "quantity": "resistance_mohm",
        },
        "method": "relative_scale",
        "specimens": [],
    }
    measurements = []
    records = csv.DictReader([line.decode("utf-8") for line in rows])
    for row, line, result in zip(records, rows[1:], dataset["results"], strict=True):
        if any(float(row[k]) != result[k] for k in row):
            raise ValueError("Mismatched winding or measurement row")
        variant = result["variants"][-1]
        if variant["status"] != "ok" or result["fem_mohm"] != variant["mohm"]:
            raise ValueError("Use only accepted, finest polygon results")
        specimen = f"group-{row['group']}-pcb-{row['pcb']}"
        # The prediction identity deliberately excludes the observed resistance.
        design = {k: float(row[k]) for k in row if k not in {"measured_mohm", "paper_simulated_mohm"}}
        pred_id = digest(
            {
                "design": design,
                "geometry": variant["geometry_sha256"],
                "code": summary["code_sha256"],
                "mohm": variant["mohm"],
            }
        )
        plan["specimens"].append(
            {
                "id": specimen,
                "group": f"{row['turns']}-turn",
                "role": "holdout" if row["group"] == "2" else "fit",
                "prediction_sha256": pred_id,
                "geometry_sha256": variant["geometry_sha256"],
                "predicted": variant["mohm"],
                "features": {
                    k: design[k] for k in ("turns", "width_mm", "thickness_um", "pitch_mm", "rin_mm")
                },
            }
        )
        measurements.append(
            {
                "specimen": specimen,
                "readings": [float(row["measured_mohm"])],
                "raw_sha256": sha256(line).hexdigest(),
            }
        )
    return {
        "format": "pcbphys.calibration/1",
        "name": "Published resistance, group 2 held out",
        **calibration.freeze(plan),
        "measurements": measurements,
    }


def vna():
    """Use only the four short lines for TUG calibration and propagation extraction."""
    from skrf import __version__ as skrf_version
    from skrf.calibration import TUGMultilineTRL
    from validation import rf

    lines, lengths, switch, short, _ = rf.load()
    cal = TUGMultilineTRL(
        line_meas=lines[:-1],
        line_lengths=lengths[:-1],
        er_est=rf.TRL_ER_EST,
        reflect_meas=short,
        reflect_est=-1,
        switch_terms=switch,
    )
    held = cal.apply_cal(lines[-1])
    f = held.f
    ee, _ = rf.microstrip(rf.REF_WIDTH_MM, rf.HEIGHT_MM, rf.ER)
    nominal = 2j * np.pi * f * np.sqrt(ee) / rf.C0
    reference = held.s[:, 1, 0]
    gamma = cal.gamma
    if not (np.isfinite(gamma).all() and np.all(gamma.real >= 0) and np.all(gamma.imag > 0)):
        raise ArithmeticError("Invalid propagation constant")
    if not np.isfinite(reference).all() or np.any(abs(reference) < 1e-10):
        raise ArithmeticError("Invalid held line")

    def score(g, band):
        ratio = reference[band] / np.exp(-g[band] * lengths[-1])
        return {
            "magnitude_mae_db": float(np.mean(abs(20 * np.log10(abs(ratio))))),
            "wrapped_phase_mae_deg": float(np.mean(abs(np.angle(ratio, deg=True)))),
        }

    meta = decode((rf.DATA / "provenance.json").read_bytes())
    return {
        "kit": meta["upstream"],
        "revision": meta["revision"],
        "skrf": skrf_version,
        "manifest_sha256": sha256((rf.DATA / "provenance.json").read_bytes()).hexdigest(),
        "loader_sha256": sha256(Path(rf.__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
        "fit_line_mm": [x * 1000 for x in lengths[:-1]],
        "holdout_line_mm": lengths[-1] * 1000,
        "assumed_er": rf.ER,
        "nominal_effective_er": float(ee),
        "calibration": "TUG multiline TRL, four lines, short and two switch terms, TRL impedance",
        "scope": "Single published kit. Prediction on a withheld length at the same frequencies.",
        "bands": [
            {
                "points": int(band.sum()),
                "first_hz": float(f[band][0]),
                "last_hz": float(f[band][-1]),
                "nominal": score(nominal, band),
                "transfer": score(gamma, band),
            }
            for band in (f <= 6e9, f > 6e9)
        ],
    }


def run():
    task = winding_task()
    if task != decode(TASK.read_bytes()):
        raise ValueError("Example disagrees with the winding inputs or DC predictions")
    report = calibration.solve(task)
    result = {
        "format": "pcbphys.calibration.reference/1",
        "driver_sha256": sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
        "csv_sha256": sha256(CSV.read_bytes()).hexdigest(),
        "scope": "published_holdouts_only",
        "windings": report,
        "vna": vna(),
    }
    result["result_sha256"] = digest(result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--out", type=Path)
    args = parser.parse_args()
    check_outputs(inputs=[CSV, FEM, TASK], out=args.out, html=None)
    emit(run(), args.out)


if __name__ == "__main__":
    main()
