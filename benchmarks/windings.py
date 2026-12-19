"""Reconstruct printed spirals for a public low-frequency comparison.

Nguyen and Blanchette (2020), Electronics 9, 875, Tables 5–6.
https://doi.org/10.3390/electronics9050875
The authors report VNA averages over 5–7 kHz, not four-terminal DC readings.
"""

from __future__ import annotations

import argparse
import csv
import json
from math import pi
from pathlib import Path

import numpy as np

from pcbphys.evaluate import solve

MEASUREMENTS = Path(__file__).parent / "data/windings.csv"
PAPER_SIGMA = 50.65e6


def data() -> list[dict]:
    with MEASUREMENTS.open(encoding="utf-8", newline="") as f:
        return [
            {
                key: int(value) if key in {"group", "pcb", "turns"} else float(value)
                for key, value in row.items()
            }
            for row in csv.DictReader(f)
        ]


def winding(row: dict, segments: int = 144, max_edge_mm: float = 2.0) -> dict:
    # Only design fields are read here. Measured values are held out of the job.
    turns, width = row["turns"], row["width_mm"]
    theta = np.linspace(0, 2 * pi * turns, turns * segments + 1)
    r = row["rin_mm"] + (row["pitch_mm"] / (2 * pi)) * theta
    if abs(r[-1] - row["rout_mm"]) > 1e-9:
        raise ValueError("Inconsistent turn pitch and outer radius")
    directions = np.column_stack([np.cos(theta), np.sin(theta)])
    directions[::segments] = (1, 0)
    inside, outside = [
        (directions * (r + offset)[:, None]).tolist() for offset in (-width / 2, width / 2)
    ]
    surface = {"layer": "Cu", "net": "coil"}
    return {
        "format": "pcbphys.dc/1",
        "name": f"Printed spiral, {turns} turns, width {width} mm",
        "layers": [{"id": "Cu", "z_mm": 0, "thickness_um": row["thickness_um"]}],
        "material": {
            "rho20_ohm_m": 1 / PAPER_SIGMA,
            "alpha_per_k": 0,
            "source": "Nguyen & Blanchette, Electronics 9 (2020) 875, p.7. Fixed model conductivity",
        },
        "copper": [{**surface, "outline_mm": inside + outside[::-1]}],
        "contacts": [
            {**surface, "id": "inner", "edge_mm": [inside[0], outside[0]]},
            {**surface, "id": "outer", "edge_mm": [inside[-1], outside[-1]]},
        ],
        "ports": [{"id": "winding", "positive": "inner", "negative": "outer"}],
        "settings": {"max_edge_mm": max_edge_mm, "levels": 2},
    }


def run() -> dict:
    records = []
    for row in data():
        variants = []
        for n in (144, 288):
            a = solve(winding(row, n))
            q = a.report["quality"]
            final = q["levels"][-1]
            variants.append(
                {
                    "segments_per_turn": n,
                    "status": a.report["status"],
                    "reasons": q["reasons"],
                    "mohm": a.report["z_ohm"][0][0] * 1000,
                    "mesh_nodes": final["mesh_nodes"],
                    "mesh_change_mohm": final["changes"]["z_ohm"]["max_abs_change"] * 1000,
                    "flux_indicator": q["flux_indicator"]["max"],
                    "checks": final["checks"],
                    "geometry_sha256": a.report["provenance"]["geometry_sha256"],
                }
            )
        predicted = variants[-1]["mohm"]
        observed = row["measured_mohm"]
        # Simple length/width baseline. No parameter is estimated from the data.
        length_mm = pi * row["turns"] * (row["rin_mm"] + row["rout_mm"])
        baseline = 1000 * length_mm / (PAPER_SIGMA * row["thickness_um"] * 1e-6 * row["width_mm"])
        records.append(
            {
                **row,
                "variants": variants,
                "fem_mohm": predicted,
                "baseline_mohm": baseline,
                "difference_mohm": predicted - observed,
                "difference_pct": 100 * (predicted / observed - 1),
                "alternate_copper_mohm": predicted * (1.724e-8 * PAPER_SIGMA),
                "polygon_change_pct": 100 * (predicted / variants[0]["mohm"] - 1),
            }
        )
        print(
            f"{row['group']}.{row['pcb']}  {a.report['status']:8} FEM={predicted:8.4f}  "
            f"VNA={observed:8.4f} mOhm   delta={records[-1]['difference_pct']:+.3f}%"
            f"  polygon={records[-1]['polygon_change_pct']:+.4f}%",
            flush=True,
        )

    def mape(key):
        return float(np.mean([100 * abs(x[key] / x["measured_mohm"] - 1) for x in records]))

    accepted = sum(all(s["status"] == "ok" for s in r["variants"]) for r in records)
    summary = {
        "source": "https://doi.org/10.3390/electronics9050875",
        "source_pdf_sha256": "a5bbc5d83a424dec875181ee589ddd815c1b28df02745d27e9798f64335e39d1",
        "scope": "published 5-7 kHz VNA measurements versus reconstructed DC sheets, not blind data",
        "sigma_s_per_m": PAPER_SIGMA,
        "accepted": accepted,
        "total": len(records),
        "fem_mape_pct": mape("fem_mohm"),
        "baseline_mape_pct": mape("baseline_mohm"),
        "alternate_copper_mape_pct": mape("alternate_copper_mohm"),
        "max_abs_delta_pct": max(abs(r["difference_pct"]) for r in records),
        "max_polygon_change_pct": max(abs(r["polygon_change_pct"]) for r in records),
        "code_sha256": a.report["provenance"]["code_sha256"],
    }
    return {"summary": summary, "results": records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--output", type=Path, default=Path("artifacts/windings.json"))
    args = parser.parse_args()
    result = run()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(result["summary"])
    if result["summary"]["accepted"] != result["summary"]["total"]:
        raise SystemExit("A winding failed numerical checks; inspect the full record")


if __name__ == "__main__":
    main()
