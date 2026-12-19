"""Compare the general PCB/periodic-shell solver against independent cylindrical modes."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from pcbphys.evaluate import solve

ROOT = Path(__file__).resolve().parents[1]


def sector_task(h, width, orientation, sides=96, edge=0.06, levels=2, model="shell"):
    if width not in (45, 90) or orientation not in ("same", "opposite") or sides % 16:
        raise ValueError("Use 45° or 90° electrodes and a multiple of 16 sides")
    angles = np.arange(sides) * 2 * np.pi / sides
    xy = 0.6 * np.column_stack([np.cos(angles), np.sin(angles)])
    layers = ["F", "B"]
    half = sides * width // 720
    contacts = []
    for k, layer in enumerate(layers):
        offset = sides // 2 if k and orientation == "opposite" else 0
        idx = (np.arange(-half, half + 1) + offset) % sides
        contacts.append(
            {"id": layer, "layer": layer, "net": "P", "mode": "uniform", "edge_mm": xy[idx].tolist()}
        )
    return {
        "format": "pcbphys.dc/1",
        "name": f"Via {model}, {width} degrees {orientation}",
        "layers": [{"id": name, "z_mm": k * h, "thickness_um": 35} for k, name in enumerate(layers)],
        "copper": [{"layer": name, "net": "P", "outline_mm": xy.tolist()} for name in layers],
        "vias": [
            {
                "id": "V",
                "at_mm": [0, 0],
                "net": "P",
                "layers": layers,
                "drill_mm": 0.5,
                "plating_um": 25,
                "model": model,
            }
        ],
        "contacts": contacts,
        "ports": [{"id": "drive", "positive": "F", "negative": "B"}],
        "settings": {"via_sides": sides, "max_edge_mm": edge, "levels": levels},
    }


def run():
    data = json.loads((ROOT / "benchmarks/via3d/shell_analytic.json").read_bytes())
    for row in data:
        h, width, side = row["height_mm"], row["aperture_deg"], row["orientation"]
        runs = []
        for sides, edge in [(48, 0.09), (96, 0.045)]:
            a = solve(sector_task(h, width, side, sides, edge))
            r = a.report
            level = r["quality"]["levels"][-1]
            resistance = float(a.solution.z[0, 0])
            runs.append(
                {
                    "sides": sides,
                    "edge_mm": edge,
                    "levels": 2,
                    "model_ohm": resistance,
                    "vs_shell_analytic_percent": 100 * (resistance / row["shell_ohm"] - 1),
                    "vs_solid_percent": 100 * (resistance / row["solid_ohm"] - 1),
                    "checks": level["checks"],
                    "status": r["status"],
                    "reasons": r["quality"]["reasons"],
                    "wall_triangles": level["wall_triangles"],
                    "wall": r["cases"][0]["links"][0],
                    "flux_indicator": r["quality"]["flux_indicator"]["max"],
                    "mesh_change_ohm": r["mesh_delta"]["z_ohm"][0][0],
                    "result_sha256": r["result_sha256"],
                }
            )
            print(
                f"{h} {width} {side} {sides}: {resistance * 1e6:.4f} uOhm "
                f"analytic {runs[-1]['vs_shell_analytic_percent']:+.4f}%, "
                f"solid {runs[-1]['vs_solid_percent']:+.4f}%, {r['status']} {runs[-1]['reasons']}",
                flush=True,
            )
        row["fem"] = runs
    target = ROOT / "artifacts" / "shell.json"
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    if any(
        abs(r["fem"][-1]["vs_shell_analytic_percent"]) > 0.5 or r["fem"][-1]["status"] != "ok"
        for r in data
    ):
        raise SystemExit("Inspect unresolved or out-of-tolerance shell cases")


if __name__ == "__main__":
    run()
