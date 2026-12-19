"""Optional link to the PCBPhys DC solver for the ideal complete annular electrode."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from benchmarks.via3d.check import BORE, FOIL, HEIGHTS, LAND, RHO, WALL, barrel_r, sheet_r

from pcbphys.evaluate import solve


def job(h, sides, step):
    angle = np.arange(sides) * (2 * np.pi / sides)

    def ring(radius):
        return (radius * np.column_stack([np.cos(angle), np.sin(angle)])).tolist()

    # An ideal annular contact immediately outside LAND fixes that boundary.
    # The rest of the added extension is equipotential, with no loss.
    layers = ["F.Cu", "B.Cu"]
    sheets = [{"layer": layer, "net": "via", "outline_mm": ring(LAND + 0.08)} for layer in layers]
    return {
        "format": "pcbphys.dc/1",
        "name": "Annular electrode via",
        "material": {"rho20_ohm_m": RHO, "source": "Benchmark nominal copper"},
        "layers": [
            {"id": name, "thickness_um": FOIL * 1000, "z_mm": index * h}
            for index, name in enumerate(layers)
        ],
        "copper": sheets,
        "vias": [
            {
                "id": "V",
                "layers": layers,
                "at_mm": [0, 0],
                "net": "via",
                "drill_mm": BORE * 2,
                "plating_um": WALL * 1000,
                "model": "axial",
            }
        ],
        "contacts": [{**s, "id": s["layer"], "holes_mm": [ring(LAND)]} for s in sheets],
        "ports": [{"id": "drive", "positive": layers[0], "negative": layers[1]}],
        "settings": {"via_sides": sides, "levels": 2, "max_edge_mm": step},
    }


def run():
    results = []
    for h in HEIGHTS:
        for sides, step in ((48, 0.1), (96, 0.05), (192, 0.025)):
            report = solve(job(h, sides, step)).report
            q = report["quality"]
            resistance = report["z_ohm"][0][0]
            expected = 2 * sheet_r(360, 0) + barrel_r(h)
            record = {
                "height_mm": h,
                "sides": sides,
                "fine_edge_mm": step / 2,
                "nodes": q["levels"][-1]["mesh_nodes"],
                "status": report["status"],
                "reasons": q["reasons"],
                "engine_ohm": resistance,
                "thin_ohm": expected,
                "relative_difference": resistance / expected - 1,
                "flux_indicator": q["flux_indicator"]["max"],
                "through_a_per_a": report["links"][0]["a_per_a"][0],
            }
            results.append(record)
            print(record, flush=True)
    if any(
        abs(item["relative_difference"]) > 5e-4 or item["status"] != "ok"
        for item in results
        if item["sides"] == 192
    ):
        raise ArithmeticError("Fine annulus does not pass the regression criterion")
    return results


if __name__ == "__main__":
    Path(__file__).with_name("engine.json").write_text(
        json.dumps(run(), indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
