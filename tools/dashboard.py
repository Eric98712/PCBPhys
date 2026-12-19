"""Build the self-contained shared-return experiment from the actual two FEM basis fields."""

from __future__ import annotations

import base64
import json
from pathlib import Path

import matplotlib.tri as mtri
import numpy as np

from pcbphys.evaluate import solve_file

ROOT = Path(__file__).resolve().parents[1]


def build(destination: Path) -> None:
    a = solve_file(ROOT / "examples/shared_return.json")
    net = a.network
    if net.ports != ("power", "analog") or net.observations != ("remote", "local"):
        raise ValueError("Unexpected port/probe order in shared_return.json")
    sol = a.solution
    d = sol.domain
    x, y = d.xy.T
    mesh = mtri.Triangulation(x, y, d.triangles)
    width, height = 480, 200
    gx, gy = np.meshgrid((np.arange(width) + 0.5) * 24 / width, (np.arange(height) + 0.5) * 10 / height)
    cell = mesh.get_trifinder()(gx, gy)
    channels = []
    for drive in np.eye(2):
        field = sol.fields(drive)
        potential = field["potential_v"]
        ground = potential[(x == 0)].mean()
        values = mtri.LinearTriInterpolator(mesh, potential - ground)(gx, gy).filled(np.nan) * 1e3
        current = field["j_a_per_mm2"][cell]
        current[cell < 0] = np.nan
        channels.extend([values, current[:, :, 0], current[:, :, 1]])
    pixels = np.stack(channels, axis=-1).astype("<f4")
    # Float32 is for drawing only. Report values use the float64 response matrices.
    payload = {
        "w": width,
        "h": height,
        "z": net.z_ohm.tolist(),
        "hmat": net.h_ohm.tolist(),
        "dz": net.delta_z_ohm.tolist(),
        "dh": net.delta_h_ohm.tolist(),
        "power": [m.tolist() for m in net.power_bounds],
        "rel": net.relative_tolerance,
        "abs": net.absolute_tolerance_ohm,
        "nodes": len(d.xy),
        "triangles": len(d.area),
        "hash": a.report["result_sha256"],
        "pixels": base64.b64encode(pixels.tobytes()).decode("ascii"),
    }
    template = Path(__file__).with_name("dashboard.template.html").read_text(encoding="utf-8")
    destination.parent.mkdir(exist_ok=True, parents=True)
    destination.write_text(
        template.replace("__PAYLOAD__", json.dumps(payload, separators=(",", ":"))), encoding="utf-8"
    )


if __name__ == "__main__":
    build(ROOT / "artifacts" / "shared-return.html")
