"""Isolated six-copper-layer transition fixture, two opposed 50-ohm excitations.

Run under openEMS. No PCBPhys imports. The finite guide is cropped to 10 x 13
mm around the vias. It omits the service pad and trace to that ground pad.
"""

from __future__ import annotations

import argparse
import json
import tempfile
from contextlib import chdir
from hashlib import sha256
from pathlib import Path

import CSXCAD
import numpy as np
import openEMS

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "artifacts/multilayer/reference/via-fdtd"
HEIGHTS = (0.16, 0.18, 0.30, 0.59, 0.16)
EPS = (4.1, 3.7, 4.4, 4.2, 4.1)
T = 0.035
RETURNS = {"near": [1.0], "far": [3.0], "double": [-1.0, 1.0]}
LIMIT = 2.5e-9
END = 1e-12


def setup(solver, name, n):
    cs = CSXCAD.ContinuousStructure()
    solver.SetCSX(cs)
    solver.SetBoundaryCond(["PML_8"] * 6)
    solver.SetGaussExcite(0, 10e9)
    grid = cs.GetGrid()
    grid.SetDeltaUnit(1e-3)
    d = 0.2 / n
    # Same lines for the three placements, including the unused return sites.
    x = np.r_[np.arange(0, 4 * n + 1) * d, 4 - d, 4.0, 4 + d, 5.0, 16.0]
    grid.AddLine("x", np.r_[-x[:0:-1], x].round(10))
    y = np.unique(
        np.concatenate([np.arange(-8 * n, 8 * n + 1) * d, 3.0 + np.arange(-3 * n, 3 * n + 1) * d]).round(
            10
        )
    )
    grid.AddLine("y", np.r_[-17.0, -6.0, y, 7.0, 18.0])
    faces = [[0.0, T]]
    lines = [-11.0, -d, 0.0, T]
    for gap in HEIGHTS:
        z0 = faces[-1][1]
        z1 = round(z0 + gap, 10)
        lines.extend(np.linspace(z0, z1, max(2, round(gap / d)) + 1)[1:])
        lines.append(round(z1 + T, 10))
        faces.append([z1, lines[-1]])
    grid.AddLine("z", np.r_[lines, lines[-1] + d, lines[-1] + 11].round(10))
    for axis in "xyz":
        grid.SmoothMeshLines(axis, 0.9, 1.42)
    axes = [grid.GetLines(i) for i in range(3)]
    if min(np.min(np.diff(v)) for v in axes) < 1e-5 or any(
        min(abs(axes[2] - z)) > 1e-9 for p in faces for z in p
    ):
        raise ArithmeticError("Invalid stack discretization")
    # Each internal copper layer is embedded in the prepreg on its top or bottom.
    mats = []
    for idx, er in enumerate(EPS):
        z0, z1 = faces[idx][1], faces[idx + 1][0]
        mat = cs.AddMaterial(f"gap_{idx + 1}", epsilon=er)
        mat.AddBox([-5, -6, z0], [5, 7, z1], priority=1)
        mats.append(mat)
    metal = cs.AddMetal("ideal_copper")
    for idx in range(1, 5):
        z0, z1 = faces[idx]
        metal.AddBox([-5, -6, z0], [5, 7, z1], priority=4)
        mats[idx - (idx % 2)].AddCylinder([0, 0, z0], [0, 0, z1], 0.5, priority=6)
    metal.AddBox([-4, -0.2, faces[0][0]], [0, 0.2, faces[0][1]], priority=7)
    metal.AddBox([0, -0.2, faces[-1][0]], [4, 0.2, faces[-1][1]], priority=7)
    for y0 in [0.0, *RETURNS[name]]:
        metal.AddCylinder([0, y0, 0], [0, y0, faces[-1][1]], 0.17, priority=9)
        for z0, z1 in faces:
            metal.AddCylinder([0, y0, z0], [0, y0, z1], 0.30, priority=8)
    for p, x0, ground, trace, sign in [
        (1, -4.0, faces[1][0], faces[0][1], 1),
        (2, 4.0, faces[-2][1], faces[-1][0], -1),
    ]:
        solver.AddLumpedPort(
            p, 50.0, [x0, -0.2, ground], [x0, 0.2, trace], "z", excite=sign, priority=10
        )
    return cs, {
        "cells": [len(a) for a in axes],
        "layers": faces,
        "height_mm": HEIGHTS,
        "er": EPS,
        "copper_mm": T,
        "return_y_mm": RETURNS[name],
        "post_radius_mm": 0.17,
        "land_radius_mm": 0.30,
        "antipad_radius_mm": 0.5,
        "x_mm": [-5.0, 5.0],
        "y_mm": [-6.0, 7.0],
        "port_x_mm": [-4.0, 4.0],
        "port_drive": [1, -1],
        "trace_width_mm": 0.4,
        "xy_pitch_mm": d,
        "n": n,
    }


def run(name, n, threads, dest):
    dest.mkdir(exist_ok=True, parents=True)
    key = f"{name}-{n}"
    with tempfile.TemporaryDirectory(dir=dest, prefix="trial_") as tmp:
        trial = Path(tmp).resolve()
        solver = openEMS.openEMS(NrTS=150000, EndCriteria=END, MaxTime=LIMIT, OverSampling=40)
        cs, geo = setup(solver, name, n)
        xml = trial / "model.xml"
        solver.Write2XML(str(xml))
        with chdir(trial):
            rc = solver.Run(str(trial), numThreads=threads, verbose=0, dump_statistics=True)
        del cs, solver
        if rc:
            raise RuntimeError(f"openEMS failed with {rc}")
        stats = [
            float(row.split("%")[0]) for row in (trial / "openEMS_stats.txt").read_text().splitlines()
        ]
        if int(stats[0]) != np.prod(geo["cells"]) or stats[3] < 1.0e-9:
            raise ArithmeticError("Incomplete run")
        arrays = {}
        for k in ("ut", "it"):
            for p in (1, 2):
                probe = f"port_{k}_{p}"
                d = np.loadtxt(trial / probe, comments="%")
                if not np.isfinite(d).all() or not np.any(d[:, 1]):
                    raise ArithmeticError(probe)
                arrays[probe] = d
        npz = dest / (key + ".npz")
        np.savez_compressed(npz, **arrays)
        result = {
            "format": "pcbphys.multilayer.via-fdtd/1",
            "case": key,
            "geometry": geo,
            "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "xml_sha256": sha256(xml.read_bytes()).hexdigest(),
            "npz_sha256": sha256(npz.read_bytes()).hexdigest(),
            "openems": openEMS.__version__,
            "csxcad": CSXCAD.__version__,
            "time_step_s": stats[1],
            "iterations": int(stats[2]),
            "actual_time_s": stats[3],
            "end_criteria": END,
            "time_limit_s": LIMIT,
            "reached_time_limit": bool(stats[3] >= LIMIT - 1.5 * stats[1]),
        }
        (dest / (key + ".xml")).write_bytes(xml.read_bytes())
        (dest / (key + ".json")).write_text(
            json.dumps(result, sort_keys=True, allow_nan=False, indent=2) + "\n",
            encoding="utf8",
            newline="\n",
        )
        print(key, geo["cells"], int(stats[2]), "steps", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--levels", nargs="+", type=int, choices=[2, 4, 6], default=[2, 4, 6])
    p.add_argument("--cases", nargs="+", choices=RETURNS, default=list(RETURNS))
    p.add_argument("--threads", type=int, default=3)
    p.add_argument("--out", type=Path, default=OUT)
    opt = p.parse_args()
    if not 1 <= opt.threads <= 64:
        p.error("Use 1 to 64 threads")
    for level in opt.levels:
        for case in opt.cases:
            run(case, level, opt.threads, opt.out.resolve())
