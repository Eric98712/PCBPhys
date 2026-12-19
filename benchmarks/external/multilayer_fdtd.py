"""Independent openEMS stripline cross-check. Run in a separate openEMS environment.

The physical section dimensions are inputs, with no parameters or outputs from
PCBPhys. Retain the actual solver XML, probe clocks/samples and run metadata.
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
OUT = ROOT / "artifacts/multilayer/reference/fdtd"
# h from bottom plane to trace, er below, h from trace to top, er beside and above
SECTIONS = {4: (0.20, 4.2, 0.20, 4.2), 6: (0.30, 4.4, 0.18, 3.7)}
# cells across width, through copper, x step, distance to PEC sidewall
MESH = {
    "coarse": (6, 1, 0.30, 3.0),
    "middle": (12, 2, 0.20, 3.0),
    "fine": (18, 3, 0.15, 3.0),
    "wider": (12, 2, 0.20, 5.0),
    "longer": (12, 2, 0.20, 3.0),
    "dense": (30, 5, 0.15, 3.0),
}
MODES = {"even": "PMC", "odd": "PEC"}
LIMIT = 2.5e-9
END = 1e-12


def geometry(n, mode, mesh, solver):
    lo, e1, up, e2 = SECTIONS[n]
    across, thru, dx, wall = MESH[mesh]
    width, thick, y, half = 0.24, 0.035, 0.50, 15.0
    bottom, top = lo, lo + thick
    lid = top + up
    a, b = y - width / 2, y + width / 2
    cs = CSXCAD.ContinuousStructure()
    solver.SetCSX(cs)
    solver.SetBoundaryCond(["PMC", "PMC", MODES[mode], "PEC", "PEC", "PEC"])
    solver.SetGaussExcite(0, 10e9)
    grid = cs.GetGrid()
    grid.SetDeltaUnit(1e-3)
    nx = round(half / dx)
    gx = np.arange(-nx - 2, nx + 3) * dx
    dy = width / across
    gy = np.r_[np.linspace(0, a, round(a / dy) + 1)[:-1], np.linspace(a, b, across + 1), b + dy, wall]
    gz = np.r_[
        np.linspace(0, bottom, round(lo / dy) + 1)[:-1],
        np.linspace(bottom, top, thru + 1),
        np.linspace(top, lid, round(up / dy) + 1)[1:],
    ]
    for axis, values in zip("xyz", (gx, gy, gz), strict=True):
        grid.AddLine(axis, values)
    grid.SmoothMeshLines("y", 0.22, 1.35)
    gy = grid.GetLines(1)
    for v in (gx, gy, gz):
        if np.min(np.diff(v)) < 1e-4:
            raise ArithmeticError("Invalid mesh")
    for label, z0, z1, er in [("lower", 0.0, bottom, e1), ("side_and_upper", bottom, lid, e2)]:
        cs.AddMaterial(label, epsilon=er).AddBox([gx[0], 0, z0], [gx[-1], wall, z1], priority=1)
    cs.AddMetal("strip").AddBox([-half, a, bottom], [half, b, top], priority=3)
    for j, x in enumerate((-half, half), 1):
        solver.AddLumpedPort(j, 50.0, [x, a, 0], [x, b, bottom], "z", excite=int(j == 1), priority=5)
    probes = []
    # Voltage from conductor to both references. Parallel paths as a consistency test.
    for label, x in zip(["ll", "l", "c", "r", "rr"], [-6.0, -3.0, 0.0, 3.0, 6.0], strict=True):
        for face, z0, z1 in [("b", bottom, 0.0), ("t", top, lid)]:
            name = "u_" + face + "_" + label
            probes.append(name)
            cs.AddProbe(name, p_type=0, weight=1.0).AddBox([x, y, z0], [x, y, z1])
    # Integrate H on half-grid loops that straddle the voltage reference plane.
    z0 = (bottom + gz[np.argmin(abs(gz - bottom)) - 1]) / 2
    z1 = (top + gz[np.argmin(abs(gz - top)) + 1]) / 2
    y0 = (a + gy[np.argmin(abs(gy - a)) - 1]) / 2
    y1 = (b + gy[np.argmin(abs(gy - b)) + 1]) / 2
    for label, x in [("l", -dx / 2), ("r", dx / 2)]:
        name = "i_" + label
        probes.append(name)
        cs.AddProbe(name, p_type=1, weight=1.0, norm_dir=0).AddBox([x, y0, z0], [x, y1, z1])
    return (
        cs,
        probes,
        {
            "layers": n,
            "mode": mode,
            "mesh": mesh,
            "lower_mm": lo,
            "upper_mm": up,
            "lower_er": e1,
            "upper_and_side_er": e2,
            "width_mm": width,
            "thickness_mm": thick,
            "centre_pitch_mm": 2 * y,
            "dx_mm": dx,
            "wall_mm": wall,
            "half_mm": half,
            "probe_offsets_mm": [3.0, 6.0],
            "symmetry": MODES[mode],
            "cells": [len(v) for v in (gx, gy, gz)],
        },
    )


def run(n, mode, mesh, threads, dest):
    label = f"buried-{n}-{mode}-{mesh}"
    dest.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest, prefix="trial_") as tmp:
        trial = Path(tmp).resolve()
        limit = LIMIT * (3 if mesh == "longer" else 1)
        solver = openEMS.openEMS(NrTS=400000, EndCriteria=END, MaxTime=limit, OverSampling=24)
        cs, names, meta = geometry(n, mode, mesh, solver)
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
        if int(stats[0]) != np.prod(meta["cells"]) or stats[3] < 1e-9:
            raise ArithmeticError("Invalid grid or incomplete transient")
        signals = {}
        for name in names:
            data = np.loadtxt(trial / name, comments="%")
            if not np.isfinite(data).all() or np.max(abs(data[:, 1])) == 0:
                raise ArithmeticError(name)
            clock = f"t_{name[0]}"
            if not np.array_equal(signals.setdefault(clock, data[:, 0]), data[:, 0]):
                raise ArithmeticError("Probes within a field must share a clock")
            signals[name] = data[:, 1]
        samples = dest / (label + ".npz")
        np.savez_compressed(samples, **signals)
        result = {
            "format": "pcbphys.multilayer.fdtd/1",
            "case": label,
            "geometry": meta,
            "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "xml_sha256": sha256(xml.read_bytes()).hexdigest(),
            "npz_sha256": sha256(samples.read_bytes()).hexdigest(),
            "openems": openEMS.__version__,
            "csxcad": CSXCAD.__version__,
            "time_step_s": stats[1],
            "iterations": int(stats[2]),
            "actual_time_s": stats[3],
            "reached_time_limit": bool(stats[3] >= limit - 1.5 * stats[1]),
            "end_criteria": END,
            "time_limit_s": limit,
        }
        (dest / (label + ".xml")).write_bytes(xml.read_bytes())
        (dest / (label + ".json")).write_text(
            json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n",
            encoding="utf8",
            newline="\n",
        )
        print(label, meta["cells"], int(stats[2]), "steps", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layers", nargs="+", type=int, choices=SECTIONS, default=list(SECTIONS))
    p.add_argument("--mode", nargs="+", choices=MODES, default=list(MODES))
    p.add_argument("--mesh", nargs="+", choices=MESH, default=list(MESH))
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--threads", type=int, default=3)
    args = p.parse_args()
    if not 1 <= args.threads <= 64:
        p.error("Use 1 to 64 threads")
    for mesh in args.mesh:
        for n in args.layers:
            for mode in args.mode:
                run(n, mode, mesh, args.threads, args.out.resolve())
