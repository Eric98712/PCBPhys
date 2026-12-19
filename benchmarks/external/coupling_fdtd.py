"""Independent openEMS experiment on the 12 mm / 80 mm staggered pair.

No PCBPhys imports. Model the nominal rectangular traces over a continuous
ground, including finite ends and width steps. Both gaps share an identical
grid. Store electric and magnetic clocks separately for reproducible DFT.
"""

from __future__ import annotations

import argparse
import json
import tempfile
from contextlib import chdir
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

import CSXCAD
import numpy as np
import openEMS

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "artifacts/coupling/reference/fdtd"
# z cells through the substrate and copper, xy resolution near the discontinuities,
# axial maximum step over the long uniform lengths.
MESH = {
    "coarse": (4, 1, 0.08, 0.20, 0.5),
    "medium": (6, 1, 0.04, 0.10, 0.3),
    "fine": (10, 2, 0.025, 0.05, 0.2),
}
CASES = {"partial-4": 0.59, "partial-4-wide": 0.99}
END = 1e-10
LIMIT = 3.75e-9


def setup(solver, name, mesh):
    cs = CSXCAD.ContinuousStructure()
    solver.SetCSX(cs)
    solver.SetBoundaryCond(["PML_8"] * 4 + ["PEC", "PML_8"])
    solver.SetGaussExcite(0, 8e9)
    grid = cs.GetGrid()
    grid.SetDeltaUnit(1e-3)
    nz, nt, dy, dx, max_step = MESH[mesh]

    def grow(values, maximum):
        lines = np.unique(np.round(values, 10))
        from CSXCAD.SmoothMeshLines import SmoothMeshLines

        return np.asarray(SmoothMeshLines(lines, maximum, 1.4))

    # Extend the sparse outer mesh to the PML without moving any key points.
    xnear = np.r_[0.0, np.concatenate([v + np.arange(-3, 4) * dx for v in [6, 27, 40]])]
    xmid = grow(xnear, max_step)
    xtail = grow([xmid[-2], xmid[-1], 44.0, 45.0], 1.0)
    xpos = np.r_[xmid, xtail[2:], np.arange(46.0, 55.0)]
    x = np.r_[-xpos[:0:-1], xpos]
    ykey = [-0.2, 0.0, 0.2, 0.39, 0.47, 0.59, 0.71, 0.79, 0.87, 0.99, 1.11, 1.19]
    ymid = np.concatenate(
        [np.linspace(a, b, round((b - a) / dy) + 1)[:-1] for a, b in pairwise(ykey)] + [np.array([1.19])]
    )
    y = np.r_[np.arange(-15.0, -6.0), grow(np.r_[-6.0, -5.0, ymid, 6.0, 7.0], 1.0), np.arange(8.0, 17.0)]
    z = np.r_[
        np.linspace(0, 0.2, nz + 1)[:-1],
        np.linspace(0.2, 0.235, nt + 1)[:-1],
        grow([0.235, 0.235 + 0.2 / nz, 5.0, 6.0], 1.0),
        np.arange(7.0, 16.0),
    ]
    axes = [x, y, z]
    for axis, coords in zip("xyz", axes, strict=True):
        if np.min(np.diff(coords)) < 1e-4:
            raise ArithmeticError("Invalid mesh")
        grid.AddLine(axis, coords)
    cs.AddMaterial("substrate", epsilon=4.2).AddBox([x[0], y[0], 0.0], [x[-1], y[-1], 0.2], priority=1)
    pitch = CASES[name]
    traces = [
        (-6.0, 6.0, 0.0, 0.4),
        (-40.0, -27.0, pitch, 0.4),
        (-27.0, 27.0, pitch, 0.24),
        (27.0, 40.0, pitch, 0.4),
    ]
    metal = cs.AddMetal("lines")
    for start, end, y0, w in traces:
        metal.AddBox([start, y0 - w / 2, 0.2], [end, y0 + w / 2, 0.235], priority=3)
    ports = [(-6.0, 0.0), (-40.0, pitch), (6.0, 0.0), (40.0, pitch)]
    for i, (x0, y0) in enumerate(ports, 1):
        solver.AddLumpedPort(
            i, 50.0, [x0, y0 - 0.2, 0.0], [x0, y0 + 0.2, 0.2], "z", excite=int(i == 1), priority=5
        )
    return cs, {
        "grid_points": [len(a) for a in axes],
        "mesh": mesh,
        "traces_mm": traces,
        "ports_mm": ports,
        "pitch_mm": pitch,
        "height_mm": 0.2,
        "thickness_mm": 0.035,
        "er": 4.2,
        "reference_ohm": 50.0,
    }


def run(case, mesh, threads, dest):
    key = f"{case}-{mesh}"
    dest.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=dest, prefix="trial_") as tmp:
        trial = Path(tmp).resolve()
        solver = openEMS.openEMS(NrTS=400000, EndCriteria=END, MaxTime=LIMIT, OverSampling=32)
        cs, geometry = setup(solver, case, mesh)
        xml = trial / "model.xml"
        solver.Write2XML(str(xml))
        print(key, geometry["grid_points"], flush=True)
        with chdir(trial):
            rc = solver.Run(str(trial), numThreads=threads, verbose=0, dump_statistics=True)
        del cs, solver
        if rc:
            raise RuntimeError(f"openEMS failed with {rc}")
        stats = [
            float(row.split("%")[0]) for row in (trial / "openEMS_stats.txt").read_text().splitlines()
        ]
        if int(stats[0]) != np.prod(geometry["grid_points"]) or stats[3] < 1.25e-9:
            raise ArithmeticError("Incomplete propagation")
        arrays = {}
        for k in ("ut", "it"):
            for i in range(1, 5):
                probe = f"port_{k}_{i}"
                a = np.loadtxt(trial / probe, comments="%")
                if not np.isfinite(a).all() or not np.any(a[:, 1]) or not np.all(np.diff(a[:, 0]) > 0):
                    raise ArithmeticError(probe)
                arrays[probe] = a
        npz = dest / (key + ".npz")
        np.savez_compressed(npz, **arrays)
        result = {
            "format": "pcbphys.coupling.fdtd/1",
            "case": case,
            "geometry": geometry,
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
            json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n",
            encoding="utf8",
            newline="\n",
        )
        print(key, int(stats[2]), "steps", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mesh", nargs="+", choices=MESH, default=list(MESH))
    p.add_argument("--cases", nargs="+", choices=CASES, default=list(CASES))
    p.add_argument("--threads", type=int, default=3)
    p.add_argument("--out", type=Path, default=OUT)
    args = p.parse_args()
    if not 1 <= args.threads <= 64:
        p.error("Use 1 to 64 threads")
    for level in args.mesh:
        for case in args.cases:
            run(case, level, args.threads, args.out.resolve())
