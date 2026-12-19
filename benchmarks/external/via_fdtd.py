"""Independent openEMS check of *changes* between symmetric via transitions.

The complete test section has outer launches, two finite reference planes,
circular clearance holes, pads, and one or two return posts. No PCBPhys imports.
Use opposite excitations on the two 50 ohm ports. Save actual time stamps.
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
OUT = ROOT / "artifacts/loop/reference/via-fdtd"
POSITIONS = {"far": [3], "near": [1], "double": [1, -1], "skew": [1, -2]}


def geometry(driver, case, n):
    y_return = POSITIONS[case]
    # Invariant mesh across the four designs at each resolution.
    d = 0.2 / n
    cs = CSXCAD.ContinuousStructure()
    driver.SetCSX(cs)
    driver.SetBoundaryCond(["PML_8"] * 6)
    driver.SetGaussExcite(0, 10e9)
    grid = cs.GetGrid()
    grid.SetDeltaUnit(1e-3)
    x = np.r_[np.arange(0, 4 * n + 1) * d, 4 - d, 4, 4 + d, 5, 16]
    grid.AddLine("x", np.r_[-x[:0:-1], x])
    y = np.unique(
        np.concatenate(
            [
                np.arange(-4 * n, 4 * n + 1) * d,
                *[p + np.arange(-2 * n, 2 * n + 1) * d for p in (-2, -1, 1, 3)],
            ]
        ).round(10)
    )
    grid.AddLine("y", np.r_[-17, -6, y, 7, 18])
    z = np.r_[-11.2, np.arange(-n - 1, 6 * n + 2) * d, 12.2]
    grid.AddLine("z", z.round(12))
    for axis in "xyz":
        grid.SmoothMeshLines(axis, 0.9, 1.4)
    axes = [grid.GetLines(i) for i in range(3)]
    if not all(np.all(np.diff(axis) > 1e-5) for axis in axes):
        raise ArithmeticError("Degenerate mesh")
    if not all(h in axes[2] for h in [-0.2, 0.0, 1.0, 1.2]):
        raise ArithmeticError("Zero-thickness metal must coincide with a Yee plane")
    material = cs.AddMaterial("substrate", epsilon=4.2)
    material.AddBox([-5, -6, -0.2], [5, 7, 1.2], priority=1)
    pec = cs.AddMetal("ideal_copper")
    for h in (0, 1):
        pec.AddBox([-5, -6, h], [5, 7, h], priority=3)
        # Restore dielectric in the reference sheet before placing the signal pad.
        material.AddCylinder([0, 0, h - 0.2 * d], [0, 0, h + 0.2 * d], 0.5, priority=5)
    pec.AddBox([-4, -0.2, 1.2], [0, 0.2, 1.2], priority=6)
    pec.AddBox([0, -0.2, -0.2], [4, 0.2, -0.2], priority=6)
    theta = np.arange(96) * 2 * np.pi / 96
    for yc in [0, *y_return]:
        pec.AddCylinder([0, yc, -0.2], [0, yc, 1.2], 0.17, priority=8)
        for h in (-0.2, 0, 1, 1.2):
            pec.AddPolygon([0.3 * np.cos(theta), yc + 0.3 * np.sin(theta)], "z", h, priority=7)
    driver.AddLumpedPort(1, 50.0, [-4, -0.2, 1], [-4, 0.2, 1.2], "z", excite=1, priority=10)
    driver.AddLumpedPort(2, 50.0, [4, -0.2, 0], [4, 0.2, -0.2], "z", excite=-1, priority=10)
    return cs, {
        "cells": [len(axis) for axis in axes],
        "outer_dielectric_cells": n,
        "plane_z_mm": [0, 1],
        "outer_z_mm": [-0.2, 1.2],
        "er": 4.2,
        "port_x_mm": [-4, 4],
        "plane_x_mm": [-5, 5],
        "plane_y_mm": [-6, 7],
        "trace_width_mm": 0.4,
        "post_radius_mm": 0.17,
        "pad_radius_mm": 0.3,
        "antipad_radius_mm": 0.5,
        "signal_xy_mm": [0, 0],
        "returns_xy_mm": [[0, i] for i in y_return],
        "excitation": [1, -1],
    }


def run(case, n, threads, dest):
    name = f"{case}{n}"
    dest.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=dest, prefix="trial_") as tmp:
        trial = Path(tmp).resolve()
        fdtd = openEMS.openEMS(NrTS=90000, EndCriteria=1e-7, MaxTime=2.5e-9, OverSampling=40)
        cs, meta = geometry(fdtd, case, n)
        xml = trial / "model.xml"
        fdtd.Write2XML(str(xml))
        with chdir(trial):
            rc = fdtd.Run(str(trial), numThreads=threads, verbose=0, dump_statistics=True)
        if rc:
            raise RuntimeError(f"openEMS failed with {rc}")
        stats = [
            float(row.split("%")[0]) for row in (trial / "openEMS_stats.txt").read_text().splitlines()
        ]
        out = {
            "format": "pcbphys.loop.via-fdtd/1",
            "case": name,
            "geometry": meta,
            "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "xml_sha256": sha256(xml.read_bytes()).hexdigest(),
            "openems": openEMS.__version__,
            "csxcad": CSXCAD.__version__,
            "time_step_s": stats[1],
            "iterations": int(stats[2]),
            "actual_time_s": stats[3],
            "end_criteria": 1e-7,
            "time_limit_s": 2.5e-9,
            "probes": {},
        }
        if int(stats[0]) != np.prod(meta["cells"]) or stats[3] < 1e-9:
            raise ArithmeticError("Invalid grid or incomplete transient")
        for port in (1, 2):
            for field in ("ut", "it"):
                probe = f"port_{field}_{port}"
                data = np.loadtxt(trial / probe, comments="%")
                if not np.all(np.isfinite(data)) or not np.max(abs(data[:, 1])) > 0:
                    raise ArithmeticError(probe)
                out["probes"][probe] = data.tolist()
        (dest / (name + ".xml")).write_bytes(xml.read_bytes())
        (dest / (name + ".json")).write_text(
            json.dumps(out, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
        )
        print(name, meta["cells"], int(stats[2]), "steps", flush=True)
        del cs, fdtd


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*", help="One or more of " + ", ".join(POSITIONS))
    parser.add_argument("--cells", type=int, choices=[2, 4, 6, 8], required=True)
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--out", type=Path, default=OUT)
    opt = parser.parse_args()
    if not 1 <= opt.threads <= 64:
        parser.error("Use 1 to 64 threads")
    for label in opt.cases or POSITIONS:
        if label not in POSITIONS:
            parser.error("Unknown placement " + label)
        run(label, opt.cells, opt.threads, opt.out.resolve())
