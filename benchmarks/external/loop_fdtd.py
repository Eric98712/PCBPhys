"""Paired openEMS tests of the thin slot fixture. Isolate in an openEMS environment.

Run this script directly. No PCBPhys import or target value enters the solver.
Only voltage and current probes, mesh XML and run metadata are retained.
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
OUT = ROOT / "artifacts/loop/reference/fdtd"

# n cells through the dielectric, plane extends 1 mm beyond the terminal.
# Use PEC symmetry (voltage odd about x=0) except in the two-port control.
CASES = {
    "base2": (2, 9, 0, 3, False),
    "base4": (4, 9, 0, 3, False),
    "base6": (6, 9, 0, 3, False),
    "larger_box": (4, 9, 5, 3, False),
    "longer": (4, 13, 0, 3, False),
    "short_slot": (4, 9, 0, 1.5, False),
    "two_port": (2, 9, 0, 3, True),
}


def geometry(label, aperture, driver):
    n, length, extra, b, full = CASES[label]
    a = 1.0
    w = h = 0.2
    delta = h / n
    box = 11 + extra
    dielectric = 4.2
    cs = CSXCAD.ContinuousStructure()
    driver.SetCSX(cs)
    driver.SetBoundaryCond((["PML_8"] if full else ["PEC"]) + ["PML_8"] * 5)
    driver.SetGaussExcite(0, 10e9)
    grid = cs.GetGrid()
    grid.SetDeltaUnit(1e-3)

    # Place edges a third cell from the inner Yee line on the metal side.
    def gap_edge(value):
        return value + np.array([-2, 1]) * delta / 3

    half_x = np.r_[0, gap_edge(a), length - delta, length, length + delta, length + 1, length + 1 + box]
    grid.AddLine("x", np.r_[-half_x[:0:-1], half_x] if full else half_x)
    dy = w / (n + 2 / 3)
    yy = np.arange(-n // 2 - 1, n // 2 + 2) * dy
    grid.AddLine("y", np.r_[-6 - box, -6, -gap_edge(b)[::-1], yy, gap_edge(b), 7, 7 + box])
    grid.AddLine("z", np.r_[-box, -delta, np.linspace(0, h, n + 1), h + delta, h + box])
    for axis in "xyz":
        grid.SmoothMeshLines(axis, 0.85, 1.42)
    gx, gy, gz = [grid.GetLines(i) for i in range(3)]
    if not all(np.all(np.diff(axis) > 1e-5) for axis in (gx, gy, gz)):
        raise ArithmeticError("Degenerate mesh")
    pec = cs.AddMetal("zero_thickness_copper")
    low = -length - 1 if full else 0
    cs.AddMaterial("substrate", epsilon=dielectric).AddBox([low, -6, 0], [length + 1, 7, h], priority=1)

    def metal(x0, y0, x1, y1, z=0.0):
        pec.AddBox([x0, y0, z], [x1, y1, z], priority=4)

    if aperture:
        metal(a, -6, length + 1, 7)
        if full:
            metal(-length - 1, -6, -a, 7)
        # Overlap same-PEC regions to avoid a cut from rounding at a corner.
        metal(-length - 1 if full else 0, -6, length + 1, -b)
        metal(-length - 1 if full else 0, b, length + 1, 7)
    else:
        metal(low, -6, length + 1, 7)
    metal(-length if full else 0, -w / 2, length, w / 2, h)
    for port, x in enumerate([length, -length] if full else [length], 1):
        driver.AddLumpedPort(
            port, 50.0, [x, -w / 2, 0], [x, w / 2, h], "z", excite=int(port == 1), priority=6
        )
    return cs, {
        "dielectric_cells": n,
        "port_offset_mm": length,
        "half_slot_mm": [a, b] if aperture else None,
        "box_extra_mm": extra,
        "voltage_odd_symmetry": not full,
        "cells": [len(v) for v in (gx, gy, gz)],
        "width_mm": w,
        "height_mm": h,
        "er": dielectric,
        "plane_y_mm": [-6, 7],
    }


def run(label, aperture, threads, dest):
    scenario = label + ("_slot" if aperture else "_solid")
    dest.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=dest, prefix="trial_") as tmp:
        trial = Path(tmp).resolve()
        fdtd = openEMS.openEMS(NrTS=90000, EndCriteria=1e-7, MaxTime=2.5e-9, OverSampling=40)
        cs, meta = geometry(label, aperture, fdtd)
        xml = trial / "model.xml"
        fdtd.Write2XML(str(xml))
        # The Windows library leaves its working directory inside the simulation.
        with chdir(trial):
            rc = fdtd.Run(str(trial), numThreads=threads, verbose=0, dump_statistics=True)
        if rc:
            raise RuntimeError(f"openEMS failed with {rc}")
        stats = [
            float(row.split("%")[0]) for row in (trial / "openEMS_stats.txt").read_text().splitlines()
        ]
        out = {
            "format": "pcbphys.loop.fdtd/1",
            "case": scenario,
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
        for p in range(1, 2 if meta["voltage_odd_symmetry"] else 3):
            for field in ("ut", "it"):
                name = f"port_{field}_{p}"
                data = np.loadtxt(trial / name, comments="%")
                if not np.all(np.isfinite(data)) or not np.max(abs(data[:, 1])) > 0:
                    raise ArithmeticError(name)
                out["probes"][name] = data.tolist()
        (dest / (scenario + ".xml")).write_bytes(xml.read_bytes())
        (dest / (scenario + ".json")).write_text(
            json.dumps(out, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
        )
        print(scenario, meta["cells"], int(stats[2]), "steps", flush=True)
        del cs, fdtd


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*", help="One or more of " + ", ".join(CASES))
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--out", type=Path, default=OUT)
    opt = parser.parse_args()
    dest = opt.out.resolve()
    if not 1 <= opt.threads <= 64:
        parser.error("Use 1 to 64 threads")
    for case in opt.cases or CASES:
        if case not in CASES:
            parser.error("Unknown run " + case)
        for cut in [False, True]:
            run(case, cut, opt.threads, dest)
