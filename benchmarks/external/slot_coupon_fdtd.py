"""Hold-out stepped 50 mm coupon pairs with finite-thickness PEC copper.

Independent nominal coordinates transcribed from step / split in the SI boards.
Half-domain odd voltage symmetry. No PCBPhys imports or model calibration.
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
OUT = ROOT / "artifacts/loop/reference/coupon-fdtd"
CASES = {"thick2": (2, 0.035), "thick4": (4, 0.035), "sheet4": (4, 0.0)}


def geometry(driver, label, cut):
    n, t = CASES[label]
    d = 0.2 / n
    cs = CSXCAD.ContinuousStructure()
    driver.SetCSX(cs)
    driver.SetBoundaryCond(["PEC"] + ["PML_8"] * 5)
    driver.SetGaussExcite(0, 10e9)
    grid = cs.GetGrid()
    grid.SetDeltaUnit(0.001)
    # Copper side walls at mesh lines, rather than a sheet-width correction.
    # Use exactly the same grid for both thickness conventions at n=4.
    grid.AddLine(
        "x", np.array([0, 1 - d, 1, 1 + d, 10 - d, 10, 10 + d, 25 - d, 25, 25 + d, 30, 31, 42]).round(12)
    )
    grid.AddLine(
        "y",
        np.r_[
            -18, -7, -6, -3 - d, -3, -3 + d, np.arange(-n - 1, n + 2) * d, 3 - d, 3, 3 + d, 7, 8, 19
        ].round(12),
    )
    grid.AddLine("z", np.r_[-11, -0.07, -0.035, np.arange(n + 1) * d, 0.235, 0.27, 11.2].round(12))
    for axis in "xyz":
        grid.SmoothMeshLines(axis, 0.9, 1.45)
    axes = [grid.GetLines(i) for i in range(3)]
    for v, wanted in zip(
        axes,
        [[0, 1, 10, 25, 30], [-6, -3, -0.2, -0.1, 0.1, 0.2, 3, 7], [-0.035, 0, 0.2, 0.235]],
        strict=True,
    ):
        if not np.all(np.diff(v) > 1e-5) or not all(p in v for p in wanted):
            raise ArithmeticError("Copper boundary missing from mesh")
    cs.AddMaterial("FR4_idealized", epsilon=4.2).AddBox([0, -7, 0], [31, 8, 0.2], priority=1)
    pec = cs.AddMetal("PEC_steps_and_return")
    if cut:
        pec.AddBox([1, -6, -t], [30, 7, 0], priority=4)
        pec.AddBox([0, -6, -t], [30, -3, 0], priority=4)
        pec.AddBox([0, 3, -t], [30, 7, 0], priority=4)
    else:
        pec.AddBox([0, -6, -t], [30, 7, 0], priority=4)
    top = round(0.2 + t, 9)
    pec.AddBox([0, -0.1, 0.2], [10, 0.1, top], priority=4)
    pec.AddBox([10, -0.2, 0.2], [25, 0.2, top], priority=4)
    driver.AddLumpedPort(1, 50.0, [25, -0.2, 0], [25, 0.2, 0.2], "z", excite=1, priority=6)
    return cs, {
        "cells": [len(v) for v in axes],
        "dielectric_cells": n,
        "voltage_odd_symmetry": True,
        "aperture_mm": [2, 6] if cut else None,
        "copper_mm": t,
        "height_mm": 0.2,
        "er": 4.2,
        "plane_y_mm": [-6, 7],
        "plane_x_mm": [-30, 30],
        "dielectric_y_mm": [-7, 8],
        "dielectric_x_mm": [-31, 31],
        "port_offset_mm": 25,
        "step_offset_mm": 10,
        "inner_width_mm": 0.2,
        "outer_width_mm": 0.4,
    }


def run(label, cut, threads, dest):
    case = label + ("_slot" if cut else "_solid")
    board = ROOT / "examples/si/boards" / ("split.kicad_pcb" if cut else "step.kicad_pcb")
    dest.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=dest, prefix="trial_") as tmp:
        trial = Path(tmp).resolve()
        fdtd = openEMS.openEMS(NrTS=90000, EndCriteria=1e-7, MaxTime=2.5e-9, OverSampling=40)
        cs, meta = geometry(fdtd, label, cut)
        xml = trial / "model.xml"
        fdtd.Write2XML(str(xml))
        with chdir(trial):
            rc = fdtd.Run(str(trial), numThreads=threads, verbose=0, dump_statistics=True)
        if rc:
            raise RuntimeError(f"openEMS failed with {rc}")
        stats = [
            float(row.split("%")[0]) for row in (trial / "openEMS_stats.txt").read_text().splitlines()
        ]
        if int(stats[0]) != np.prod(meta["cells"]) or stats[3] < 1e-9:
            raise ArithmeticError("Invalid grid or incomplete transient")
        record = {
            "format": "pcbphys.loop.coupon-fdtd/1",
            "case": case,
            "geometry": meta,
            "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "board_sha256": sha256(board.read_bytes()).hexdigest(),
            "board": board.name,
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
        for probe in ("port_ut_1", "port_it_1"):
            data = np.loadtxt(trial / probe, comments="%")
            if not np.all(np.isfinite(data)) or not np.max(abs(data[:, 1])) > 0:
                raise ArithmeticError(probe)
            record["probes"][probe] = data.tolist()
        (dest / (case + ".xml")).write_bytes(xml.read_bytes())
        (dest / (case + ".json")).write_text(
            json.dumps(record, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
        )
        print(case, meta["cells"], int(stats[2]), "steps", flush=True)
        del cs, fdtd


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*", help="One or more of " + ", ".join(CASES))
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--out", type=Path, default=OUT)
    opt = parser.parse_args()
    if not 1 <= opt.threads <= 64:
        parser.error("Use 1 to 64 threads")
    for key in opt.cases or CASES:
        if key not in CASES:
            parser.error("Unknown scenario " + key)
        for aperture in (False, True):
            run(key, aperture, opt.threads, opt.out.resolve())
