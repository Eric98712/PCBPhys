"""Independent circuit integration at fixed and exploratory interior capacitances.

The netlists contain only physical L, C, resistors and a PWL source. No interval
optimizer or predicted voltage enters the circuit or selects a simulation step.
"""

from __future__ import annotations

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from benchmarks.external import sampling_spice as native
from benchmarks.external import si_spice as sp

from pcbphys.contract import decode, digest
from pcbphys.si import solve
from pcbphys.si.analysis import si_code_hash

EX = native.EX / "si"
OUT = native.OUT.with_name("ngspice-caprange.npz")
POINTS = {"pair": (2, 2.8, 2.85, 5, 10), "wide": (2, 2.85, 5, 5.85, 10)}


def jobs():
    for name, caps in POINTS.items():
        path = EX / f"near100-{name}.range"
        for c in caps:
            task = decode(path.read_bytes())["task"]
            task["victim"]["far"]["capacitance_pf"] = c
            yield f"{name}-{c}pF", name, c, task


def generate(library, dest):
    ng = sp.Engine(library)
    cases, arrays = {}, {}
    for i, (key, _, _, task) in enumerate(jobs()):
        report = solve(task, base_dir=EX)
        case = cases[key] = {
            "task_sha256": digest(task),
            "board_sha256": report["geometry"]["board_sha256"],
            "si_result_sha256": report["result_sha256"],
            "levels": [],
        }
        for cells, ticks in native.LEVELS:
            net, nodes = sp.ladder(report, cells, ticks)
            clock, volts = ng.run(net, nodes)
            t = clock - 4 * task["edge"]["rise_ps"]
            v = volts[nodes.index(f"b{cells}")]
            if t[0] > -1000 or t[-1] < 9000 or not np.all(np.isfinite(t)):
                raise ArithmeticError("Incomplete circuit run")
            code = f"case{i}_{cells}"
            arrays[code] = np.stack((t, v))
            raw = net.encode("ascii")
            arrays[code + "_deck"] = np.frombuffer(raw, dtype=np.uint8)
            case["levels"].append(
                {
                    "key": code,
                    "cells": cells,
                    "steps_per_rise": ticks,
                    "points": len(t),
                    "samples_sha256": native.hash_array(arrays[code]),
                    "deck_sha256": sha256(raw).hexdigest(),
                }
            )
            print(key, cells, len(t), "samples", flush=True)
    manifest = {
        "format": "pcbphys.caprange.spice/1",
        "ngspice": ng.version,
        "spinit_missing_warning": ng.no_spinit,
        "library_sha256": ng.sha,
        "code_sha256": si_code_hash(),
        "generator_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "helper_sha256": sha256(Path(native.__file__).read_bytes()).hexdigest(),
        "netlist_script_sha256": sha256(Path(sp.__file__).read_bytes()).hexdigest(),
        "scope": "Discrete checks, including points chosen after a preliminary search. Shared L/C. No measurements.",
        "cases": cases,
    }
    dest.parent.mkdir(exist_ok=True, parents=True)
    arrays["manifest"] = np.frombuffer(
        json.dumps(manifest, sort_keys=True, allow_nan=False).encode(), dtype=np.uint8
    )
    np.savez_compressed(dest, **arrays)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", required=True, type=Path)
    parser.add_argument("-o", type=Path, default=OUT)
    args = parser.parse_args()
    generate(args.library, args.o)
