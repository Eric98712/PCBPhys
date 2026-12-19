"""Generate native, adaptive ngspice traces for the public loaded-line time windows.

Read only explicit circuit parameters and the main solver's extracted per-unit
length matrices. Save native voltage samples and the corresponding netlists,
without interpolating or using any window output from the streaming adapter.
"""

from __future__ import annotations

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from benchmarks.external import si_spice as sp

from pcbphys.contract import decode, digest
from pcbphys.si import solve
from pcbphys.si.analysis import si_code_hash

ROOT = Path(__file__).resolve().parents[2]
EX = ROOT / "examples"
DATA = EX / "sampling-windows.jsonl"
OUT = ROOT / "artifacts/stream/ngspice-windows.npz"
LEVELS = ((80, 128), (160, 256))


def hash_array(a):
    return sha256(np.ascontiguousarray(a, dtype="<f8").tobytes()).hexdigest()


def generate(library, dest=OUT):
    engine = sp.Engine(library)
    arrays, cases = {}, {}
    for i, row in enumerate(DATA.read_bytes().splitlines()):
        request = decode(row)
        job = request["task"]
        report = solve(job, base_dir=EX)
        if report["status"] != "ok" or not job["victim"] or len(report["port_order"]) != 4:
            raise ValueError("Expected an accepted two-line victim analysis")
        name = request["id"]
        if name in cases:
            raise ValueError("Repeated test case")
        case = {
            "task_sha256": digest(job),
            "board_sha256": report["geometry"]["board_sha256"],
            "si_result_sha256": report["result_sha256"],
            "levels": [],
        }
        for cells, ticks in LEVELS:
            key = f"case{i}_{cells}"
            deck, nodes = sp.ladder(report, cells, ticks)
            t, waves = engine.run(deck, nodes)
            t -= 4 * job["edge"]["rise_ps"]
            voltage = waves[nodes.index("b" + str(cells))]
            if t[0] > -1e3 or t[-1] < 9e3 or not np.all(np.isfinite(t)):
                raise ArithmeticError("Incomplete circuit record")
            native = np.stack((t, voltage))
            arrays[key] = native
            arrays[key + "_deck"] = np.frombuffer(deck.encode("ascii"), dtype=np.uint8)
            case["levels"].append(
                {
                    "key": key,
                    "cells": cells,
                    "steps_per_rise": ticks,
                    "points": len(t),
                    "samples_sha256": hash_array(native),
                    "deck_sha256": sha256(deck.encode("ascii")).hexdigest(),
                }
            )
            print(name, cells, len(t), f"{max(abs(voltage)) * 1000:.6f} mV", flush=True)
        cases[name] = case
    meta = {
        "format": "pcbphys.stream.spice-windows/1",
        "ngspice": engine.version,
        "spinit_missing_warning": engine.no_spinit,
        "library_sha256": engine.sha,
        "code_sha256": si_code_hash(),
        "generator_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "netlist_script_sha256": sha256(Path(sp.__file__).read_bytes()).hexdigest(),
        "scope": "Native adaptive t_ps relative to incident midpoint and loaded far terminal V. Common lossless L and C. No hardware measurements.",
        "cases": cases,
    }
    dest.parent.mkdir(parents=True, exist_ok=True)
    arrays["manifest"] = np.frombuffer(
        json.dumps(meta, allow_nan=False, sort_keys=True).encode("utf-8"), dtype=np.uint8
    )
    np.savez_compressed(dest, **arrays)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("-o", type=Path, default=OUT)
    opts = parser.parse_args()
    generate(opts.library, opts.o)
