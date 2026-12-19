"""Cross-check six-layer loaded quiet traces at 2, 5, 10 pF with native ngspice.

A separate time integrator receives the same per-unit-length L/C. This test does
not independently establish material constants, field accuracy or board accuracy.
"""

from __future__ import annotations

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from benchmarks.external import si_spice as spice
from benchmarks.external.sampling_spice import hash_array

from pcbphys.contract import decode, digest
from pcbphys.si import solve
from pcbphys.si.analysis import si_code_hash

ROOT = Path(__file__).resolve().parents[2]
EX = ROOT / "examples/multilayer"
OUT = ROOT / "artifacts/multilayer/reference"
FILE = OUT / "ngspice.npz"
LEVELS = ((60, 128), (120, 256))


def cases():
    for name in ("buried-6", "buried-6-wide"):
        for pf in (2, 5, 10):
            job = decode((EX / (name + ".json")).read_bytes())
            job["victim"]["far"]["capacitance_pf"] = pf
            r = solve(job, base_dir=EX)
            if r["status"] != "ok":
                raise ArithmeticError("Expected an accepted line")
            yield f"{name}-{pf}pF", r


def identity():
    return {
        "format": "pcbphys.multilayer.ngspice/1",
        "code_sha256": si_code_hash(),
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "ladder_sha256": sha256(Path(spice.__file__).read_bytes()).hexdigest(),
    }


def generate(library, dest=FILE):
    ng = spice.Engine(library)
    records = {}
    arrays = {}
    for name, report in cases():
        for cells, ticks in LEVELS:
            key = f"{name}-{cells}"
            deck, nodes = spice.ladder(report, cells, ticks)
            clock, wave = ng.run(deck, nodes)
            clock = clock - 4 * report["specification"]["edge"]["rise_ps"]
            actual = wave[nodes.index(f"b{cells}")]
            samples = np.stack([clock, actual])
            if clock[0] > -1000 or clock[-1] < 9000 or not np.all(np.isfinite(samples)):
                raise ArithmeticError("Time grid or voltage unavailable")
            arrays[key] = samples
            arrays[key + "_deck"] = np.frombuffer(deck.encode("ascii"), dtype=np.uint8)
            records[key] = {
                "hash": hash_array(samples),
                "deck_sha256": sha256(deck.encode("ascii")).hexdigest(),
                "si_result_sha256": report["result_sha256"],
                "points": len(clock),
            }
            print(key, len(clock), "samples", flush=True)
    meta = {
        **identity(),
        "ngspice": ng.version,
        "no_spinit": ng.no_spinit,
        "library_sha256": ng.sha,
        "records": records,
    }
    arrays["manifest"] = np.frombuffer(
        json.dumps(meta, sort_keys=True, allow_nan=False).encode(), dtype=np.uint8
    )
    dest.parent.mkdir(exist_ok=True, parents=True)
    np.savez_compressed(dest, **arrays)


def _window(t, v, start, stop):
    return max(abs(np.r_[np.interp([start, stop], t, v), v[(t > start) & (t < stop)]]))


def benchmark(path=FILE):
    rows = {}
    with np.load(path, allow_pickle=False) as archive:
        meta = decode(archive["manifest"].tobytes())
        if any(meta[k] != v for k, v in identity().items()):
            raise ValueError("Stale ngspice inputs")
        for name, r in cases():
            t = np.asarray(r["time"]["time_ps"])
            ref = np.asarray(r["time"]["loaded_victim"]["far_v"])
            a = _window(t, ref, 300, 650)
            rows[name] = {"si_peak_v": float(a), "levels": []}
            for cells, ticks in LEVELS:
                key = f"{name}-{cells}"
                row = meta["records"][key]
                native = archive[key]
                x, v = native
                deck = spice.ladder(r, cells, ticks)[0].encode("ascii")
                if (
                    row["si_result_sha256"] != r["result_sha256"]
                    or row["hash"] != hash_array(native)
                    or deck != archive[key + "_deck"].tobytes()
                    or row["deck_sha256"] != sha256(deck).hexdigest()
                    or not np.all(np.diff(x) > 0)
                    or not np.isfinite(native).all()
                    or x[0] > -1000
                    or x[-1] < 9000
                ):
                    raise ValueError(f"Inconsistent native trace {key}")
                peak = _window(x, v, 300, 650)
                u = (t >= 0) & (t <= 1500)
                err = np.max(abs(np.interp(t[u], x, v) - ref[u]))
                rows[name]["levels"].append(
                    {
                        "cells": cells,
                        "steps_per_rise": ticks,
                        "peak_v": float(peak),
                        "peak_difference_v": float(abs(peak - a)),
                        "max_waveform_difference_v": float(err),
                    }
                )
    summary = {
        key: max(row["levels"][-1][key] for row in rows.values())
        for key in ("peak_difference_v", "max_waveform_difference_v")
    }
    body = {
        "format": "pcbphys.multilayer.ngspice-check/1",
        "manifest": meta,
        "summary": summary,
        "rows": rows,
        "window_ps": [300.0, 650.0],
        "waveform_check_ps": [0.0, 1500.0],
        "scope": "Matched L/C. Native ngspice time integration of the passive RC loads, no ADC or measurements.",
    }
    return {**body, "result_sha256": digest(body)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--library", type=Path)
    args = p.parse_args()
    if args.library:
        generate(args.library)
    data = benchmark()
    (OUT / "ngspice.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf8", newline="\n"
    )
    print(data["summary"])
