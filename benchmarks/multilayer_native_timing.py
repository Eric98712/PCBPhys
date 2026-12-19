"""Measure the native adapter separately from its 22 numerical replay tasks.

The five demo files are needed only to repeat the native measurements. The
numerical tasks and timing samples can be inspected without the external CAD.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
from time import perf_counter_ns

import numpy as np
from tools.line_windows import capture, evaluate
from tools.multilayer_replay import REF, read, sha, signed, write

from benchmarks.multilayer_native import CONFIG, DEMOS, REQUESTS, task_bytes
from pcbphys.contract import digest
from pcbphys.si.analysis import _cached
from pcbphys.stream import Evaluator

DEST = REF / "window-timing.json"
THREADS = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")
CAD_REPEATS = 3
STREAM_REPEATS = 7
KINDS = ("fresh_cross_sections", "reuse_cross_sections")


def timings(values):
    series = np.array(values)
    if not np.all(np.isfinite(series)) or series.min() <= 0:
        raise ValueError("Invalid timing interval")
    return {
        "samples_ms": list(values),
        "median_ms": float(np.median(series)),
        "min_ms": float(series.min()),
        "max_ms": float(series.max()),
    }


def replay(blob, engine):
    rows = [engine.evaluate(line) for line in blob.splitlines()]
    if not all(q["status"] == "ok" and q["provenance"]["board_sha256"] is None for q in rows):
        raise ArithmeticError("Window task replay failed")
    return rows


def benchmark(python, demos):
    source = read(REF / "windows.json")
    threads = {key: os.environ.get(key) for key in THREADS}
    if set(threads.values()) != {"1"}:
        raise ValueError("Set BLAS and OpenMP thread counts to 1")
    captures = {}
    for name, (folder, _) in DEMOS.items():
        path = demos / folder / (name + ".kicad_pcb")
        reading = []
        calculation = []
        samples = []
        for _ in range(CAD_REPEATS):
            _cached.cache_clear()
            t0 = perf_counter_ns()
            raw, stack, files = capture(path, python, "GND")
            t1 = perf_counter_ns()
            result = evaluate(raw, stack, files, **CONFIG)
            t2 = perf_counter_ns()
            if source["demos"][name] != result:
                raise ArithmeticError("Repeated native extraction changed " + name)
            count = len(raw["tracks"])
            del raw
            reading.append((t1 - t0) * 1e-6)
            calculation.append((t2 - t1) * 1e-6)
            samples.append((t2 - t0) * 1e-6)
            print(name, len(samples), round(reading[-1], 2), round(calculation[-1], 2), "ms", flush=True)
        captures[name] = {
            "read": timings(reading),
            "search_and_solve": timings(calculation),
            "total": timings(samples),
            "tracks": count,
            "report_sha256": result["result_sha256"],
        }
    blob = REQUESTS.read_bytes()
    if blob != task_bytes(source["demos"]):
        raise ArithmeticError("Regenerate native tasks")
    engine = Evaluator(cache_size=0)
    expected = replay(blob, engine)
    batch = {}
    for key in KINDS:
        series = []
        for _ in range(STREAM_REPEATS):
            if key == "fresh_cross_sections":
                _cached.cache_clear()
            start = perf_counter_ns()
            rows = replay(blob, engine)
            stop = perf_counter_ns()
            if rows != expected or engine.hits:
                raise ArithmeticError("Inconsistent batch or whole-result cache hit")
            series.append((stop - start) * 1e-6)
        batch[key] = timings(series)
    return signed(
        {
            "format": "pcbphys.multilayer.window-timing/1",
            "script_sha256": sha(Path(__file__)),
            "windows_sha256": source["result_sha256"],
            "threads": threads,
            "versions": engine.provenance,
            "hardware_validation": "not_established",
            "native": captures,
            "batch": batch,
            "stream_rows": len(expected),
            "stream_sha256": digest(expected),
            "scope": "Separate native geometry capture and window search + solve. Each native trial clears section cache and starts KiCad Python. Batch times are totals over all in-memory JSONL tasks with whole-result cache disabled. No process startup for main Python, file output, or performance guarantee.",
        }
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--demos", type=Path, required=True)
    p.add_argument("--kicad-python", type=Path, required=True)
    opt = p.parse_args()
    record = benchmark(opt.kicad_python, opt.demos)
    write(DEST, record)
    print({k: v["median_ms"] for k, v in record["batch"].items()})
