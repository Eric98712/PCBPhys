"""Benchmarks use cold field solves, exact repeated geometry, and unique variants."""

from __future__ import annotations

import json
import os
import platform
from hashlib import sha256
from pathlib import Path
from statistics import median
from time import perf_counter_ns

from pcbphys.contract import digest
from pcbphys.loops import solve_file, solve_many
from pcbphys.loops.evaluate import clear_cache, loop_code_hash
from pcbphys.loops.schema import load_job

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/loop"


def measure(function, repeats, *, clear=False):
    runtimes = []
    first = None
    for _ in range(repeats):
        if clear:
            clear_cache()
        start = perf_counter_ns()
        result = function()
        runtimes.append((perf_counter_ns() - start) / 1e6)
        if result["status"] != "ok":
            raise ArithmeticError("Benchmark contains a rejected input")
        fingerprint = result["result_sha256"]
        if first and first != fingerprint:
            raise ArithmeticError("Repeat input returned an inconsistent result")
        first = fingerprint
    return {
        "repetitions": repeats,
        "min_ms": min(runtimes),
        "median_ms": median(runtimes),
        "max_ms": max(runtimes),
        "result_sha256": first,
    }


def jobs(kind, count):
    sample = load_job(EX / ("slot-offset.json" if kind == "slot" else "via-ring.json"))
    variants = []
    for i in range(count):
        p = sample.model_dump()
        p["name"] = f"{kind}_{i}"
        geom = p["geometry"]
        if kind == "slot":
            geom["aperture"]["offset_mm"] = round(i * 2.2 / (count - 1), 6)
        else:
            geom["returns"] = geom["returns"][:2]
            geom["returns"][0]["x_mm"] = round(1.0 + i * 2.0 / (count - 1), 6)
        variants.append(p)
    return variants


def benchmark():
    data = {
        "format": "pcbphys.loop.throughput/1",
        "processor": platform.processor(),
        "code_sha256": loop_code_hash(),
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "python": platform.python_version(),
        "openblas_num_threads": os.getenv("OPENBLAS_NUM_THREADS"),
        "scope": "Warm process. Full board cases include parsing, solving, quality and hashing. No CLI startup or file output. Unique explicit batches exclude file parsing and clear caches before every repetition.",
        "boards": {},
        "batches": {},
    }
    for key in ["slot", "via-skew"]:
        path = EX / (key + ".json")
        solve_file(path)
        cold = measure(lambda p=path: solve_file(p), 7, clear=True)
        hot = measure(lambda p=path: solve_file(p), 11)
        if cold["result_sha256"] != hot["result_sha256"]:
            raise ArithmeticError("Cache changed a result")
        data["boards"][key] = {"cold": cold, "hot": hot}
    for kind, n in [("slot", 8), ("via", 100)]:
        tasks = jobs(kind, n)
        submitted = {p["name"]: p for p in tasks}
        if len({digest(p["geometry"]) for p in tasks}) != n:
            raise ArithmeticError("Geometry must differ for every task")
        unique = measure(lambda p=submitted: solve_many(p), 5, clear=True)
        data["batches"][kind] = {
            **unique,
            "distinct_geometries": n,
            "median_per_case_ms": unique["median_ms"] / n,
            "tasks_sha256": digest(tasks),
        }
    return data


if __name__ == "__main__":
    path = ROOT / "artifacts/loop/timing.json"
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(json.dumps(benchmark(), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(path.read_text(encoding="utf-8"))
