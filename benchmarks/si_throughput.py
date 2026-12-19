"""Time cold field extraction separately from SI replay, variants and JSON output."""

from __future__ import annotations

import json
import os
import platform
from hashlib import sha256
from pathlib import Path
from statistics import median
from time import perf_counter_ns

import numpy as np

from pcbphys.contract import digest
from pcbphys.si import solve, solve_file
from pcbphys.si.analysis import _cached, si_code_hash
from pcbphys.si.schema import load_task
from pcbphys.si.variants import batch

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/si"


def measure(fn, n, *, cold=False):
    runs = []
    for _ in range(n):
        if cold:
            _cached.cache_clear()
        t = perf_counter_ns()
        result = fn()
        runs.append((perf_counter_ns() - t) / 1e6)
        if isinstance(result, dict) and result["status"] != "ok":
            raise ArithmeticError("Benchmark includes a rejected case")
    return result, {
        "repetitions": n,
        "min_ms": min(runs),
        "median_ms": median(runs),
        "max_ms": max(runs),
    }


def benchmark():
    path = EX / "pair.json"
    reference = solve_file(path)
    if reference["status"] != "ok":
        raise ArithmeticError(reference["quality"])
    full, uncached = measure(lambda: solve_file(path), 7, cold=True)
    hot, cached = measure(lambda: solve_file(path), 11)
    if full != hot or hot != reference:
        raise ArithmeticError("Unstable paired response")
    encoded, encoding = measure(
        lambda: json.dumps(full, ensure_ascii=False, allow_nan=False, sort_keys=True, indent=2).encode(
            "utf8"
        ),
        7,
    )
    encoding["bytes"] = len(encoded)
    base = load_task(EX / "pair-wide.json")
    lengths = {
        "format": "pcbphys.si.batch/1",
        "variants": [
            {"id": f"L{i}", "lengths_mm": [float(v)]} for i, v in enumerate(np.linspace(20, 75, 100))
        ],
    }
    amps = {
        "format": "pcbphys.si.batch/1",
        "variants": [
            {"id": f"A{i}", "edge": {"rise_ps": 280.0, "incident_v": float(v)}}
            for i, v in enumerate(np.linspace(0.1, 1.8, 1000))
        ],
    }
    solve(base)
    row_l, len_time = measure(lambda: batch(base, lengths), 5)
    row_a, amp_time = measure(lambda: batch(base, amps), 5)
    for row, stats in [(row_l, len_time), (row_a, amp_time)]:
        stats.update(
            {
                "accepted": row["accepted"],
                "total": row["total"],
                "unique_responses": row["unique_responses"],
                "result_sha256": row["result_sha256"],
            }
        )
        for i in (0, len(row["rows"]) // 2, -1):
            one = row["rows"][i]
            data = base.model_dump()
            if "edge" in one["variant"]:
                data["edge"] = one["variant"]["edge"]
            if "lengths_mm" in one["variant"]:
                data["segments"][0]["length_mm"] = one["variant"]["lengths_mm"][0]
            fresh = solve(data)
            for k, v in fresh["metrics"].items():
                np.testing.assert_allclose(one["metrics"][k], v, rtol=1e-10, atol=1e-13)
    return {
        "format": "pcbphys.si.throughput/1",
        "code_sha256": si_code_hash(),
        "processor": platform.processor(),
        "python": platform.python_version(),
        "openblas_num_threads": os.getenv("OPENBLAS_NUM_THREADS"),
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "geometry": "examples/si/pair.json",
        "input_sha256": full["provenance"]["input_sha256"],
        "s_points": len(full["sweep"]["frequency_hz"]),
        "time_samples": len(full["time"]["time_ps"]),
        "field_cache_cleared": uncached,
        "field_cache_hot": cached,
        "pretty_json_utf8_only": encoding,
        "batch_task_sha256": digest(base.model_dump()),
        "one_hundred_different_lengths": len_time,
        "one_thousand_different_amplitudes": amp_time,
        "scope": "Warm Python, one process. Full API includes board parsing, quality, arrays and hashing. Batches use an explicit uniform line, report summary metrics only. Separate encoding excludes disk IO.",
    }


if __name__ == "__main__":
    out = ROOT / "artifacts/si/timing.json"
    result = benchmark()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(out.read_text(encoding="utf-8"))
