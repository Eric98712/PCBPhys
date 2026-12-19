"""Time NumPy, C++ blocks and the full native adaptive sweep on the same tasks."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import statistics
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from pcbphys.contract import digest
from pcbphys.pdn import PdnTask, impedance, load_task, solve
from pcbphys.pdn.analysis import _code_hash
from pcbphys.pdn.cavity import _expand, prepare, sheet, terminations
from pcbphys.pdn.native import NativeTermination
from pcbphys.pdn.network import _terminate

ROOT = Path(__file__).resolve().parents[1]
JOBS = ROOT / "examples/pdn"


def sources():
    paths = [
        Path(__file__),
        ROOT / "tools/build_pdn.py",
        *[
            ROOT / "native/pdn" / name
            for name in (
                "pcbphys_pdn.cpp",
                "pcbphys_pdn.h",
                "plane_pair.cpp",
                "plane_pair.hpp",
                "adaptive.cpp",
                "adaptive.hpp",
                "scan_api.cpp",
                "pcbphys_scan.h",
            )
        ],
    ]
    return {p.name: hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest() for p in paths}


def synthetic(ports):
    """Change only the synthetic numerical test case. No design edit or export."""
    d = load_task(JOBS / "shared.pdn").model_dump()
    d["ports"] = [
        {"id": f"P{i}", "at_mm": [18 + i % 4 * 15, 16 + i // 4 * 10], "size_mm": [1.8, 2]}
        for i in range(ports)
    ]
    d["shunts"] = [
        dict(d["shunts"][i % 3], id=f"B{i}", port=f"P{i}", r_mohm=1 + i * 0.3) for i in range(ports)
    ]
    d["probes"] = [{"id": "test", "drive": "P0", "observe": f"P{ports - 1}", "target_mohm": 50}]
    d["sweep"]["stop_hz"] = 1e9
    return PdnTask.model_validate(d)


def _compare(a, b):
    if not (a.accepted and b.accepted):
        raise ArithmeticError("Backend failed network checks")
    np.testing.assert_allclose(a.z_ohm, b.z_ohm, rtol=2e-10, atol=1e-11)
    np.testing.assert_allclose(a.truncation_ohm, b.truncation_ohm, rtol=2e-9, atol=1e-12)
    return {
        "max_delta_ohm": float(np.abs(a.z_ohm - b.z_ohm).max()),
        "max_residual": float(max(a.residual, b.residual)),
        "matrix_entries": a.z_ohm.size,
    }


def stress(native):
    rng = np.random.default_rng(16188)
    cases = []
    for n in range(1, 17):
        job = synthetic(n)
        f = np.geomspace(1e4, 1e9, 37)
        f[1:-1] *= np.exp(rng.uniform(-0.05, 0.05, size=35))
        a, b = impedance(job, f), impedance(job, f, solver=native)
        e = prepare(job)
        z, y = sheet(job.plane, f)
        s, _ = e.spread(z, y)
        d = terminations(job, f)
        x, residual = native(s[::-1], d[::-1], y[::-1] * e.area)
        np.testing.assert_allclose(a.z_ohm[::-1], x, atol=1e-11, rtol=2e-10)
        if residual > 1e-9:
            raise ArithmeticError("Excessive residual in standalone termination")
        cases.append({"ports": n, **_compare(a, b)})
    # The same native object can be shared, even while the last-used basis changes.
    jobs = [synthetic(n) for n in (1, 16, 5, 9)]
    f = np.geomspace(1e4, 1e9, 23)
    expected = [impedance(j, f) for j in jobs]

    def compare(i):
        return _compare(expected[i], impedance(jobs[i], f, solver=native))

    with ThreadPoolExecutor(max_workers=4) as pool:
        threaded = list(pool.map(compare, list(range(len(jobs))) * 4))
    return {"cases": cases, "shared_instance_thread_calls": len(threaded)}


def _time_pair(first, second, trials):
    for _ in range(3):
        first()
        second()
    times = [[], []]
    for i in range(trials):
        for index in (0, 1) if i % 2 == 0 else (1, 0):
            fn = (first, second)[index]
            start = time.perf_counter_ns()
            fn()
            times[index].append((time.perf_counter_ns() - start) * 1e-6)
    a, b = map(statistics.median, times)
    return {
        "numpy_median_ms": a,
        "cpp_median_ms": b,
        "median_speedup": a / b,
        "numpy_p95_ms": float(np.percentile(times[0], 95)),
        "cpp_p95_ms": float(np.percentile(times[1], 95)),
    }


def _time_summary(backends, job, trials, *, rebuild=False):
    """Rotate all six permutations. When cold, invalidate geometry before each call."""
    measurements = {k: [] for k in backends}
    names = list(backends)
    for i in range(-3, trials):
        order = names[i % 3 :] + names[: i % 3]
        for k in order[:: -1 if i % 2 else 1]:
            solver = backends[k]
            if rebuild:
                _expand.cache_clear()
                if solver is not _terminate:
                    solver.clear_cache()
            start = time.perf_counter_ns()
            result = solve(job, include_curves=False, solver=solver)
            ms = (time.perf_counter_ns() - start) * 1e-6
            if result["status"] != "ok":
                raise ArithmeticError("Unresolved timed result")
            if i >= 0:
                measurements[k].append(ms)
    out = {"trials": trials}
    for k, values in measurements.items():
        out[k + "_median_ms"] = statistics.median(values)
        out[k + "_p95_ms"] = float(np.percentile(values, 95))
    out["median_speedup"] = out["numpy_median_ms"] / out["cpp_median_ms"]
    out["speedup_over_block"] = out["block_median_ms"] / out["cpp_median_ms"]
    return out


def benchmark(native, block, job, name, trials):
    f = np.geomspace(job.sweep.start_hz, job.sweep.stop_hz, 620)
    comparison = _compare(impedance(job, f), impedance(job, f, solver=native))
    backends = {"numpy": _terminate, "block": block, "cpp": native}
    a, legacy, b = [solve(job, include_curves=False, solver=s) for s in backends.values()]
    if a["status"] != "ok" or not a["verdict"] == b["verdict"] == legacy["verdict"]:
        raise ArithmeticError("Backend verdict mismatch")
    for actual in (b, legacy):
        for p, q in zip(a["probes"], actual["probes"], strict=True):
            np.testing.assert_allclose(
                [p["peak_mohm"], p["worst_ratio"]], [q["peak_mohm"], q["worst_ratio"]], rtol=2e-8
            )
        for p, q in zip(a["markers"], actual["markers"], strict=True):
            if (p["at_mm"], p["drive_mm"]) != (q["at_mm"], q["drive_mm"]):
                raise ArithmeticError("Backend marker mismatch")
    full = _time_summary(backends, job, trials)
    rebuild = _time_summary(backends, job, trials, rebuild=True)
    fixed = _time_pair(lambda: impedance(job, f), lambda: impedance(job, f, solver=native), trials)
    return {
        "name": name,
        "ports": len(job.ports),
        "task_sha256": a["task_sha256"],
        "verdict": a["verdict"],
        "adaptive_points": [a["quality"]["points"], b["quality"]["points"]],
        "frequency_backend": b["quality"]["frequency_backend"],
        "fixed_620": fixed,
        "adaptive_summary": full,
        "rebuild_summary": rebuild,
        **comparison,
    }


def run(library: Path, trials: int, compiler: str):
    if not 5 <= trials <= 1000:
        raise ValueError("Choose 5 to 1000 trials")
    native = NativeTermination(library)
    if native.sweep is None:
        raise ValueError("Compile a library with the adaptive scan extension")
    block = NativeTermination(library, adaptive=False)
    if native.backend != block.backend:
        raise ValueError("Expected one binary for both native paths")
    cases = [(p.stem, load_task(p)) for p in sorted(JOBS.glob("*.pdn"))]
    cases.extend((f"synthetic-{n}", synthetic(n)) for n in (1, 8, 16))
    result = {
        "format": "pcbphys.pdn.backend/1",
        "native": native.backend,
        "compiler": compiler,
        "system": platform.system(),
        "machine": platform.machine(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "trials": trials,
        "threads": {
            k: os.getenv(k) for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")
        },
        "method": "Three warmups. Rotated order for NumPy, native blocks under Python and full native sweeps. Rebuild includes a fresh geometry per call. Fixed grids alternate two warm backends. No process startup, loading, I/O or rendering.",
        "source_sha256": sources(),
        "code_sha256": _code_hash(),
        "stress": stress(native),
        "timing": [benchmark(native, block, job, name, trials) for name, job in cases],
    }
    result["result_sha256"] = digest(result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", required=True, type=Path)
    parser.add_argument("--trials", type=int, default=41)
    parser.add_argument("--compiler", default="unspecified")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    data = run(args.library, args.trials, args.compiler)
    text = json.dumps(data, indent=2, allow_nan=False) + "\n"
    if args.out:
        if args.out.suffix.lower() != ".json":
            raise ValueError("Use a new JSON file")
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("x", encoding="utf-8", newline="\n") as stream:
            stream.write(text)
        for row in data["timing"]:
            print(row["name"], row["adaptive_summary"])
    else:
        print(text)


if __name__ == "__main__":
    main()
