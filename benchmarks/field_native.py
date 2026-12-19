"""Paired, single-process field benchmarks. No timing assertion or board I/O."""

from __future__ import annotations

import argparse
import json
import platform
from contextlib import nullcontext
from pathlib import Path
from time import perf_counter_ns

import numpy as np
import scipy

from benchmarks.core_meta import provenance
from pcbphys.contract import digest
from pcbphys.core import NativeCore, current
from pcbphys.coupling import code_hash as coupling_code_hash
from pcbphys.coupling.coating import _coated
from pcbphys.coupling.field import _asymmetric, field
from pcbphys.coupling.schema import Coating, Pair
from pcbphys.si.analysis import _cached, si_code_hash
from pcbphys.si.schema import Stackup

GRIDS = [(12, 48.0), (6, 48.0), (12, 24.0)]
CASES = ("single", "mirror", "buried", "unequal", "coated")


def _shape(case, width_factor, er_factor):
    inner = case == "buried"
    unequal = case in ("unequal", "coated")
    stack = Stackup(
        kind="stripline" if inner else "microstrip",
        height_mm=0.3 if inner else 0.2,
        thickness_mm=0.035,
        er=(4.4 if inner else 4.2) * er_factor,
        upper_plies=[{"height_mm": 0.18, "er": 3.7}] if inner else None,
        side_er=3.7 if inner else None,
    )
    width = (0.24 if inner else 0.4) * width_factor
    gap = {"single": None, "buried": 0.76, "mirror": 0.3}.get(case, 0.27)
    pair = None
    if unequal:
        pair = Pair(kind="pair", length_mm=12.0, widths_mm=[width, 0.24], gap_mm=gap)
    film = None
    if case == "coated":
        film = Coating(model="rectangular_conformal", thickness_mm=0.015, er=3.4, source="test")
    return stack, width, gap, pair, film


def _solve(shape):
    stack, width, gap, pair, film = shape
    matrices = []
    checks = []
    for n, extent in GRIDS:
        if pair:
            x = field(stack, pair, n, extent, film)
            matrices.extend((x.vacuum, x.cap, x.ind))
            checks.append(x.residual)
        else:
            x = _cached(
                stack.kind,
                width,
                gap,
                stack.height_mm,
                stack.thickness_mm,
                stack.er,
                n,
                extent,
                stack.lower,
                stack.upper,
                stack.side_er,
            )
            matrices.extend((x.c0_f_m, x.c_f_m, x.csub_f_m))
            checks.extend(v for k, v in x.diagnostics.items() if k.endswith("_rel"))
    return matrices, max(checks)


def _clear(host):
    if host is None:
        _cached.cache_clear()
        _asymmetric.cache_clear()
        _coated.cache_clear()
    else:
        host.symmetric.cache_clear()
        host.field.clear_cache()


def _error(a, b):
    scale = np.sqrt(np.outer(a.diagonal(), a.diagonal()))
    change = float(np.max(np.abs(a - b) / scale))
    if not 0 <= change < 1e-8:
        raise ValueError(f"Field discrepancy {change}")
    return change


def measure(core, case, *, trials, cold):
    times = {"reference": [], "cpp17": []}
    hosts = {"reference": None, "cpp17": core}
    for host in hosts.values():
        with host.activate() if host else nullcontext():
            _clear(host)
            _solve(_shape(case, 1, 1))
    changes, residuals = [], []
    for i, factor in enumerate(np.linspace(1.001, 1.05, trials)):
        shape = _shape(case, factor if cold else 1.0, 1.0 if cold else factor)
        pair = {}
        for name in hosts if i % 2 else reversed(hosts):
            host = hosts[name]
            with host.activate() if host else nullcontext():
                if cold:
                    _clear(host)
                start = perf_counter_ns()
                pair[name] = _solve(shape)
                times[name].append((perf_counter_ns() - start) / 1e6)
        reference, native = pair["reference"], pair["cpp17"]
        changes.extend(_error(a, b) for a, b in zip(reference[0], native[0], strict=True))
        residuals.append(native[1])
    medians = {k: float(np.median(v)) for k, v in times.items()}
    return {
        "case": case,
        "sweep": "cold_width" if cold else "reuse_material",
        "runtime_ms": times,
        "median_ms": medians,
        "median_speedup": medians["reference"] / medians["cpp17"],
        "max_scaled_error": max(changes),
        "max_cpp17_residual": max(residuals),
        "matrix_checks": len(changes),
        "modal_cache_last": core.field.cache_info()["modal"]._asdict(),
    }


def run(library, trials=15):
    if current() or not 3 <= trials <= 1001:
        raise ValueError("Run outside native dispatch with 3–1001 paired trials")
    core = NativeCore(library)
    result = {
        "format": "pcbphys.field-benchmark/1",
        **provenance(__file__),
        "code_sha256": si_code_hash(),
        "coupling_code_sha256": coupling_code_hash(),
        "backend": core.identity,
        "platform": [platform.system(), platform.machine()],
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "trials": trials,
        "grids": GRIDS,
        "factors": np.linspace(1.001, 1.05, trials).tolist(),
        "rows": [
            measure(core, case, trials=trials, cold=cold) for case in CASES for cold in (True, False)
        ],
    }
    return {**result, "result_sha256": digest(result)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--trials", type=int, default=15)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    report = run(args.library, args.trials)
    text = json.dumps(report, indent=2, allow_nan=False)
    if args.out:
        args.out.parent.mkdir(exist_ok=True, parents=True)
        with args.out.open("x", encoding="utf-8", newline="\n") as dst:
            dst.write(text + "\n")
    else:
        print(text)
