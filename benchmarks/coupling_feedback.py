"""Changing layouts in a resident AI evaluator. No reuse of complete results."""

from __future__ import annotations

import json
import os
import platform
from pathlib import Path
from time import perf_counter_ns

import numpy as np
from tools.multilayer_replay import ROOT, read, sha, signed

from pcbphys.contract import decode, digest
from pcbphys.coupling import code_hash
from pcbphys.coupling.coating import _coated
from pcbphys.coupling.field import _asymmetric
from pcbphys.si.analysis import _cached
from pcbphys.stream import Evaluator, stream_code_hash

EX = ROOT / "examples/coupling"
GAPS = (0.15, 0.19, 0.23, 0.27, 0.31, 0.37, 0.43, 0.51, 0.59, 0.67, 0.75, 0.85, 0.95)
LENGTHS = (4, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 36, 40, 44, 48)
WORKLOADS = (
    "new_section",
    "change_overlap",
    "change_overlap_four_port",
    "new_section_four_port",
    "change_overlap_coated_four_port",
    "new_section_coated_four_port",
    "board_four_port",
)
COUNT = 40


def candidate(gap, length, *, ports=True, coated=False):
    """A centred short trace, and an 80 mm victim with two width steps."""
    outer = {"kind": "separate", "widths_mm": [0.4, 0.4], "lengths_mm": [0.0, 13.0]}
    inner = {"kind": "separate", "widths_mm": [0.24, 0.24], "lengths_mm": [0.0, (54.0 - length) / 2]}
    job = {
        "format": "pcbphys.coupling/1",
        "name": "centred-unequal",
        "stackup": {"kind": "microstrip", "height_mm": 0.2, "thickness_mm": 0.035, "er": 4.2},
        "sections": [
            outer,
            inner,
            {"kind": "pair", "gap_mm": gap, "length_mm": length, "widths_mm": [0.4, 0.24]},
            inner.copy(),
            outer.copy(),
        ],
    }
    if coated:
        job["coating"] = {
            "model": "rectangular_conformal",
            "er": 3.4,
            "thickness_mm": 0.015,
            "source": "Hypothetical coating scenario, no vendor or measurement claim",
        }
    if ports:
        job.update(reference_ohm=50.0, sweep={"stop_hz": 2e9, "points": 161})
    return job


def compact(row):
    if row["status"] != "ok" or row["hardware_validation"] != "not_established":
        raise ArithmeticError(row.get("quality"))
    m = row["metrics"]
    a = {k: m[k] for k in ("integrated_cm_pf", "integrated_lm_nh", "max_k_c", "max_k_l")}
    changes = m["sensitivity_abs"].copy()
    for key in ("next", "fext"):
        if m[key] is not None:
            a[key] = m[key]["peak_abs"]
            changes[key] = m[key]["sensitivity_abs"]
    return {**a, "sensitivity_abs": changes}


def variations():
    ev = Evaluator(cache_size=0)
    cases = []
    for i, gap in enumerate(GAPS):
        for j, length in enumerate(LENGTHS):
            row = ev.evaluate({"id": f"{i}-{j}", "task": candidate(gap, length)})
            cases.append(
                {
                    "gap_mm": gap,
                    "length_mm": length,
                    "input_sha256": row["provenance"]["input_sha256"],
                    **compact(row),
                }
            )
    if ev.hits or ev.misses != len(cases):
        raise ValueError("Cached results in changing-candidate test")
    for key, gap in (("partial-4", 0.27), ("partial-4-wide", 0.67)):
        target = Evaluator(EX).evaluate({"id": key, "path": key + ".json"})
        base = compact(target)
        test = next(row for row in cases if row["length_mm"] == 12 and row["gap_mm"] == gap)
        for k, v in base.items():
            if k != "sensitivity_abs":
                np.testing.assert_allclose(v, test[k], rtol=1e-10, atol=1e-12)
    return signed(
        {
            "format": "pcbphys.coupling.variations/1",
            "script_sha256": sha(Path(__file__)),
            "code_sha256": code_hash(),
            "hardware_validation": "not_established",
            "scope": "Explicit parallel-line model, 12 mm rows at two gaps checked against the KiCad inputs. Other combinations are virtual geometry changes.",
            "gaps_mm": list(GAPS),
            "lengths_mm": list(LENGTHS),
            "example": candidate(0.27, 12),
            "records": cases,
        }
    )


def workload(name):
    """Transport bytes and IDs count toward the measured work, creation of the experiment does not."""
    messages = []
    for i in range(COUNT):
        fresh = name.startswith("new_section")
        ports = name.endswith("four_port")
        gap = round(0.20 + i * 0.016, 6) if fresh else 0.27
        length = 12.0 if fresh else 4 + i * 0.77
        job = candidate(gap, length, ports=ports, coated="coated" in name)
        if name == "board_four_port":
            job = read(EX / "partial-4.json")
            # Re-read the same board every time while changing the reference.
            job["reference_ohm"] = 40.0 + i * 0.5
        messages.append(json.dumps({"id": f"{name}-{i}", "task": job}, separators=(",", ":")).encode())
    return messages


def _snapshot():
    return {
        "asymmetric": _asymmetric.cache_info(),
        "symmetric": _cached.cache_info(),
        "coated": _coated.cache_info(),
    }


def _trial(name):
    lines = workload(name)
    ev = Evaluator(root=EX, cache_size=0)
    _cached.cache_clear()
    _asymmetric.cache_clear()
    _coated.cache_clear()
    if not name.startswith("new_section"):
        req = decode(lines[0])
        if name == "board_four_port":
            req["task"]["reference_ohm"] = 99
        else:
            req["task"] = candidate(0.27, 7.0, ports=name.endswith("four_port"), coated="coated" in name)
        compact(ev.evaluate(req))
    before = _snapshot()
    times = []
    inputs = []
    outputs = []
    for line in lines:
        start = perf_counter_ns()
        r = ev.evaluate(line)
        data = json.dumps(r, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()
        times.append((perf_counter_ns() - start) / 1e6)
        inputs.append(r["provenance"]["input_sha256"])
        outputs.append(compact(decode(data)))
    final = _snapshot()
    stats = {
        key: {f: getattr(item, f) - getattr(before[key], f) for f in ("hits", "misses")}
        for key, item in final.items()
    }
    expected = 3 * COUNT if name.startswith("new_section") else 0
    if (
        ev.hits
        or len(set(inputs)) != COUNT
        or stats["asymmetric"]["misses"] != expected
        or stats["coated"]["misses"] != (expected + 6 if expected and "coated" in name else 0)
    ):
        raise ArithmeticError((name, ev.hits, len(set(inputs)), stats))
    return {
        "samples_ms": times,
        "field_cache": stats,
        "results_reused": ev.hits,
        "distinct_tasks": len(set(inputs)),
        "requests_sha256": digest([decode(a) for a in lines]),
        "metrics_sha256": digest(outputs),
        "median_ms": float(np.median(times)),
        "p95_ms": float(np.percentile(times, 95)),
    }


def benchmark():
    # Startup costs are outside the resident-session timing.
    compact(Evaluator(cache_size=0).evaluate({"id": "warmup", "task": candidate(0.27, 12)}))
    results = {name: _trial(name) for name in WORKLOADS}
    return signed(
        {
            "format": "pcbphys.coupling.timing/1",
            "script_sha256": sha(Path(__file__)),
            "stream_code_sha256": stream_code_hash(),
            "code_sha256": code_hash(),
            "hardware_validation": "not_established",
            "scope": "Resident evaluator. Includes parsing, validation, solving and response encoding, excluding process start, experiment creation and transport. Complete-response cache disabled. All tasks within each workload are distinct.",
            "environment": {
                "python": platform.python_version(),
                "system": platform.system(),
                "processor": platform.processor(),
                "numpy": np.__version__,
                "threads": {
                    k: os.getenv(k)
                    for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")
                },
            },
            "measurements": results,
            "summary": {
                name: {key: v[key] for key in ("median_ms", "p95_ms")} for name, v in results.items()
            },
        }
    )
