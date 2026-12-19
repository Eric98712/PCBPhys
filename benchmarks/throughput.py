"""Measure complete board extraction separately from current-vector evaluation."""

from __future__ import annotations

import json
import os
import platform
import statistics
import time
from copy import deepcopy
from itertools import product
from pathlib import Path

import numpy as np

from pcbphys.enclosure import enclose
from pcbphys.evaluate import Network, solve, solve_file
from pcbphys.limits import EnclosedNetwork, enclosed_ranges
from pcbphys.tolerance import prepare_resistors, resistor_limits

ROOT = Path(__file__).resolve().parents[1]


def _measure(action, n: int):
    timings = []
    for _ in range(n):
        start = time.perf_counter_ns()
        output = action()
        timings.append((time.perf_counter_ns() - start) / 1e6)
    return output, {
        "trials": n,
        "median_ms": statistics.median(timings),
        "min_ms": min(timings),
        "max_ms": max(timings),
    }


def run() -> dict:
    result = {
        "scope": "Single Python process. Timings exclude imports, output JSON/file writing and rendering.",
        "platform": platform.platform(),
        "cpu": platform.processor(),
        "openblas_num_threads": os.getenv("OPENBLAS_NUM_THREADS"),
        "mkl_num_threads": os.getenv("MKL_NUM_THREADS"),
        "tasks": {},
    }
    for example in ("strip", "kicad/dc_via", "shared_return"):
        path = ROOT / "examples" / f"{example}.json"

        def extract(path=path):
            return solve_file(path).report

        cold, first = _measure(extract, 1)
        r, full = _measure(extract, 5)
        if cold["result_sha256"] != r["result_sha256"]:
            raise ArithmeticError("Non-reproducible repeated extraction")
        payload = json.dumps(r)
        net, reload_t = _measure(lambda payload=payload: Network.from_report(json.loads(payload)), 20)
        rng = np.random.default_rng(2026)
        batch_results = []
        for count in (1, 1000, 100000):
            # Include opposing currents and retain the abstention count.
            currents = rng.uniform(-2, 2, (count, len(net.ports)))
            response, t = _measure(lambda net=net, currents=currents: net.batch(currents), 15)
            reference = np.array([net.h_ohm @ row for row in currents[:32]])
            np.testing.assert_allclose(response.observation_v[:32], reference, atol=1e-14)
            batch_results.append(
                {
                    **t,
                    "rows": count,
                    "accepted_rows": int(response.accepted.sum()),
                    "rows_per_s": 1000 * count / t["median_ms"],
                }
            )
        level = r["quality"]["levels"][-1]
        result["tasks"][example] = {
            "format": r["format"],
            "result_sha256": r["result_sha256"],
            "levels": len(r["quality"]["levels"]),
            "mesh_nodes": level["mesh_nodes"],
            "triangles": level["triangles"],
            "ports": len(net.ports),
            "observations": len(net.observations),
            "first_in_process_ms": first["median_ms"],
            "full_extraction": full,
            "reload_from_json": reload_t,
            "batch": batch_results,
        }
        print(
            example,
            "first/median extraction ms",
            first["median_ms"],
            full["median_ms"],
            "100k row median ms",
            batch_results[-1]["median_ms"],
            flush=True,
        )
    path = ROOT / "examples/return_coupon/return_coupon.json"
    spec = json.loads((ROOT / "examples/ranges/return_coupon.range").read_bytes())
    analysis, extract_t = _measure(lambda: solve_file(path), 5)
    envelope, extra_t = _measure(lambda: enclose(analysis), 5)
    limits, limits_t = _measure(lambda: enclosed_ranges(envelope, spec), 50)
    network = EnclosedNetwork.from_report(envelope)
    currents = np.random.default_rng(2026).uniform([0.05, -0.02], [0.10, 0.02], (100_000, 2))
    response, interval_t = _measure(lambda: network.batch(currents), 15)
    observations = response.voltage_interval_v[:, 2:, :]
    for k, target in enumerate(limits["targets"]):
        if np.abs(observations[:, k]).max() > target["worst_abs_interval_v"][1] + 1e-15:
            raise ArithmeticError("Batch escaped the outer current-box voltage bound")
    result["return_coupon"] = {
        "result_sha256": analysis.report["result_sha256"],
        "enclosure_sha256": envelope["enclosure_sha256"],
        "range_sha256": limits["range_sha256"],
        "extraction": extract_t,
        "additional_enclosure": extra_t,
        "limits": limits_t,
        "interval_batch": {
            **interval_t,
            "rows": len(currents),
            "rows_per_s": 1000 * len(currents) / interval_t["median_ms"],
            "all_observation_signs_resolved": int(
                np.all(response.voltage_sign[:, 2:] != 0, axis=1).sum()
            ),
            "all_observation_widths_within_tolerance": int(
                np.all(response.voltage_width_within_tolerance[:, 2:], axis=1).sum()
            ),
        },
    }
    print(
        "C0 extraction, enclosure overhead, budget and 100k interval batch median ms",
        *(t["median_ms"] for t in (extract_t, extra_t, limits_t, interval_t)),
        flush=True,
    )
    adaptive, adapt_t = _measure(lambda: enclose(analysis, adaptive_steps=8), 3)
    high = EnclosedNetwork.from_report(adaptive)
    case, high_t = _measure(lambda: high.batch(currents), 15)
    strict = deepcopy(spec)
    strict["targets"][1]["limit_v"] = 6e-6
    refined = enclosed_ranges(adaptive, strict)
    if any(t["width_check"]["status"] != "within" for t in refined["targets"]):
        raise ArithmeticError("Adaptive full-box voltage width check failed")
    result["return_coupon"]["adaptive"] = {
        "steps": 8,
        "additional_enclosure": adapt_t,
        "enclosure_sha256": adaptive["enclosure_sha256"],
        "range_sha256": refined["range_sha256"],
        "interval_batch": {
            **high_t,
            "rows": len(currents),
            "rows_per_s": 1000 * len(currents) / high_t["median_ms"],
            "all_observation_signs_resolved": int(np.all(case.voltage_sign[:, 2:] != 0, axis=1).sum()),
            "all_observation_widths_within_tolerance": int(
                np.all(case.voltage_width_within_tolerance[:, 2:], axis=1).sum()
            ),
        },
    }
    print(
        "C0 adaptive enclosure and batch median ms",
        adapt_t["median_ms"],
        high_t["median_ms"],
        flush=True,
    )
    task = json.loads((ROOT / "examples/bridge.json").read_bytes())
    bounds = json.loads((ROOT / "examples/ranges/bridge.resistance").read_bytes())
    model, model_t = _measure(lambda: prepare_resistors(task, bounds), 5)
    reduced, reduced_t = _measure(lambda: resistor_limits(model, bounds), 25)

    def rebuild():
        cases = []
        for ra, rb in product(*[bounds["resistance_ohm"][k] for k in ("RA", "RB")]):
            j = deepcopy(task)
            j["resistors"][0]["resistance_ohm"] = ra
            j["resistors"][1]["resistance_ohm"] = rb
            cases.append(enclosed_ranges(enclose(solve(j)), bounds["operating"]))
        return cases

    direct, direct_t = _measure(rebuild, 3)
    for row, full in zip(reduced["corners"], direct, strict=True):
        for t, u in zip(row["targets"], full["targets"], strict=True):
            if max(t["worst_abs_interval_v"][0], u["worst_abs_interval_v"][0]) > min(
                t["worst_abs_interval_v"][1], u["worst_abs_interval_v"][1]
            ):
                raise ArithmeticError("Fresh and reduced voltage bounds disagree")
    result["resistor_bridge"] = {
        "basis_sha256": model["basis_sha256"],
        "evaluation_sha256": reduced["evaluation_sha256"],
        "basis": model_t,
        "four_corners_from_basis": reduced_t,
        "four_independent_enclosures": direct_t,
        "scope": "Small symmetric bridge, same four resistor corners and current box. Independent extractions use their own reference mesh screening.",
    }
    print(
        "Bridge basis, four reduced corners, four separate boards median ms",
        *(t["median_ms"] for t in (model_t, reduced_t, direct_t)),
        flush=True,
    )
    return result


if __name__ == "__main__":
    target = ROOT / "artifacts" / "throughput.json"
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n", encoding="utf-8")
