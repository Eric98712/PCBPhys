"""Compare isothermal DC kernels on the bundled examples and time identical meshes."""

from __future__ import annotations

import argparse
import json
import platform
from contextlib import nullcontext
from itertools import pairwise
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import scipy

from benchmarks.core_meta import provenance
from pcbphys.contract import digest
from pcbphys.core import NativeCore
from pcbphys.discretize import discretize
from pcbphys.evaluate import _metrics, solve, solve_file
from pcbphys.geometry import prepare
from pcbphys.schema import load_job
from pcbphys.system import solve_system

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
TIMED = ("strip", "shared_return", "multilayer/supply-6-shell")
CASES = (
    "bridge",
    "coupon/four_wire",
    "coupon/four_wire_shell",
    "kelvin",
    "kicad/dc_via",
    "kicad/dc_via_shell",
    "multilayer/supply-4-shell",
    "multilayer/supply-4",
    "multilayer/supply-6-shell",
    "multilayer/supply-6",
    "return_coupon/return_analog",
    "return_coupon/return_coupon",
    "return_coupon/return_opposed",
    "return_coupon/return_power",
    "shared_return",
    "strip",
    "underresolved",
    "via_pair",
)


def _change(a, b, *, atol, rtol=2e-8):
    np.testing.assert_allclose(a, b, rtol=rtol, atol=atol)
    return float(np.max(np.abs(a - b), initial=0.0))


def _compare(a, b):
    if b.native is None or a.native is not None:
        raise AssertionError("Unexpected numerical backend")
    if a.checks["passed"] != b.checks["passed"] or a.warnings != b.warnings:
        raise AssertionError("Algebraic checks or component warnings differ")
    np.testing.assert_array_equal(a.component, b.component)
    metrics = _metrics(b)
    result = {
        key: _change(value, metrics[key], atol=2e-9 if key == "link_a_per_a" else 1e-11)
        for key, value in _metrics(a).items()
    }
    result["unit_voltage"] = _change(a.x, b.x, atol=1e-11)
    result["z_normalized"] = float(
        np.max(np.abs(a.z - b.z) / np.sqrt(np.outer(a.z.diagonal(), a.z.diagonal())))
    )
    return result


def compare_file(path, core):
    before = solve_file(path)
    with core.activate():
        after = solve_file(path)
    row = after.report
    if (
        row["status"] != before.report["status"]
        or row["quality"]["reasons"] != before.report["quality"]["reasons"]
    ):
        raise AssertionError(f"Status or refusal changed on {path.name}")
    metrics = _compare(before.solution, after.solution)
    for old, new in zip(before.report["cases"], row["cases"], strict=True):
        if old["observation_sign_resolved"] != new["observation_sign_resolved"]:
            raise AssertionError(f"Sign check changed on {path.name}")
        a, b = before.fields(old["id"]), after.fields(new["id"])
        if a.keys() != b.keys():
            raise AssertionError("Different field outputs")
        for key in a:
            if key.endswith("j_a_per_mm2"):
                name, tol = "j_a_per_mm2", 1e-6
            elif key.endswith("loss_w"):
                name, tol = "loss_w", 1e-11
            elif key.endswith("potential_v"):
                name, tol = "potential_v", 1e-10
            else:
                np.testing.assert_array_equal(a[key], b[key])
                continue
            metrics[name] = max(metrics.get(name, 0.0), _change(a[key], b[key], atol=tol))
    return {
        "task": path.relative_to(EXAMPLES).as_posix(),
        "status": row["status"],
        "reasons": row["quality"]["reasons"],
        "geometry_sha256": row["provenance"]["geometry_sha256"],
        "protocol_sha256": row["provenance"]["protocol_sha256"],
        "input_sha256": row["provenance"]["input_sha256"],
        "kicad_sha256": row["provenance"].get("kicad_sha256"),
        "code_sha256": row["provenance"]["code_sha256"],
        "cases": len(row["cases"]),
        "dofs": after.solution.domain.n,
        "drives": len(after.solution.z),
        "max_abs_delta": metrics,
        "checks": after.solution.checks,
    }


def timing(name, core, trials):
    path = EXAMPLES / (name + ".json")
    task = load_job(path)
    task.settings.levels = 2
    samples = {
        scope: {"reference": [], "native": []}
        for scope in ("prepared_mesh_ms", "fresh_meshes_ms", "cached_meshes_ms")
    }
    for i in range(-1, trials):
        # Vary the operator, not just the name, to include material changes.
        job = task.model_copy(update={"temperature_c": 20 + (i + 1) * 20 / trials})
        board = prepare(job, path.parent)
        meshes = {}
        discretize(board, job.settings.max_edge_mm, meshes=meshes)
        domain = discretize(board, job.settings.max_edge_mm / 2, meshes=meshes)
        for scope in samples:
            pair = {}
            for key in ("reference", "native") if i % 2 else ("native", "reference"):
                with core.activate() if key == "native" else nullcontext():
                    if key == "native" and scope == "fresh_meshes_ms":
                        core.dc.clear()
                        core.geometry.clear()
                    before = core.dc.stats()["dc_mesh"]["hits"]
                    start = perf_counter()
                    if scope == "prepared_mesh_ms":
                        value = solve_system(board, domain)
                    else:
                        value = solve(job, base_dir=path.parent).solution
                    elapsed = (perf_counter() - start) * 1e3
                    hits = core.dc.stats()["dc_mesh"]["hits"] - before
                    expected = (
                        len(board.job.layers) * 2
                        if key == "native" and scope == "cached_meshes_ms"
                        else 0
                    )
                    if hits != expected:
                        raise AssertionError(f"Unexpected number of reused layer meshes: {hits}")
                if i >= 0:
                    samples[scope][key].append(elapsed)
                pair[key] = value
            _compare(pair["reference"], pair["native"])
    for data in samples.values():
        data["reference_median"] = median(data["reference"])
        data["native_median"] = median(data["native"])
        data["speedup"] = data["reference_median"] / data["native_median"]
    return {
        "task": name,
        "levels": 2,
        "trials": trials,
        "prepared_dofs": domain.n,
        **samples,
    }


def local_edits(core, trials):
    """Change one layer at a time and require byte-identical fresh reports."""
    task = load_job(EXAMPLES / "via_pair.json")
    task.settings.levels = 2
    cases = []
    for i in range(trials + 1):
        job = task.model_copy(deep=True)
        job.copper[1].outline_mm[3][0] += i / trials
        cases.append(job)
    times = {"incremental": [], "fresh": []}
    hits = []
    observations = []
    for i, (previous, candidate) in enumerate(pairwise(cases)):
        reports = {}
        for key in ("incremental", "fresh") if i % 2 else ("fresh", "incremental"):
            with core.activate():
                core.dc.clear()
                if key == "incremental":
                    solve(previous)
                start = perf_counter()
                reports[key] = solve(candidate).report
                times[key].append((perf_counter() - start) * 1e3)
                if key == "incremental":
                    hits.append(core.dc.stats()["dc_mesh"]["hits"])
        # Two of three layers are retained across the two mesh levels.
        if hits[-1] != 4 or reports["incremental"] != reports["fresh"]:
            raise AssertionError("Stale or missing geometry reuse on local edit")
        observations.append(reports["fresh"]["cases"][1]["port_v"]["to_inner"])
    return {
        "task": "via_pair",
        "levels": 2,
        "trials": trials,
        "layer_hits": hits,
        "split_case_inner_voltage_v": observations,
        "fresh_ms": times["fresh"],
        "incremental_ms": times["incremental"],
        "fresh_median_ms": median(times["fresh"]),
        "incremental_median_ms": median(times["incremental"]),
        "speedup": median(times["fresh"]) / median(times["incremental"]),
    }


def run(library, trials):
    if not 1 <= trials <= 101:
        raise ValueError("Choose 1 to 101 timing trials")
    core = NativeCore(library)
    paths = [EXAMPLES / (name + ".json") for name in CASES]
    body = {
        "format": "pcbphys.dc.native-check/1",
        **provenance(__file__),
        "backend": core.identity,
        "platform": platform.system() + " " + platform.machine(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "comparisons": [compare_file(path, core) for path in paths],
        "timing": [timing(name, core, trials) for name in TIMED],
        "local_edits": local_edits(core, trials),
    }
    return {**body, "result_sha256": digest(body)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--trials", type=int, default=7)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out must point to a new file")
    report = run(args.library, args.trials)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")
    print(f"{len(report['comparisons'])} boards, {len(report['timing'])} timing sets")
