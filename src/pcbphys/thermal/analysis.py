"""Steady thermal resistance and fixed-current, two-way DC feedback."""

from __future__ import annotations

import hashlib
from functools import lru_cache
from pathlib import Path

import numpy as np

from ..contract import digest
from ..core import current
from ..evaluate import _case_result, _code_hash, _metrics
from ..geometry import prepare
from .electrical import Feedback, check_stack
from .grid import Grid, Unsupported, all_vias
from .schema import ThermalTask


@lru_cache(maxsize=1)
def code_hash():
    sha = hashlib.sha256()
    for path in sorted(Path(__file__).parent.glob("*.py")):
        sha.update(path.name.encode())
        sha.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return sha.hexdigest()


def _iterate(grid, feedback, network, factor, external):
    task, cfg = grid.task, grid.task.settings
    guess = np.full(grid.n, task.boundary.ambient_c)
    for iteration in range(1, cfg.max_iterations + 1):
        joule, sol = feedback.evaluate(guess)
        if iteration == 1:
            baseline = _case_result(feedback.board.job, sol, feedback.case)
        total = external + joule
        rise = network.solve(factor, total[:, None])[:, 0]
        temperature = task.boundary.ambient_c + rise
        if temperature.max() > cfg.max_model_c:
            raise Unsupported("temperature_range", "Electrothermal iterate exceeds max_model_c")
        residual = float(np.max(np.abs(temperature - guess)))
        # Check the undamped residual. A tiny relaxation must never manufacture convergence.
        if residual <= cfg.tolerance_k:
            summary = feedback.summary(baseline, sol, joule, iteration, residual)
            return rise, total, summary, sol
        guess += cfg.relaxation * (temperature - guess)
    raise Unsupported("iteration_limit", "DC and thermal fields did not reach a fixed point")


def _level(grid, board, vias, meshes, previous):
    task = grid.task
    feedback = Feedback(grid, board, meshes, previous is not None) if board else None
    network = grid.network(vias, feedback.coverage if feedback else None)
    if feedback:
        feedback.bind_links()
    powers = np.array([s.power_w for s in task.sources])
    external = grid.weights @ powers
    ambient = task.boundary.ambient_c
    electrical, dc_metrics, dc_checks = None, None, None
    with network.factor() as factor:
        columns = network.solve(factor, grid.weights)
        matrix = grid.weights.T @ columns
        scale = float(matrix.diagonal().max())
        reciprocity = float(np.max(np.abs(matrix - matrix.T))) / scale
        minimum_eigenvalue = float(np.linalg.eigvalsh((matrix + matrix.T) * 0.5)[0])
        if np.any(matrix.diagonal() <= 0) or reciprocity > 1e-8 or minimum_eigenvalue < -1e-10 * scale:
            raise ArithmeticError("Nonreciprocal or nonpassive thermal resistance matrix")
        if feedback:
            rise, total, electrical, sol = _iterate(grid, feedback, network, factor, external)
            dc_metrics = _metrics(sol)
            if previous is not None:
                dc_checks = feedback.checks(sol, previous["dc_metrics"])
        else:
            total = external
            rise = columns @ powers
    temperature = ambient + rise
    if temperature.max() > task.settings.max_model_c:
        raise Unsupported("temperature_range", "Operating temperature exceeds max_model_c")
    # A very small power can produce a resolvable rise below one ulp of ambient.
    rejected = float(network.sink @ rise)
    if abs(rejected - total.sum()) > 1e-7 * max(float(total.sum()), 1e-12):
        raise ArithmeticError("Integrated cooling power disagrees with injected heat")
    return {
        "matrix": matrix,
        "temperature": temperature,
        "samples": grid.weights.T @ temperature,
        "peak": grid.peak(temperature),
        "electrical": electrical,
        "dc_metrics": dc_metrics,
        "dc_checks": dc_checks,
        "quality": {
            "nx": grid.nx,
            "ny": grid.ny,
            "nodes": grid.n,
            "peak_c": float(temperature.max()),
            "injected_w": float(total.sum()),
            "rejected_w": rejected,
            "max_heat_imbalance_relative": network.max_imbalance,
            "max_local_residual_normalized": network.max_residual,
            "max_reciprocity_normalized": reciprocity,
            "min_eigenvalue_k_per_w": minimum_eigenvalue,
        },
    }


def _assess(grid, coarse, fine):
    task, cfg = grid.task, grid.task.settings
    n = len(grid.order)
    field = fine["temperature"].reshape(n, grid.ny // 2, 2, grid.nx // 2, 2)
    restricted = field.mean(axis=(2, 4)).ravel()
    field_delta = float(np.max(np.abs(restricted - coarse["temperature"])))
    peak = fine["peak"]["temperature_c"]
    peak_delta = abs(peak - coarse["peak"]["temperature_c"])
    sample_delta = float(np.max(np.abs(fine["samples"] - coarse["samples"])))
    diag = np.sqrt(np.diag(fine["matrix"]))
    matrix_delta = float(np.max(np.abs(fine["matrix"] - coarse["matrix"]) / np.outer(diag, diag)))
    tolerance = cfg.mesh_abs_k + cfg.mesh_rtol * max(0.0, peak - task.boundary.ambient_c)
    unresolved = [
        s.id
        for s in task.sources
        if s.rect_mm[2] - s.rect_mm[0] < 2 * grid.dx * (1 - 1e-12)
        or s.rect_mm[3] - s.rect_mm[1] < 2 * grid.dy * (1 - 1e-12)
    ]
    quality = {
        "levels": [coarse["quality"], fine["quality"]],
        "peak_change_k": peak_delta,
        "site_max_change_k": sample_delta,
        "restricted_field_max_change_k": field_delta,
        "rth_max_change_normalized": matrix_delta,
        "temperature_tolerance_k": tolerance,
        "rth_tolerance_normalized": cfg.mesh_rtol,
        "underresolved_sources": unresolved,
        "dc": fine["dc_checks"],
    }
    reasons = []
    if unresolved:
        reasons.append("source_underresolved")
    if max(peak_delta, sample_delta, field_delta) > tolerance + 1e-9:
        reasons.append("temperature_mesh_change")
    if matrix_delta > cfg.mesh_rtol + 1e-10:
        reasons.append("rth_mesh_change")
    if fine["dc_checks"] and not fine["dc_checks"]["passed"]:
        reasons.append("dc_resolution")
    guard = task.uncertainty_k + max(peak_delta, field_delta) + 1e-8
    if task.electrical:
        guard += cfg.tolerance_k
    quality["decision_margin_k"] = guard
    if task.limit_c is not None and abs(peak - task.limit_c) <= guard:
        reasons.append("threshold_overlap")
    quality.update(passed=not reasons, reasons=reasons)
    return quality


def _run(report, task, base_dir, include_field):
    settings = task.settings
    if not (task.boundary.top_w_m2k or task.boundary.bottom_w_m2k):
        raise Unsupported("no_heat_sink", "An insulated board lacks a steady reference temperature")
    if 4 * settings.nx * settings.ny * len(task.layers) > 131072:
        raise Unsupported("grid_budget", "Fine mesh exceeds 131072 thermal nodes")
    board = prepare(task.electrical.job, base_dir) if task.electrical else None
    grids = [Grid(task, 1), Grid(task, 2)]
    if board:
        check_stack(grids[0], board)
        report["dc_provenance"] = {**board.hashes, "code_sha256": _code_hash()}
        report["warnings"].extend(board.warnings)
    vias = all_vias(task, board)
    meshes = {}
    coarse = _level(grids[0], board, vias, meshes, None)
    grid = grids[1]
    fine = _level(grid, board, vias, meshes, coarse)
    quality = _assess(grid, coarse, fine)
    report.update(
        quality=quality,
        peak=fine["peak"],
        rth_k_per_w=fine["matrix"].tolist(),
        site_order=[s.id for s in task.sources],
        site_temperature_c=fine["samples"].tolist(),
        electrical=fine["electrical"],
    )
    if include_field:
        report["temperature_field_c"] = fine["temperature"].reshape(-1, grid.ny, grid.nx).tolist()
    if not quality["passed"]:
        report["reason"] = quality["reasons"][0]
        return
    report.update(status="ok", verdict="unrated")
    if task.limit_c is None:
        return
    if fine["peak"]["temperature_c"] > task.limit_c:
        report.update(verdict="fail")
        report["markers"].append(
            {
                "type": "thermal_excess",
                "role": "observation",
                **fine["peak"],
                "limit_c": task.limit_c,
                "decision_margin_k": quality["decision_margin_k"],
                "root_cause": None,
            }
        )
    else:
        report.update(verdict="pass")


def solve(task: ThermalTask | dict, *, base_dir: str | Path = ".", include_field: bool = False) -> dict:
    """Evaluate a thermal task. Invalid inputs raise, unsupported physics abstains."""
    if isinstance(task, ThermalTask):
        task = task.model_dump()
    task = ThermalTask.model_validate(task)
    data = task.model_dump(mode="json")
    core = current()
    report = {
        "format": "pcbphys.thermal.result/1",
        "name": task.name,
        "scope": "steady_electrothermal" if task.electrical else "steady_thermal",
        "hardware_validation": "not_established",
        "model": "layer_midplanes_fvm_robin_faces_insulated_edges",
        "backend": core.identity if core else "scipy",
        "task": data,
        "task_sha256": digest(data),
        "code_sha256": code_hash(),
        "status": "abstain",
        "verdict": "inconclusive",
        "markers": [],
        "warnings": [
            "Layer-centre temperatures. Surface exchange and material data are supplied assumptions.",
            "Refinement changes and decision margins are screens, not certified error bounds.",
        ],
    }
    if task.electrical:
        report["warnings"].append(
            "Thermal resistance columns keep electrical power fixed. "
            "The reported operating point recomputes DC currents at local temperatures."
        )
        if task.boundary.ambient_c < -20 or task.settings.max_model_c > 120:
            report["warnings"].append(
                "Check the linear resistivity law over the chosen temperature range."
            )
    try:
        with np.errstate(divide="raise", invalid="raise", over="raise"):
            _run(report, task, base_dir, include_field)
    except Unsupported as exc:
        report.update(reason=exc.reason, detail=str(exc))
    except (ArithmeticError, np.linalg.LinAlgError) as exc:
        report.update(reason="numerical_failure", detail=str(exc))
    report["result_sha256"] = digest(report)
    return report
