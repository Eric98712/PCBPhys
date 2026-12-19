"""Optional model-level variational bounds for ports and finite-area readings."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from ._dual import brackets
from ._intervals import evaluate_intervals
from .contract import digest
from .discretize import discretize
from .evaluate import Analysis, _code_hash, solve_file
from .geometry import prepare
from .schema import Job


def _columns(job, selection):
    probes = {p.id: p for p in job.probes}
    resistors = {r.id: r for r in job.resistors}
    if selection is not None and (
        not isinstance(selection, (list, tuple))
        or not all(isinstance(x, str) for x in selection)
        or len(set(selection)) != len(selection)
        or not set(selection) <= {o.id for o in job.observations}
    ):
        raise ValueError("Specify each requested observation id at most once")
    eligible = []
    requested = []
    omitted = []
    columns = []
    drives = []

    def add(kind, pair, values):
        columns.append({"kind": kind, "id": pair.id})
        drives.append(values)

    def pair_drive(pair):
        return {pair.positive: 1.0, pair.negative: -1.0}

    for p in job.ports:
        add("port", p, pair_drive(p))
    names = set()
    for o in job.observations:
        if selection is not None and o.id not in selection:
            continue
        requested.append(o)
        taps = [probes[key] for key in (o.positive, o.negative) if key in probes]
        if any(p.at_mm for p in taps):
            omitted.append(o.id)
            continue
        names.update(p.id for p in taps)
        eligible.append(o)
        add("observation", o, pair_drive(o))
    for o in eligible:
        if not o.kelvin:
            continue
        r = resistors[o.kelvin.resistor]
        ratio = (o.kelvin.reference_ohm or r.resistance_ohm) / r.resistance_ohm
        coeff = pair_drive(o)
        coeff[r.positive] = coeff.get(r.positive, 0.0) - ratio
        coeff[r.negative] = coeff.get(r.negative, 0.0) + ratio
        add("kelvin_error", o, coeff)
    return columns, drives, requested, omitted, names


def _aligned(a, names, extra_levels, *, coarse=False):
    # Re-read and verify the source. In-memory solution arrays and geometry
    # are accessible to callers for diagnostics and can have been changed.
    board = prepare(Job.model_validate_json(a.source_json), a.base_dir)
    if board.hashes != a.board.hashes or board.job != a.board.job:
        raise ValueError("Board or task changed after solve")
    for sheet in board.sheets.values():
        for name in sorted(sheet.probes.keys() & names):
            # Add geometry constraints only. No electrodes are created.
            sheet.areas[name] = sheet.probes[name]
    cache = {}
    settings = board.job.settings
    for level in range(1 if coarse else settings.levels + extra_levels):
        d = discretize(board, settings.max_edge_mm / 2**level, meshes=cache)
    return board, d


def _row(batch, index, lookup):
    return {
        name: {
            "interval": batch.voltage_interval_v[index, k].tolist(),
            "sign": int(batch.voltage_sign[index, k]) or None,
            "width_within_tolerance": bool(batch.voltage_width_within_tolerance[index, k]),
        }
        for name, k in lookup.items()
    }


def enclose(
    analysis: Analysis,
    *,
    observations: list[str] | None = None,
    extra_levels: int = 0,
    adaptive_steps: int | None = None,
) -> dict:
    """Construct bounds for the chosen bounded functionals in the model.

    Pass observations=[] for terminal power only. An omitted point reading
    is returned as null and prevents a full acceptance of the request.
    Set adaptive_steps to 0..12 for the single-sheet P2/BDM1 method,
    using the initial constrained mesh and up to that many local refinements.
    """
    if type(extra_levels) is not int or not 0 <= extra_levels <= 3:
        raise ValueError("extra_levels must be an integer between zero and three")
    if adaptive_steps is not None:
        if type(adaptive_steps) is not int or not 0 <= adaptive_steps <= 12:
            raise ValueError("adaptive_steps must be an integer between zero and twelve")
        if extra_levels:
            raise ValueError("Use adaptive_steps or extra_levels separately")
    a = analysis
    job = a.board.job
    report = a.report
    if digest({k: v for k, v in report.items() if k != "result_sha256"}) != report.get("result_sha256"):
        raise ValueError("Analysis report changed after solve")
    protocol = job.model_dump(exclude={"name", "copper", "kicad"})
    if digest(protocol) != report["provenance"]["protocol_sha256"]:
        raise ValueError("Protocol changed after solve")
    if any(report["provenance"].get(k) != v for k, v in a.board.hashes.items()):
        raise ValueError("Board and analysis report do not match")
    if report["provenance"]["code_sha256"] != _code_hash():
        raise ValueError("Solver code changed after solve")
    columns, drives, requested, omitted, names = _columns(job, observations)
    board, d = _aligned(a, names, extra_levels, coarse=adaptive_steps is not None)
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        if adaptive_steps is None:
            lower, upper, checks = brackets(board, d, drives)
        else:
            from ._quadratic import brackets as quadratic_brackets

            lower, upper, checks = quadratic_brackets(board, d, drives, adaptive_steps)
        observe = {v["id"]: k for k, v in enumerate(columns) if v["kind"] == "observation"}
        kelvin = {v["id"]: k for k, v in enumerate(columns) if v["kind"] == "kelvin_error"}
        results = {}
        currents = np.array([[case["currents_a"][p.id] for p in job.ports] for case in report["cases"]])
        batch = evaluate_intervals(
            currents,
            lower,
            upper,
            checks["column_component"],
            job.settings.absolute_tolerance_ohm,
            job.settings.relative_tolerance,
        )
        for index, case in enumerate(report["cases"]):
            obs = _row(batch, index, observe)
            errors = _row(batch, index, kelvin)
            for name in omitted:
                obs[name] = {"interval": None, "sign": None, "width_within_tolerance": False}
                if any(o.id == name and o.kelvin for o in requested):
                    errors[name] = obs[name].copy()
            results[case["id"]] = {
                "currents_a": case["currents_a"],
                "power_interval_w": batch.power_interval_w[index].tolist(),
                "power_width_within_tolerance": bool(batch.power_width_within_tolerance[index]),
                "observation_interval_v": {k: v["interval"] for k, v in obs.items()},
                "kelvin_error_interval_v": {k: v["interval"] for k, v in errors.items()},
                "observation_sign": {k: v["sign"] for k, v in obs.items()},
                "kelvin_error_sign": {k: v["sign"] for k, v in errors.items()},
                "observation_width_within_tolerance": {
                    k: v["width_within_tolerance"] for k, v in obs.items()
                },
                "kelvin_width_within_tolerance": {
                    k: v["width_within_tolerance"] for k, v in errors.items()
                },
            }
    reasons = []
    if report["status"] != "ok":
        reasons.append("base_report_abstained")
    if omitted:
        reasons.append("point_functionals_unbounded")
    data = {
        "format": "pcbphys.dc.enclosure/1",
        "method": "p1_hybrid_rt0" if adaptive_steps is None else "p2_hybrid_bdm1",
        "scope": "specified_continuum_sheet_and_shell_model_floating_point",
        "hardware_validation": "not_established",
        "available": True,
        "status": "ok" if not reasons else "abstain",
        "reasons": reasons,
        "base_reasons": report["quality"]["reasons"],
        "result_sha256": report["result_sha256"],
        "provenance": report["provenance"].copy(),
        "protocol": protocol,
        "extra_levels": extra_levels,
        "unavailable_point_observations": omitted,
        "columns": columns,
        "lower_ohm": lower.tolist(),
        "upper_ohm": upper.tolist(),
        "checks": checks,
        "cases": results,
        "warnings": [
            *report["warnings"],
            "Bounds assume this geometry, material and contact model. No guaranteed floating-point rounding.",
            "Check each interval width and sign before use. A valid interval may be too wide for a decision.",
        ],
    }
    if adaptive_steps is not None:
        data["adaptive_steps"] = adaptive_steps
    data["enclosure_sha256"] = digest(data)
    return data


def enclose_file(path: str | Path, **kwargs) -> dict:
    return enclose(solve_file(path), **kwargs)
