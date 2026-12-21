"""Matched NRZ channel eye. Re-evaluate the passive line on the pattern harmonics."""

from __future__ import annotations

import hashlib
import platform
from collections import OrderedDict
from copy import deepcopy
from functools import lru_cache
from itertools import groupby
from pathlib import Path
from threading import Lock
from typing import TYPE_CHECKING

import numpy as np
import scipy
from scipy.constants import c

from .. import __version__
from ..contract import digest
from ..core import current
from ..si.analysis import (
    Geometry,
    Model,
    _modal_change,
    _source,
    prepare,
    si_code_hash,
)
from ..si.analysis import geometry as _extract_geometry
from ..si.board import UnsupportedBoard
from ..si.network import inspect_network, modal_network, single_ended
from ..si.schema import Broadband, Lossless
from .markers import evaluate_limits, section_reports
from .schema import EyeTask, Route
from .signal import Drive, coarsen, make_drive, measure

if TYPE_CHECKING:
    from .native import Sampling

_boards: OrderedDict[tuple[str, str], Geometry] = OrderedDict()
_board_lock = Lock()


def clear_geometry_cache() -> None:
    """Discard saved KiCad geometry. The SI cross-section cache is independent."""
    with _board_lock:
        _boards.clear()


def geometry(channel, base_dir) -> Geometry:
    """Reuse only successful extractions, always keyed by the actual board bytes."""
    if channel.kicad is None or current() is not None:
        return _extract_geometry(channel, base_dir)
    path = Path(base_dir) / channel.kicad.path
    board = hashlib.sha256(path.read_bytes()).hexdigest()
    inputs = channel.model_dump(exclude={"name", "edge", "sweep", "victim", "reference_ohm"})
    key = board, digest(inputs)
    with _board_lock:
        hit = _boards.get(key)
        if hit is not None:
            _boards.move_to_end(key)
    if hit is not None:
        return deepcopy(hit)
    # The SI reader opens the board independently. Never cache a parse of a
    # different snapshot under the first hash, even during a concurrent save.
    value = _extract_geometry(channel, base_dir)
    if value.provenance["board_sha256"] != board:
        raise UnsupportedBoard("board_changed", "KiCad source changed during geometry extraction")
    saved = deepcopy(value)
    with _board_lock:
        _boards[key] = saved
        _boards.move_to_end(key)
        if len(_boards) > 32:
            _boards.popitem(last=False)
    return value


@lru_cache(maxsize=1)
def eye_code_hash() -> str:
    """Process snapshot. Restart workers when changing solver sources."""
    sha = hashlib.sha256(si_code_hash().encode())
    for path in sorted(Path(__file__).parent.glob("*.py")):
        sha.update(path.name.encode())
        sha.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return sha.hexdigest()


def _screen(model: Model, drive: Drive | Sampling, info: dict) -> tuple[dict, list[str]]:
    """Same geometric gates as SI, applied to the harmonics actually used here."""
    job = model.job
    stack = job.stackup
    segments = model.geometry.segments
    max_f = float(drive.frequency_hz[-1])
    span = max(s.width_mm if s.gap_mm is None else 2 * s.width_mm + s.gap_mm for s in segments)
    depth = stack.height_mm + stack.upper_height + stack.thickness_mm
    size = max(span, depth) * 1e-3 * max_f * np.sqrt(stack.max_er) / c
    runs = [
        sum(s.length_mm for s in group)
        for _, group in groupby(segments, key=lambda s: (s.width_mm, s.gap_mm))
    ]
    checks = {
        "max_transverse_wavelength_fraction": float(size),
        "shortest_uniform_run_h": min(runs) / stack.max_height,
        "mesh_relative_change": _modal_change(model.lines, model.coarse),
        "extent_relative_change": _modal_change(model.lines, model.small_domain),
        "samples_per_ui": drive.samples_per_ui,
        "samples_per_rise": drive.samples_per_ui
        * len(drive.bits)
        * float(drive.frequency_hz[1])
        * job.edge.rise_ps
        * 1e-12,
        "highest_model_frequency_hz": max_f,
        "lower_band_hz": float(drive.frequency_hz[drive.check_bins]),
        "frequency_bins_including_dc": len(drive.frequency_hz),
        "gaussian_tail_bound_fraction_if_passive": drive.tail_abs,
    }
    clearance = info.get("clearance_mm")
    issues = [
        label
        for flag, label in (
            (size > 0.1, "transverse_size_exceeds_quasi_tem_screen"),
            (len(runs) > 1 and min(runs) < 3 * stack.max_height, "short_discontinuity_region"),
            (
                clearance is not None and clearance < 5 * stack.max_height,
                "insufficient_reference_clearance",
            ),
            (
                isinstance(job.loss, Broadband) and max_f > job.loss.high_hz,
                "outside_dielectric_model_band",
            ),
            (checks["mesh_relative_change"] > job.settings.modal_rtol, "cross_section_mesh"),
            (checks["extent_relative_change"] > job.settings.modal_rtol, "cross_section_extent"),
            (drive.tail_abs > job.settings.step_atol, "truncated_gaussian_tail"),
        )
        if flag
    ]
    return checks, issues


def _waveforms(job: EyeTask, model: Model, drive: Drive, checks: dict):
    channel, edge = model.job, model.job.edge
    f = drive.frequency_hz
    mode = job.mode
    delay_ps = float(model.delays[mode])
    nominal = modal_network(model.lines, f, channel.reference_ohm, channel.loss)
    checks.update(inspect_network(single_ended(nominal), isinstance(channel.loss, Lossless)))
    through = nominal[1][:, mode]
    period = drive.period(through, delay_ps) * edge.incident_v
    metrics = measure(period, drive.bits, job.ui_ps)
    checks["dc_transmission"] = float(through[0].real)
    checks["nominal_flight_ps"] = delay_ps
    checks["period_mean_v"] = float(period.mean())
    checks["period_mean_expected_v"] = float(
        drive.coefficients[0].real * through[0].real * edge.incident_v
    )
    sensitivity = {}

    def compare(label: str, other: np.ndarray):
        alt = measure(other, drive.bits, job.ui_ps)
        delta = {
            "waveform_v": float(np.max(np.abs(period - other))),
            "height_v": abs(metrics["height_v"] - alt["height_v"]),
            "signed_height_v": abs(metrics["signed_height_v"] - alt["signed_height_v"]),
            "width_ui": abs(metrics["width_ui"] - alt["width_ui"]),
        }
        sensitivity[label] = delta

    # Keep the same nominal clock in all perturbations. Retiming each one
    # separately would erase phase uncertainty from the sensitivity check.
    for label, variant in (("mesh", model.coarse), ("extent", model.small_domain)):
        alt = modal_network(variant, f, channel.reference_ohm, channel.loss)
        change = float(
            max(np.max(abs(a[:, mode] - b[:, mode])) for a, b in zip(nominal, alt, strict=True))
        )
        checks[label + "_s_change_abs"] = change
        compare(label, drive.period(alt[1][:, mode], delay_ps) * edge.incident_v)
    compare("lower_band", drive.period(through, delay_ps, cut=True) * edge.incident_v)
    for phase in (0, 1):
        compare("sampling_" + str(phase), coarsen(period, phase))
    checks["sensitivity"] = sensitivity
    return period, metrics, None


def _assess(channel, drive, checks: dict, issues: list[str]) -> dict:
    """Keep numerical gates and the empirical uncertainty bands backend-independent."""
    cfg, edge = channel.settings, channel.edge
    if checks["max_singular_value"] > 1 + 1e-8:
        issues.append("nonpassive")
    if checks["reciprocity_max_abs"] > 1e-9:
        issues.append("nonreciprocal")
    if (checks["unitarity_max_abs"] or 0) > 1e-8:
        issues.append("nonunitary_lossless")
    if abs(checks["period_mean_v"] - checks["period_mean_expected_v"]) > 1e-10 * edge.incident_v:
        issues.append("dc_inconsistency")
    sensitivity = checks["sensitivity"]
    for label, delta in sensitivity.items():
        if label in ("mesh", "extent") and checks[label + "_s_change_abs"] > cfg.scattering_atol:
            issues.append(label + "_s_change")
        if max(delta["waveform_v"], delta["signed_height_v"]) > cfg.step_atol * edge.incident_v:
            issues.append(label + "_voltage_change")
        if delta["width_ui"] > cfg.step_atol:
            issues.append(label + "_width_change")
    changes = {
        key: sum(sensitivity[k][key] for k in ("mesh", "extent", "lower_band"))
        + max(sensitivity[k][key] for k in ("sampling_0", "sampling_1"))
        for key in ("height_v", "width_ui")
    }
    changes["height_v"] += 2 * drive.tail_abs * edge.incident_v
    return changes


def _signal(
    job: EyeTask, drive: Drive | Sampling, period: np.ndarray, delay_ps: float, include: bool
) -> dict:
    edge = job.channel.edge
    return {
        "pattern": "PRBS7",
        "recurrence": "b[n+7] = b[n+6] XOR b[n]",
        "seed": "1111111",
        "bits": drive.bits.tolist(),
        "rate_bps": job.bitrate_bps,
        "ui_ps": job.ui_ps,
        "samples_per_ui": drive.samples_per_ui,
        "dt_ps": job.ui_ps / drive.samples_per_ui,
        "harmonic_spacing_hz": float(drive.frequency_hz[1]),
        "edge_10_90_ps": edge.rise_ps,
        "incident_swing_v": edge.incident_v,
        "incident_levels_v": [-edge.incident_v / 2, edge.incident_v / 2],
        "alignment": "advance_by_nominal_modal_flight",
        "advance_ps": delay_ps,
        "sample_phase_ui": 0.5,
        "crossing_coordinate": "UI relative to nominal sample centre",
        "threshold_v": 0.0,
        "waveform_v": period.tolist() if include else None,
    }


def _unavailable(checks: dict, issues: list[str]) -> dict:
    return {
        "status": "abstain",
        "verdict": "inconclusive",
        "metrics": None,
        "metric_changes": None,
        "quality": {**checks, "passed": False, "reasons": issues},
        "sections": [],
        "markers": [],
        "observation": None,
        "checks": [],
        "eye": None,
    }


def _analyse(job: EyeTask, model: Model, info: dict, include: bool, solver=None) -> dict:
    drive = make_drive(job) if solver is None else solver.plan(job)
    checks, issues = _screen(model, drive, info)
    if issues:
        return _unavailable(checks, issues)
    run = _waveforms if solver is None else solver.waveforms
    period, metrics, values = run(job, model, drive, checks)
    changes = _assess(model.job, drive, checks, issues)
    if issues:
        return _unavailable(checks, issues)
    sections = section_reports(model, job, info, values)
    return {
        "status": "ok",
        "quality": {**checks, "passed": True, "reasons": []},
        "metrics": metrics,
        "metric_changes": changes,
        "sections": sections,
        "eye": _signal(job, drive, period, checks["nominal_flight_ps"], include),
        **evaluate_limits(job, metrics, changes, sections, info),
    }


def solve(
    task: EyeTask | dict,
    *,
    base_dir: str | Path = ".",
    route: Route | dict | None = None,
    include_waveform: bool = True,
    solver=None,
) -> dict:
    """Evaluate a periodic, matched passive channel without writing design data."""
    return _solve_channel(task, base_dir, route=route, include_waveform=include_waveform, solver=solver)


def _solve_channel(
    task, base_dir, selected: Geometry | None = None, *, route=None, include_waveform=True, solver=None
):
    """Board callers can supply a validated channel on their existing source snapshot."""
    if solver is None and (core := current()) is not None:
        solver = core.eye
    job = EyeTask.model_validate(task)
    location = Route.model_validate(route) if route is not None else None
    if location:
        location.check(job.channel)
    info = {"type": "kicad" if job.channel.kicad else "explicit"}
    if job.channel.kicad:
        src = job.channel.kicad
        info.update(
            net_names=src.nets,
            signal_layer=src.signal_layer,
            reference_net=src.reference_net,
            y_axis="down",
        )
        if job.channel.stackup != "from_board":
            info.update(signal_layer="F.Cu", reference_layers=["B.Cu"])
    try:
        geo = geometry(job.channel, base_dir) if selected is None else selected
        info.update(geo.provenance)
        if location:
            info.update(location.model_dump(exclude_none=True))
        if job.reverse:
            geo = Geometry(geo.segments[::-1], geo.provenance)
        model = prepare(job.channel, geo)
        if not location:
            info.update(_source(model))
        info["input_order"] = "increasing_x_then_y" if job.channel.kicad else "as_supplied"
        info["ports_reversed"] = job.reverse
        if job.reverse and info.get("slices"):
            info["slices"] = [
                [{**s, "start_mm": s["end_mm"], "end_mm": s["start_mm"]} for s in row]
                for row in reversed(info["slices"])
            ]
        data = _analyse(job, model, info, include_waveform, solver)
    except (ArithmeticError, np.linalg.LinAlgError, UnsupportedBoard) as exc:
        if hasattr(exc, "board_sha256"):
            info.update(getattr(exc, "geometry", {}))
            info["board_sha256"] = exc.board_sha256
        point = getattr(exc, "coordinates_mm", None)
        code = getattr(exc, "code", "numerical_failure")
        data = _unavailable({"detail": str(exc), "coordinates_mm": point}, [code])
        if point is not None:
            data["markers"] = [
                {
                    "kind": "model_exclusion",
                    "reason": code,
                    "at_mm": point,
                    "layer": info.get("affected_reference")
                    or (
                        "B.Cu"
                        if code in ("reference_gap", "reference_margin")
                        and job.channel.stackup != "from_board"
                        else None
                    ),
                    "interpretation": "Unsupported geometry here. No eye has been predicted.",
                }
            ]
    body = {
        "format": "pcbphys.eye.result/1",
        "name": job.name,
        "mode": "differential" if job.mode else "single_ended",
        "reference_impedance_ohm": job.impedance_reference_ohm,
        "hardware_validation": "not_established",
        "specification": job.model_dump(),
        "geometry": info,
        "assumptions": [
            "Periodic NRZ PRBS7 with Gaussian edges, fixed clock and matched real terminations.",
            "Opposite half-amplitude leg drives for differential mode. Reported voltages are differential for a pair.",
            "Uniform ideal references and quasi-TEM sections. No pad, via, bend, launch, mask or step fringing model.",
            "No active devices, noise, clock recovery, equalization, random jitter, BER or protocol qualification.",
            "The SI sweep is metadata. The transfer is evaluated directly on all retained PRBS harmonics.",
            "Numerical changes are empirical screens, not guaranteed error bounds or production margins.",
        ],
        "provenance": {
            "version": __version__,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "input_sha256": digest(job.model_dump()),
            "route_sha256": digest(location.model_dump()) if location else None,
            "code_sha256": eye_code_hash(),
            **({"backend": solver.backend} if solver is not None else {}),
        },
        **data,
    }
    return {**body, "result_sha256": digest(body)}
