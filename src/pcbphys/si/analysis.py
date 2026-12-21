"""Geometry, frequency and time evaluation with an explicit abstention protocol."""

from __future__ import annotations

import hashlib
import platform
from dataclasses import dataclass
from functools import lru_cache
from itertools import groupby
from pathlib import Path

import numpy as np
import scipy
from scipy.constants import c

from .. import __version__
from ..contract import digest
from ..core import current, provenance
from ..evaluate import _code_hash
from .board import UnsupportedBoard, extract_board
from .network import Line, inspect_network, line_from_section, modal_network, rlgc, single_ended
from .schema import Broadband, Lossless, Segment, SiTask, Stackup, check_segments
from .section import Section, extract
from .time import time_grid, time_report, wave_metrics, waveforms


def si_code_hash() -> str:
    """Include shared KiCad and contract code; keep DC-only provenance independent of SI."""
    core = current()
    return _hash_si() if core is None else core.snapshot("si", _hash_si)


def _hash_si() -> str:
    sha = hashlib.sha256(_code_hash().encode())
    for path in sorted(Path(__file__).parent.glob("*.py")):
        sha.update(path.name.encode())
        sha.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return sha.hexdigest()


def _extract_section(
    kind,
    width,
    gap,
    height,
    copper,
    er,
    resolution,
    extent,
    lower=(),
    upper=(),
    wall=None,
    coplanar=None,
) -> Section:
    field = extract(
        kind=kind,
        width_mm=width,
        gap_mm=gap,
        height_mm=height,
        thickness_mm=copper,
        er=er,
        resolution=resolution,
        extent=extent,
        lower_plies=lower,
        upper_plies=upper,
        side_er=wall,
        coplanar_gap_mm=coplanar,
    )
    for m in (field.c0_f_m, field.c_f_m, field.csub_f_m):
        m.flags.writeable = False
    return field


_reference_sections = lru_cache(maxsize=256)(_extract_section)


def _section_cache():
    core = current()
    return _reference_sections if core is None else core.symmetric


def _cached(*args, **kwargs):
    return _section_cache()(*args, **kwargs)


_cached.cache_clear = lambda: _section_cache().cache_clear()
_cached.cache_info = lambda: _section_cache().cache_info()


@dataclass(frozen=True)
class Geometry:
    segments: list[Segment]
    provenance: dict


def geometry(job: SiTask, base_dir: str | Path) -> Geometry:
    if job.segments:
        return Geometry(job.segments, {"type": "explicit", "assumption": "unbroken_infinite_reference"})
    if (core := current()) is not None:
        return core.geometry.window(
            "si", job, Path(base_dir) / job.kicad.path, lambda: _board_geometry(job, base_dir)
        )
    return _board_geometry(job, base_dir)


def _board_geometry(job: SiTask, base_dir: str | Path) -> Geometry:
    k = job.kicad
    if job.stackup == "from_board":
        from .multilayer import extract_layers

        return extract_layers(job, Path(base_dir) / k.path)
    data = extract_board(
        Path(base_dir) / k.path, nets=k.nets, reference_net=k.reference_net, clearance_mm=k.clearance_mm
    )
    segments = [Segment.model_validate(s) for s in data["segments"]]
    check_segments(segments, job.stackup, job.lines)
    return Geometry(segments, data["provenance"])


@dataclass(frozen=True)
class Model:
    job: SiTask
    geometry: Geometry
    fields: list[Section]
    lines: list[Line]
    coarse: list[Line]
    small_domain: list[Line]

    @property
    def delays(self):
        return np.sum([s.delay_ps for s in self.lines], axis=0)


def prepare(job: SiTask, geo: Geometry) -> Model:
    if job.stackup == "from_board":
        stack = Stackup.model_validate(geo.provenance["resolved_stackup"])
        job = SiTask.model_validate(
            {**job.model_dump(), "kicad": None, "segments": geo.segments, "stackup": stack}
        )
    stack = job.stackup
    check_segments(geo.segments, stack, job.lines)
    cfg = job.settings

    def fields(n, extent):
        return [
            (_cached if s.coplanar_gap_mm is None else _reference_sections)(
                stack.kind,
                s.width_mm,
                s.gap_mm,
                stack.height_mm,
                stack.thickness_mm,
                stack.er,
                n,
                extent,
                stack.lower,
                stack.upper,
                stack.side_er,
                *((s.coplanar_gap_mm,) if s.coplanar_gap_mm is not None else ()),
            )
            for s in geo.segments
        ]

    def lines(arr):
        return [
            line_from_section(field, seg, stack) for field, seg in zip(arr, geo.segments, strict=True)
        ]

    ref = fields(cfg.resolution, cfg.extent_h)
    return Model(
        job,
        geo,
        ref,
        lines(ref),
        lines(fields(cfg.resolution // 2, cfg.extent_h)),
        lines(fields(cfg.resolution, cfg.extent_h / 2)),
    )


def _modal_change(lines, other):
    return float(
        max(
            np.max(abs(a / b - 1))
            for ref, test in zip(lines, other, strict=True)
            for a, b in [(test.z_ohm, ref.z_ohm), (test.delay_ps, ref.delay_ps)]
        )
    )


def _attenuation(through):
    return -20 * np.log10(np.maximum(np.abs(through), 1e-15))


def frequency_metrics(s, modal):
    n = s.shape[1] // 2
    metrics = {
        "max_s11_abs": float(np.max(abs(s[:, 0, 0]))),
        "max_insertion_loss_db": float(np.max(_attenuation(s[:, n, 0]))),
    }
    if n == 2:
        metrics.update(
            {
                "max_next_abs": float(np.max(abs(s[:, 1, 0]))),
                "max_fext_abs": float(np.max(abs(s[:, 3, 0]))),
                "max_sdd11_abs": float(np.max(abs(modal[0][:, 1]))),
                "max_differential_insertion_loss_db": float(np.max(_attenuation(modal[1][:, 1]))),
            }
        )
    return metrics


def _source(model: Model):
    g, job = model.geometry, model.job
    raw = g.provenance
    hint = raw.get("stackup_hint", {})
    mismatch = {
        key: {"board": v, "task": getattr(job.stackup, key)}
        for key, v in hint.items()
        if getattr(job.stackup, key) != v
    }
    if mismatch:
        return {
            **raw,
            "stackup_overrides": mismatch,
            "warnings": [
                *raw["warnings"],
                "Explicit task values override board stackup. Verify these assumptions.",
            ],
        }
    return raw


def _section_reports(model: Model):
    job = model.job
    result = []
    offset = 0.0
    flight = np.zeros(job.lines)
    previous = np.full(job.lines, job.reference_ohm)
    for idx, (spec, line, field, coarse, smaller) in enumerate(
        zip(
            model.geometry.segments,
            model.lines,
            model.fields,
            model.coarse,
            model.small_domain,
            strict=True,
        )
    ):
        samples = [0.0, job.sweep.start_hz, job.sweep.stop_hz]
        if isinstance(job.loss, Broadband):
            samples.append(job.loss.reference_hz)
        entry = {
            "index": idx,
            "offset_mm": offset,
            "ideal_entrance_reflection": ((line.z_ohm - previous) / (line.z_ohm + previous)).tolist(),
            "nominal_entrance_echo_ps": (2 * flight).tolist(),
            **spec.model_dump(),
            "z_quasistatic_ohm": line.z_ohm.tolist(),
            "effective_er": line.eeff.tolist(),
            "flight_ps": line.delay_ps.tolist(),
            "c_vacuum_f_m": field.c0_f_m.tolist(),
            "c_f_m": field.c_f_m.tolist(),
            "c_substrate_f_m": field.csub_f_m.tolist(),
            "rlgc": rlgc(line, np.unique(samples), job.loss),
            "field_quality": {
                **field.diagnostics,
                "mesh_relative_change": _modal_change([line], [coarse]),
                "extent_relative_change": _modal_change([line], [smaller]),
            },
        }
        if job.lines == 2:
            entry.update(
                {"differential_ohm": float(line.z_ohm[1] * 2), "common_ohm": float(line.z_ohm[0] / 2)}
            )
        result.append(entry)
        flight += line.delay_ps
        previous = line.z_ohm
        offset += spec.length_mm
    return result


def _series(f, modal, s):
    result = {"frequency_hz": f.tolist(), "s_real": s.real.tolist(), "s_imag": s.imag.tolist()}
    through = s[:, s.shape[1] // 2, 0]
    # Midpoint delay estimate is undefined near a transmission null or phase wrap.
    delta = np.angle(through[1:] * through[:-1].conj())
    reliable = (abs(delta) < 0.9 * np.pi) & (np.minimum(abs(through[1:]), abs(through[:-1])) >= 1e-5)
    result["through_group_delay_ps"] = [
        float(delay) if valid else None
        for delay, valid in zip(-1e12 * delta / (2 * np.pi * np.diff(f)), reliable, strict=True)
    ]
    if s.shape[1] == 4:
        # Orthogonal power waves. Zdd=2R, Zcc=R/2. No mode conversion by symmetry.
        result["mixed_mode"] = {
            label: {"real": a[:, i].real.tolist(), "imag": a[:, i].imag.tolist()}
            for prefix, i in [("cc", 0), ("dd", 1)]
            for suffix, a in zip(("11", "21", "22"), modal, strict=True)
            for label in ["s" + prefix + suffix]
        }
    return result


def _basic_checks(model: Model, grid):
    job = model.job
    notes = []
    delay = float(model.delays.max())
    max_f = job.sweep.stop_hz if grid is None else max(job.sweep.stop_hz, grid.bandwidth_hz)
    span = max(
        s.width_mm if s.gap_mm is None else 2 * s.width_mm + s.gap_mm for s in model.geometry.segments
    )
    depth = job.stackup.height_mm + job.stackup.upper_height + job.stackup.thickness_mm
    size = max(span, depth) * 1e-3 * max_f * np.sqrt(job.stackup.max_er) / c
    df = (job.sweep.stop_hz - job.sweep.start_hz) / (job.sweep.points - 1)
    runs = [
        sum(s.length_mm for s in block)
        for _, block in groupby(
            model.geometry.segments, key=lambda s: (s.width_mm, s.gap_mm, s.coplanar_gap_mm)
        )
    ]
    quality = {
        "max_transverse_wavelength_fraction": float(size),
        "highest_model_frequency_hz": float(max_f),
        "frequency_step_times_flight": df * delay * 1e-12,
        "shortest_uniform_run_h": min(runs) / job.stackup.max_height,
        "mesh_relative_change": _modal_change(model.lines, model.coarse),
        "extent_relative_change": _modal_change(model.lines, model.small_domain),
    }
    if size > 0.1:
        notes.append("transverse_size_exceeds_quasi_tem_screen")
    if len(runs) > 1 and min(runs) < 3 * job.stackup.max_height:
        notes.append("short_discontinuity_region")
    if df * delay * 1e-12 > 1 / 16:
        notes.append("coarse_frequency_grid")
    clearance = job.kicad.clearance_mm if job.kicad else model.geometry.provenance.get("clearance_mm")
    if clearance is not None and clearance < 5 * job.stackup.max_height:
        notes.append("insufficient_reference_clearance")
    if isinstance(job.loss, Broadband) and max_f > job.loss.high_hz:
        notes.append("outside_dielectric_model_band")
    if quality["mesh_relative_change"] > job.settings.modal_rtol:
        notes.append("cross_section_mesh")
    if quality["extent_relative_change"] > job.settings.modal_rtol:
        notes.append("cross_section_extent")
    return quality, notes


def analyze(model: Model, *, full: bool, capture: list | None = None) -> dict:
    """Optionally retain just the three screened victim traces, in incident volts."""
    if capture is not None and (capture or model.job.victim is None):
        raise ValueError("A capture requires an empty list and a loaded victim")
    job = model.job
    cfg = job.settings
    delay = float(model.delays.max())
    grid = time_grid(job.edge, delay) if job.edge else None
    quality, reasons = _basic_checks(model, grid)
    f = np.linspace(job.sweep.start_hz, job.sweep.stop_hz, job.sweep.points)
    modal = modal_network(model.lines, f, job.reference_ohm, job.loss)
    s = single_ended(modal)
    checks = inspect_network(s, isinstance(job.loss, Lossless))
    quality.update(checks)
    if checks["max_singular_value"] > 1 + 1e-8:
        reasons.append("nonpassive")
    if checks["reciprocity_max_abs"] > 1e-9:
        reasons.append("nonreciprocal")
    if (checks["unitarity_max_abs"] or 0) > 1e-8:
        reasons.append("nonunitary_lossless")
    if np.min(np.abs(s[:, job.lines, 0])) < 1e-15 or np.min(abs(modal[1])) < 1e-15:
        reasons.append("transmission_below_numeric_floor")
    metrics = frequency_metrics(s, modal)
    metrics["max_flight_ps"] = delay
    metrics["mode_skew_ps"] = float(np.ptp(model.delays))
    metrics["max_z_deviation_ohm"] = float(
        max(np.max(abs(line.z_ohm - job.reference_ohm)) for line in model.lines)
    )
    # Measure peak sensitivity to interleaved frequency samples.
    mid = modal_network(model.lines, (f[1:] + f[:-1]) / 2, job.reference_ohm, job.loss, lane="mid")
    ms = single_ended(mid)
    if (
        np.min(np.abs(ms[:, job.lines, 0])) < 1e-15 or np.min(abs(mid[1])) < 1e-15
    ) and "transmission_below_numeric_floor" not in reasons:
        reasons.append("transmission_below_numeric_floor")
    half_metrics = frequency_metrics(ms, mid)
    peak_db_change = max(
        max(0.0, half_metrics[k] - metrics[k]) for k in half_metrics if k.endswith("_db")
    )
    quality["interleaved_loss_change_db"] = peak_db_change
    if peak_db_change > 0.1:
        reasons.append("unresolved_insertion_loss_peak")
    mid_change = float(np.max(np.abs(ms - (s[:-1] + s[1:]) / 2)))
    quality["midpoint_interpolation_change_abs"] = mid_change
    if mid_change > cfg.scattering_atol:
        reasons.append("frequency_midpoint_change")
    if grid:
        waves, td = waveforms(model.lines, job, grid, check_wrap=True)
        if capture is not None:
            capture.append(waves[-2:] * job.edge.incident_v)
        quality["time"] = td
        metrics.update(wave_metrics(waves, job.edge))
        if td["wrap_change_abs"] > cfg.step_atol:
            reasons.append("periodic_time_alias")
        if td["precursor_max_abs"] > cfg.step_atol:
            reasons.append("unresolved_precursor")
        if job.victim:
            # A short FFT can completely miss a slow settling pole at two high-Z ends.
            # Treat this static RC scale as a conservative screen, not a pole estimate.
            near, far = job.victim.near, job.victim.far
            c_pf = sum(line.length_mm * 1e9 * line.cm.mean() for line in model.lines)
            scale_ps = float(
                (c_pf + near.capacitance_pf + far.capacitance_pf)
                / (1 / near.resistance_ohm + 1 / far.resistance_ohm)
            )
            td["victim_rc_screen_ps"] = scale_ps
            if grid.times_ps[-1] < 5 * scale_ps:
                reasons.append("victim_window_too_short")
            tail = float(np.max(abs(waves[6:, -16:])))
            td["victim_tail_abs"] = tail
            if tail > cfg.step_atol:
                reasons.append("victim_unsettled")
        if np.any(abs(waves[0]) >= 1 - 1e-9) or (job.lines == 2 and np.any(abs(waves[4]) >= 1 - 1e-9)):
            reasons.append("tdr_transform_out_of_range")
    variations = {k: max(0.0, half_metrics.get(k, v) - v) for k, v in metrics.items()}
    for label, other in (("mesh", model.coarse), ("extent", model.small_domain)):
        alt = modal_network(other, f, job.reference_ohm, job.loss, lane=label)
        sa = single_ended(alt)
        err = float(np.max(abs(sa - s)))
        quality[label + "_s_change_abs"] = err
        if err > cfg.scattering_atol:
            reasons.append(label + "_s_change")
        am = frequency_metrics(sa, alt)
        flight = np.sum([line.delay_ps for line in other], axis=0)
        am["max_flight_ps"] = float(max(flight))
        am["mode_skew_ps"] = float(np.ptp(flight))
        am["max_z_deviation_ohm"] = float(
            max(np.max(abs(line.z_ohm - job.reference_ohm)) for line in other)
        )
        if grid:
            w, _ = waveforms(other, job, grid, check_wrap=False, lane="step_" + label)
            if capture is not None:
                capture.append(w[-2:] * job.edge.incident_v)
            diff = float(np.max(abs(waves - w)))
            quality["time"][label + "_step_change_abs"] = diff
            if diff > cfg.step_atol:
                reasons.append(label + "_step_change")
            am.update(wave_metrics(w, job.edge))
        for key in metrics:
            variations[key] += abs(metrics[key] - am[key])
    if grid:
        # Either parity can coincidentally hit the full-grid maximum. Keep both
        # endpoints so the phase check doesn't change the observation window.
        phases = []
        for start in (1, 2):
            samples = np.concatenate((waves[:, :1], waves[:, start:-1:2], waves[:, -1:]), axis=1)
            phases.append(wave_metrics(samples, job.edge))
        sensitivity = {key: max(abs(metrics[key] - row[key]) for row in phases) for key in phases[0]}
        td["peak_sampling_changes"] = sensitivity
        if any(
            change > cfg.step_atol * (job.edge.incident_v if key.endswith("_v") else 1)
            for key, change in sensitivity.items()
        ):
            reasons.append("unresolved_time_peak")
        for key, change in sensitivity.items():
            variations[key] += td["wrap_change_abs"] * (job.edge.incident_v if key.endswith("_v") else 1)
            variations[key] += change
    if reasons and capture is not None:
        capture.clear()
    entry = {
        "status": "abstain" if reasons else "ok",
        "quality": {**quality, "passed": not reasons, "reasons": reasons},
        "metrics": metrics,
        "metric_changes": variations,
    }
    if full:
        entry.update(
            {
                "sections": _section_reports(model),
                "mode_order": ["single"] if job.lines == 1 else ["even", "odd"],
                "nominal_modal_flight_ps": model.delays.tolist(),
                "sweep": _series(f, modal, s),
                "time": time_report(waves, grid, job) if grid else None,
            }
        )
    return entry


def failure(exc: Exception) -> dict:
    return {
        "status": "abstain",
        "quality": {
            "passed": False,
            "reasons": [getattr(exc, "code", "numerical_failure")],
            "detail": str(exc),
            "coordinates_mm": getattr(exc, "coordinates_mm", None),
        },
        "metrics": None,
        "metric_changes": None,
    }


def finalize(data: dict, job: SiTask, kind: str, code: str | None = None) -> dict:
    body = {
        "format": "pcbphys.si." + kind + "/1",
        "name": job.name,
        "scope": "quasi_tem_passive_symmetric",
        "hardware_validation": "not_established",
        "provenance": {
            **provenance(),
            "version": __version__,
            "code_sha256": code or si_code_hash(),
            "input_sha256": digest(job.model_dump()),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        **data,
    }
    return {**body, "result_sha256": digest(body)}


def solve(task: SiTask | dict, *, base_dir: str | Path = ".") -> dict:
    return _solve_channel(SiTask.model_validate(task), base_dir)


def _solve_channel(job: SiTask, base_dir, selected: Geometry | None = None) -> dict:
    """Board callers can supply a validated channel on their existing source snapshot."""
    info = {"type": "explicit"} if not job.kicad else {"type": "kicad"}
    try:
        geo = geometry(job, base_dir) if selected is None else selected
        info = geo.provenance
        model = prepare(job, geo)
        info = _source(model)
        data = analyze(model, full=True)
    except (ArithmeticError, np.linalg.LinAlgError, UnsupportedBoard) as exc:
        data = failure(exc)
        if hasattr(exc, "board_sha256"):
            info.update(getattr(exc, "geometry", {}), board_sha256=exc.board_sha256)
    data.update(
        {
            "specification": job.model_dump(),
            "geometry": info,
            "reference_ohm": job.reference_ohm,
            "port_order": ["near1", "far1"] if job.lines == 1 else ["near1", "near2", "far1", "far2"],
            "assumptions": [
                "Uniform cross sections and continuous ideal reference. Mirror symmetry for pairs.",
                *(
                    [
                        "Coplanar rails are continuous ideal grounds of the signal thickness. No slotline mode or stitching inductance."
                    ]
                    if any(s.coplanar_gap_mm is not None for s in (job.segments or []))
                    else []
                ),
                "Ideal abrupt junctions. No localized fringing, bends, launches, vias, radiation or mask.",
                "Real reference impedances. Standard waves use matched ports. Nominal flight times exclude dispersion.",
                *(
                    [
                        "Additional victim voltages use passive RC ends, with the aggressor matched and victim sources off."
                    ]
                    if job.victim
                    else []
                ),
                "Numerical sensitivity checks are not error bounds or hardware qualification.",
                *(
                    []
                    if isinstance(job.loss, Lossless)
                    else [
                        "Smooth slab skin effect, prescribed return factor, no edge/proximity loss.",
                        "Fixed-field dielectric participation with a finite band of relaxation times.",
                    ]
                ),
            ],
        }
    )
    return finalize(data, job, "result")
