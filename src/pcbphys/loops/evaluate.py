"""Evaluate and gate local return models. No measured-device or complete-board claims."""

from __future__ import annotations

import copy
import hashlib
import platform
from functools import lru_cache
from math import hypot, isclose, pi, sqrt
from pathlib import Path
from typing import Annotated, Literal

import numpy as np
import scipy
from pydantic import Field, TypeAdapter
from scipy.constants import c

from .. import __version__
from ..contract import digest
from ..schema import Name, Spec
from ..si.analysis import si_code_hash
from ..si.board import UnsupportedBoard
from . import barrels, slot
from .board import extract_board
from .schema import LoopJob, Slot, Via

HASH = Annotated[str, Field(pattern="^[0-9a-f]{64}$")]
Fraction = Annotated[float, Field(ge=0, le=1)]
Nonnegative = Annotated[float, Field(ge=0)]
SIZE_LIMIT = 0.05
SURFACE_LIMIT = 0.002
REFINABLE = frozenset(
    {
        "inductance_change",
        "current_split_change",
        "barrel_source_surface",
        "barrel_source_pair_reference",
        "aperture_source_surface",
        "aperture_source_pair_reference",
    }
)


class Provenance(Spec):
    version: Name
    code_sha256: HASH
    input_sha256: HASH
    python: Name
    numpy: Name
    scipy: Name


class Base(Spec):
    format: Literal["pcbphys.loop.result/1"]
    name: Name
    scope: Literal["local_pec_external_inductance"]
    hardware_validation: Literal["not_established"]
    specification: LoopJob
    provenance: Provenance
    geometry: dict
    exclusions: list[str]
    result_sha256: HASH


class Series(Spec):
    model: Literal["isolated_series_L_between_equal_resistances"]
    reactance_ohm: Nonnegative
    reflection_abs: Fraction


class AperturePath(Spec):
    negative_exit_mm: float
    positive_exit_mm: float
    negative_neck_mm: Nonnegative
    positive_neck_mm: Nonnegative
    equivalent_straight_length_mm: Nonnegative


class SlotMetrics(Spec):
    quantity: Literal["slot_excess_nh"]
    value_nh: Nonnegative
    negative_fraction: Fraction | None
    positive_fraction: Fraction | None
    straight_nh_per_mm: Nonnegative
    aperture_path: AperturePath | None
    sensitivity: Series


class Alternative(Spec):
    value_nh: Nonnegative
    return_fractions: dict[Name, Fraction]
    observed_change_nh: Nonnegative


class ViaMetrics(Spec):
    quantity: Literal["via_section_nh"]
    value_nh: Nonnegative
    section_nh_per_mm: Nonnegative
    return_fractions: dict[Name, Fraction]
    return_distances_mm: dict[Name, Nonnegative]
    alternative_aperture_source: Alternative | None
    sensitivity: Series


class Refinement(Spec):
    initial_order: int = Field(ge=6, le=32)
    final_order: int = Field(ge=6, le=32)
    initial_reasons: list[str] = Field(min_length=1)
    initial_max_relative_change: Nonnegative
    initial_max_fraction_change: Nonnegative


class Passed(Spec):
    passed: Literal[True]
    reasons: list[str] = Field(max_length=0)
    span_mm: Nonnegative
    electrical_length: Fraction
    electrical_limit: Fraction
    observed_change_nh: Nonnegative
    max_relative_change: Nonnegative
    max_fraction_change: Nonnegative
    checks: dict
    refinement: Refinement | None = None


class Rejected(Spec):
    passed: Literal[False]
    reasons: list[str] = Field(min_length=1)
    detail: str
    coordinates_mm: list[float] | None
    diagnostics: dict
    refinement: Refinement | None = None


class Streams(Spec):
    symmetry: Literal["even_stream_about_slot_x"]
    x_mm: list[float]
    y_mm: list[float]
    baseline_return_cumulative: list[float]
    return_cumulative: list[list[float]]
    signal_stream_change: list[list[float]]


class Currents(Spec):
    angle_deg: list[float]
    signed_current_per_rad: dict[Name, list[float]]


class SlotOK(Base):
    status: Literal["ok"]
    resolved: Slot
    metrics: SlotMetrics
    quality: Passed
    fields: Streams | None


class ViaOK(Base):
    status: Literal["ok"]
    resolved: Via
    metrics: ViaMetrics
    quality: Passed
    fields: Currents | None


class Abstain(Base):
    status: Literal["abstain"]
    resolved: Slot | Via | None
    metrics: None
    fields: None
    quality: Rejected


CONTRACT = TypeAdapter(SlotOK | ViaOK | Abstain)


def result_schema():
    return {"title": "PCBPhys local return result v1", **CONTRACT.json_schema()}


def loop_code_hash():
    sha = hashlib.sha256(si_code_hash().encode())
    for path in sorted(Path(__file__).parent.glob("*.py")):
        sha.update(path.name.encode())
        sha.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return sha.hexdigest()


def finalize(body, inputs, kind, code):
    result = {
        "format": f"pcbphys.loop.{kind}/1",
        "scope": "local_pec_external_inductance",
        "hardware_validation": "not_established",
        "provenance": {
            "version": __version__,
            "input_sha256": digest(inputs),
            "code_sha256": code,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "python": platform.python_version(),
        },
        **body,
    }
    return {**result, "result_sha256": digest(result)}


def resolve(job, folder):
    if isinstance(job.geometry, (Slot, Via)):
        return job.geometry, {"type": "explicit"}
    g, info = extract_board(job.geometry, folder)
    gap = info["stackup"]["gaps"][info.get("gap_index", 0)]
    if abs(gap["er"] - job.er) > 1e-8:
        exc = UnsupportedBoard("stackup_er", "Task er disagrees with the selected KiCad dielectric")
        exc.board_sha256 = info["board_sha256"]
        raise exc
    return g, info


def failure(exc, diagnostics=None, coord=None):
    return {
        "status": "abstain",
        "metrics": None,
        "fields": None,
        "quality": {
            "passed": False,
            "reasons": [getattr(exc, "code", "numerical_failure")],
            "detail": str(exc),
            "coordinates_mm": getattr(exc, "coordinates_mm", None) or coord,
            "diagnostics": diagnostics or {},
        },
    }


@lru_cache(maxsize=256)
def _slot_level(key, order, extent, limit):
    return slot.solve_level(Slot.model_validate_json(key), order, extent, limit=limit)


@lru_cache(maxsize=512)
def _via_level(key, order, aperture):
    return barrels.solve_level(Via.model_validate_json(key), order, aperture=aperture)


def clear_cache():
    """Clear local response and straight-line caches for reproducible cold tests."""
    _slot_level.cache_clear()
    _via_level.cache_clear()
    slot._baseline.cache_clear()
    slot._cached_modes.cache_clear()
    barrels._harmonics.cache_clear()
    barrels._angular_samples.cache_clear()
    barrels._cached_span.cache_clear()


def _sensitivity(job, value):
    x = 2 * pi * job.test_frequency_hz * 1e-9 * value
    return {
        "model": "isolated_series_L_between_equal_resistances",
        "reactance_ohm": x,
        "reflection_abs": x / hypot(2 * job.reference_ohm, x),
    }


def _difference(fine, other, key, side):
    shift = abs(fine[key] - other[key])
    change = shift / max(1e-30, fine[key])
    if side:
        fraction = max(
            abs(fine["return_fractions"][k] - other["return_fractions"][k])
            for k in fine["return_fractions"]
        )
    else:
        fraction = abs((fine["negative_fraction"] or 0.0) - (other["negative_fraction"] or 0.0))
    return {"change_nh": shift, "relative_change": change, "fraction_change": fraction}


def _assess(deltas):
    return {
        k: max(d[k] for d in deltas.values())
        for k in ["change_nh", "relative_change", "fraction_change"]
    }


def _slot_trials(job, g, info, fields):
    n = job.settings.slot_order
    key = g.model_dump_json()
    fine = slot.solve_level(g, n, fields=True) if fields else _slot_level(key, n, 3.0, None)
    trials = {}
    if g.aperture:
        trials["coarser_grid"] = _slot_level(key, n // 2, 3.0, None)
        trials["closer_boundary"] = _slot_level(key, n, 1.5, None)
        window = info.get("uniform_half_window_mm")
        radius = g.aperture.along_mm / 2 + 3 * max(
            g.aperture.along_mm, g.aperture.across_mm, 4 * g.height_mm
        )
        if window and window < radius:
            trials["constrained_window"] = _slot_level(key, n, 3.0, window)
    deltas = {k: _difference(fine, t, "excess_nh", False) for k, t in trials.items()}
    observed = (
        _assess(deltas)
        if deltas
        else dict.fromkeys(("change_nh", "relative_change", "fraction_change"), 0.0)
    )
    checks = {
        "order": n,
        "degrees": fine["degrees"],
        "iterations": fine["iterations"],
        "residual": fine["residual"],
        "energy_work_relative": fine.get("energy_work_relative", 0.0),
        "charge_tail": fine["charge_tail"],
        "max_signal_stream_change": fine.get("max_signal_stream_change", 0.0),
        "tests": deltas,
        "control_identity": g.aperture is None,
    }
    reasons = []
    if fine["charge_tail"] > 1e-5:
        reasons.append("straight_reference_resolution")
    if "constrained_window" in deltas:
        d = deltas["constrained_window"]
        if (
            d["relative_change"] > job.settings.relative_change
            or d["fraction_change"] > job.settings.fraction_change
        ):
            reasons.append("uniform_window_sensitivity")
    metrics = {
        "quantity": "slot_excess_nh",
        "value_nh": fine["excess_nh"],
        "straight_nh_per_mm": fine["straight_nh_per_mm"],
        "aperture_path": None,
        "negative_fraction": fine["negative_fraction"],
        "positive_fraction": fine["positive_fraction"],
        "sensitivity": _sensitivity(job, fine["excess_nh"]),
    }
    if g.aperture:
        low = g.aperture.offset_mm - g.aperture.across_mm / 2
        high = g.aperture.offset_mm + g.aperture.across_mm / 2
        metrics["aperture_path"] = {
            "negative_exit_mm": low,
            "positive_exit_mm": high,
            "negative_neck_mm": g.negative_mm + low,
            "positive_neck_mm": g.positive_mm - high,
            "equivalent_straight_length_mm": fine["excess_nh"] / fine["straight_nh_per_mm"],
        }
    return metrics, observed, checks, reasons, fine.get("field")


def _fractions(raw):
    # Snap only roundoff at 0 or 1, never repair an invalid physical solution.
    if min(raw.values()) < -1e-12 or max(raw.values()) > 1 + 1e-12 or abs(sum(raw.values()) - 1) > 1e-10:
        raise ArithmeticError("Return-current split fails conservation or sign check")
    return {k: min(1.0, max(0.0, v)) for k, v in raw.items()}


def _via_trials(job, g, info, fields):
    n = job.settings.via_order
    key = g.model_dump_json()
    checks = {}
    reasons = []
    observed = {}
    alternate = None
    for ap in [False, True] if g.antipad_radius_mm else [False]:
        label = "aperture_source" if ap else "barrel_source"
        high = barrels.solve_level(g, n, fields=True) if fields and not ap else _via_level(key, n, ap)
        low = _via_level(key, n // 2, ap)
        delta = _difference(high, low, "section_nh", True)
        checks[label] = {
            **{
                k: high[k]
                for k in [
                    "order",
                    "residual",
                    "balance_abs",
                    "energy_work_relative",
                    "surface_relative",
                    "wrong_sign_peak",
                    "pair_exact_relative",
                ]
            },
            "coarser_basis": delta,
            "surface_limit": SURFACE_LIMIT,
        }
        if high["surface_relative"] > SURFACE_LIMIT or high["wrong_sign_peak"] > 1e-5:
            reasons.append(label + "_surface")
        if (high["pair_exact_relative"] or 0) > 1e-5:
            reasons.append(label + "_pair_reference")
        fractions = _fractions(high["return_fractions"])
        if not ap:
            fine = high
            primary = fractions
            observed = delta.copy()
        else:
            for name in ("relative_change", "fraction_change"):
                observed[name] = max(observed[name], delta[name])
            alternate = {
                "value_nh": high["section_nh"],
                "return_fractions": fractions,
                "observed_change_nh": delta["change_nh"],
            }
    metrics = {
        "quantity": "via_section_nh",
        "value_nh": fine["section_nh"],
        "section_nh_per_mm": fine["section_nh_per_mm"],
        "return_fractions": primary,
        "return_distances_mm": {
            b.id: hypot(g.signal.x_mm - b.x_mm, g.signal.y_mm - b.y_mm) for b in g.returns
        },
        "alternative_aperture_source": alternate,
        "sensitivity": _sensitivity(job, fine["section_nh"]),
    }
    return metrics, observed, checks, reasons, fine.get("field")


def _evaluate_fixed(job, g, info, *, fields=False):
    is_slot = isinstance(g, Slot)
    xy = info.get("trace_centre_mm") if is_slot else [g.signal.x_mm, g.signal.y_mm]
    problem = (slot if is_slot else barrels).screen(g)
    if problem:
        return failure(UnsupportedBoard(problem, "Outside the supported local geometry", xy))
    if is_slot:
        if (
            g.aperture
            and info.get("uniform_half_window_mm", float("inf"))
            < g.aperture.along_mm / 2 + 2 * g.height_mm
        ):
            return failure(
                UnsupportedBoard(
                    "nearby_step",
                    "Need at least two dielectric gaps of uniform line past the opening",
                    xy,
                )
            )
        span = max(
            g.negative_mm + g.positive_mm, g.height_mm, g.aperture.along_mm if g.aperture else 0.0
        )
    else:
        span = barrels.span_mm(g)
    length = float(span * 1e-3 * job.test_frequency_hz * sqrt(job.er) / c)
    base = {"span_mm": float(span), "electrical_length": length, "electrical_limit": SIZE_LIMIT}
    if length > SIZE_LIMIT:
        return failure(
            UnsupportedBoard(
                "electrically_large",
                "Local dimension exceeds 0.05 wavelength in the declared dielectric",
                xy,
            ),
            base,
        )
    try:
        metrics, observed, checks, reasons, field = (_slot_trials if is_slot else _via_trials)(
            job, g, info, fields
        )
    except (ArithmeticError, np.linalg.LinAlgError) as exc:
        return failure(exc, base, xy)
    if observed["relative_change"] > job.settings.relative_change:
        reasons.append("inductance_change")
    if observed["fraction_change"] > job.settings.fraction_change:
        reasons.append("current_split_change")
    quality = {
        **base,
        "observed_change_nh": observed["change_nh"],
        "max_relative_change": observed["relative_change"],
        "max_fraction_change": observed["fraction_change"],
        "checks": checks,
    }
    if reasons:
        out = failure(
            UnsupportedBoard(reasons[0], "Local numerical or isolation checks failed", xy), quality
        )
        out["quality"]["reasons"] = reasons
        return out
    return {
        "status": "ok",
        "metrics": metrics,
        "quality": {"passed": True, "reasons": [], **quality},
        "fields": field,
    }


def _orders(job, geometry):
    if isinstance(geometry, Slot):
        n = job.settings.slot_order
        return "slot_order", n, min(2 * n, 32)
    return "via_order", job.settings.via_order, 24


def evaluate(job, g, info, *, fields=False):
    """Retry only failed resolution checks. Preserve the first attempt in the final report."""
    result = _evaluate_fixed(job, g, info, fields=fields)
    if not job.settings.refine_on_failure or result["status"] == "ok":
        return result
    q = result["quality"]
    key, initial, final = _orders(job, g)
    if final <= initial or not set(q["reasons"]).issubset(REFINABLE):
        return result
    settings = job.settings.model_copy(update={key: final})
    refined = _evaluate_fixed(job.model_copy(update={"settings": settings}), g, info, fields=fields)
    refined["quality"]["refinement"] = {
        "initial_order": initial,
        "final_order": final,
        "initial_reasons": q["reasons"],
        "initial_max_relative_change": q["diagnostics"]["max_relative_change"],
        "initial_max_fraction_change": q["diagnostics"]["max_fraction_change"],
    }
    return refined


def exclusions(job):
    common = [
        "loss_and_internal_inductance",
        "measured_hardware",
        "complete_channel_S_parameters",
        "active_devices",
    ]
    if job.geometry.kind.startswith("slot"):
        return common + [
            "copper_thickness",
            "trace_end_and_step_fields",
            "arbitrary_slots",
            "radiation_and_dispersion",
        ]
    return common + [
        "end_fringe_and_plane_entry",
        "pads_stubs_and_antipads_as_3D_objects",
        "capacitance",
        "external_launches",
    ]


def _solve(job, base_dir, fields, code):
    g = None
    info = {"type": "explicit"}
    try:
        g, info = resolve(job, base_dir)
        data = evaluate(job, g, info, fields=fields)
    except UnsupportedBoard as exc:
        info = {"type": "kicad", "board_sha256": exc.board_sha256}
        data = failure(exc)
    spec = job.model_dump()
    report = finalize(
        {
            "name": job.name,
            "specification": spec,
            "geometry": info,
            "resolved": g.model_dump() if g else None,
            "exclusions": exclusions(job),
            **data,
        },
        spec,
        "result",
        code,
    )
    CONTRACT.validate_python(report)
    return report


def solve(task: LoopJob | dict, *, base_dir: Path | str = ".", fields=False):
    job = LoopJob.model_validate(task)
    return _solve(job, base_dir, fields, loop_code_hash())


def _require(test, label):
    if not test:
        raise ValueError("Inconsistent local result: " + label)


def _near(a, b):
    return isclose(a, b, abs_tol=1e-11, rel_tol=1e-10)


def _verify_slot(g, metric, field):
    path, neg, pos = metric.aperture_path, metric.negative_fraction, metric.positive_fraction
    _require(metric.straight_nh_per_mm > 0, "straight-line baseline")
    if not g.aperture:
        _require(
            metric.value_nh == 0 and neg is None and pos is None and path is None and field is None,
            "unbroken-plane identity",
        )
        return
    _require(
        metric.value_nh > 0
        and neg is not None
        and pos is not None
        and _near(neg + pos, 1)
        and path is not None,
        "return fractions",
    )
    lo = g.aperture.offset_mm - g.aperture.across_mm / 2
    hi = g.aperture.offset_mm + g.aperture.across_mm / 2
    _require(
        _near(path.negative_exit_mm, lo)
        and _near(path.positive_exit_mm, hi)
        and _near(path.negative_neck_mm, g.negative_mm + lo)
        and _near(path.positive_neck_mm, g.positive_mm - hi)
        and _near(path.equivalent_straight_length_mm * metric.straight_nh_per_mm, metric.value_nh),
        "opening coordinates or equivalent length",
    )
    if field is None:
        return
    f = Streams.model_validate(field)
    x, y = np.array(f.x_mm), np.array(f.y_mm)
    s = np.asarray(f.return_cumulative)
    c0 = np.asarray(f.baseline_return_cumulative)
    u = np.asarray(f.signal_stream_change)
    _require(
        len(x) > 1
        and len(y) > 2
        and s.shape == u.shape == (len(x), len(y))
        and len(c0) == len(y)
        and np.all(np.diff(x) > 0)
        and np.all(np.diff(y) > 0)
        and _near(x[0], 0.0)
        and _near(y[0], -g.negative_mm)
        and _near(y[-1], g.positive_mm),
        "stream grid",
    )
    tol = 1e-8 * g.height_mm
    interior = (x[:, None] <= g.aperture.along_mm / 2 + tol) & (
        (y[None, :] >= lo - tol) & (y[None, :] <= hi + tol)
    )
    _require(
        interior.any()
        and np.max(abs(s[interior] - neg)) < 1e-9
        and np.max(abs(s[:, 0])) < 1e-10
        and np.max(abs(s[:, -1] - 1)) < 1e-10
        and np.max(abs(s[-1] - c0)) < 1e-10
        and np.max(abs(u[-1])) < 1e-10
        and np.max(abs(u[:, abs(y) >= g.width_mm / 2])) < 1e-10,
        "stream constraints",
    )


def _verify_via(g, metric, field):
    split, alt = metric.return_fractions, metric.alternative_aperture_source
    ids = {w.id for w in g.returns}
    _require(
        metric.value_nh > 0
        and _near(metric.section_nh_per_mm * g.height_mm, metric.value_nh)
        and ids == set(split) == set(metric.return_distances_mm)
        and _near(sum(split.values()), 1)
        and (alt is None) == (g.antipad_radius_mm is None),
        "via section, source or return fractions",
    )
    if alt is not None:
        _require(
            alt.value_nh > 0
            and set(alt.return_fractions) == ids
            and _near(sum(alt.return_fractions.values()), 1),
            "aperture return fractions",
        )
    for w in g.returns:
        d = hypot(w.x_mm - g.signal.x_mm, w.y_mm - g.signal.y_mm)
        _require(_near(metric.return_distances_mm[w.id], d), "barrel coordinates")
    if len(ids) == 1:
        for source, ap in [(metric, False), (alt, True)]:
            if source is not None:
                ref = barrels.pair_exact_nh(g, ap)
                _require(abs(source.value_nh / ref - 1) <= 1e-5, "bipolar reference")
    if field is None:
        return
    f = Currents.model_validate(field)
    angles = np.asarray(f.angle_deg)
    density = f.signed_current_per_rad
    _require(
        len(angles) >= 2
        and set(density) == ids | {g.signal.id}
        and np.allclose(np.diff(np.r_[angles, angles[0] + 360]), 360 / len(angles), atol=1e-9),
        "barrel field sampling",
    )
    for k, j in density.items():
        target = 1.0 if k == g.signal.id else -split[k]
        _require(len(j) == len(angles) and _near(2 * pi * np.mean(j), target), "barrel current integral")


def verify_physics(job, g, side):
    """Cross-check algebraic invariants without rerunning the field solve."""
    q = Passed.model_validate(side["quality"])
    is_slot = isinstance(g, Slot)
    _, order, target = _orders(job, g)
    if q.refinement:
        history = q.refinement
        _require(
            job.settings.refine_on_failure
            and history.initial_order == order
            and history.final_order == target > order
            and set(history.initial_reasons).issubset(REFINABLE),
            "refinement history",
        )
        order = target
    actual = q.checks if is_slot else q.checks.get("barrel_source", {})
    _require(actual.get("order") == order, "solver order")
    _require(not (slot if is_slot else barrels).screen(g), "geometry coverage")
    if is_slot:
        span = max(g.negative_mm + g.positive_mm, g.height_mm, g.aperture.along_mm if g.aperture else 0)
        metric = SlotMetrics.model_validate(side["metrics"])
        _verify_slot(g, metric, side["fields"])
    else:
        span = barrels.span_mm(g)
        metric = ViaMetrics.model_validate(side["metrics"])
        _verify_via(g, metric, side["fields"])
    _require(
        _near(span, q.span_mm)
        and _near(q.electrical_length, span * 1e-3 * job.test_frequency_hz * sqrt(job.er) / c)
        and q.electrical_length <= q.electrical_limit == SIZE_LIMIT
        and q.max_relative_change <= job.settings.relative_change
        and q.max_fraction_change <= job.settings.fraction_change,
        "electrical size or quality gate",
    )
    expected = _sensitivity(job, metric.value_nh)
    _require(
        _near(metric.sensitivity.reactance_ohm, expected["reactance_ohm"])
        and _near(metric.sensitivity.reflection_abs, expected["reflection_abs"]),
        "series sensitivity",
    )


def verify_result(result, *, accepted=True):
    """Check shape, task identity, unmodified body and physical invariants."""
    parsed = CONTRACT.validate_python(result)
    meta = result["provenance"]
    if digest({k: v for k, v in result.items() if k != "result_sha256"}) != result["result_sha256"]:
        raise ValueError("Local result hash mismatch")
    if (
        meta["input_sha256"] != digest(result["specification"])
        or result["name"] != result["specification"]["name"]
    ):
        raise ValueError("Local task mismatch")
    if accepted and result["status"] != "ok":
        raise ValueError("Accepted local result required")
    job = parsed.specification
    _require(result["exclusions"] == exclusions(job), "scope")
    if result["status"] == "ok":
        if isinstance(job.geometry, (Slot, Via)):
            _require(
                job.geometry == parsed.resolved and result["geometry"] == {"type": "explicit"},
                "explicit geometry",
            )
        else:
            info = result["geometry"]
            _require(
                info.get("type") == "kicad"
                and info.get("net") == job.geometry.net
                and info.get("reference_net") == job.geometry.reference_net
                and job.geometry.kind == parsed.resolved.kind + "_board",
                "board identity",
            )
            TypeAdapter(HASH).validate_python(info.get("board_sha256"))
            if isinstance(parsed.resolved, Via):
                layers = info.get("layers")
                stack = info.get("stackup", {})
                gaps = stack.get("gaps", [])
                count = len(stack.get("copper_mm", {}))
                idx = info.get("gap_index")
                _require(
                    type(idx) is int and 0 < idx < count - 2 and len(gaps) == count - 1,
                    "selected internal gap",
                )
                _require(
                    layers == [f"In{idx}.Cu", f"In{idx + 1}.Cu"]
                    and (
                        layers == job.geometry.reference_layers
                        or (count == 4 and job.geometry.reference_layers is None)
                    ),
                    "selected reference layers",
                )
                _require(
                    _near(gaps[idx]["height_mm"], parsed.resolved.height_mm)
                    and abs(gaps[idx]["er"] - job.er) <= 1e-8,
                    "selected dielectric",
                )
        verify_physics(job, parsed.resolved, result)
    return copy.deepcopy(result)
