"""Evaluate timing uncertainty on the loaded, passive victim waveform.

Piecewise-linear extrema include both endpoints and all interior knots. The
numerical screen measures changes under alternate discretizations. It cannot
bound physical model error or replace a switched ADC input model.
"""

from __future__ import annotations

from typing import Literal, Self

import numpy as np
from pydantic import Field, model_validator

from ..core import current
from ..schema import Name, Positive, Spec
from ..si.analysis import Model
from ..si.board import UnsupportedBoard
from ..si.time import time_grid, waveforms


class Window(Spec):
    id: Name
    port: Literal["near", "far"]
    start_ps: float = Field(ge=-1e9, le=1e9, description="Time relative to the incident 50% crossing")
    stop_ps: float = Field(ge=-1e9, le=1e9, description="Inclusive. Use start_ps for a single instant")
    limit_v: Positive | None = Field(
        default=None,
        description="Optional absolute voltage budget for the worst instant in the interval",
    )

    @model_validator(mode="after")
    def interval(self) -> Self:
        if self.stop_ps < self.start_ps:
            raise ValueError("Sampling window stop precedes start")
        if 0 < self.stop_ps - self.start_ps < 1e-6:
            raise ValueError("Use equal endpoints for a single instant or at least 1e-6 ps of width")
        return self


class Changes(Spec):
    mesh_v: float = Field(ge=0)
    extent_v: float = Field(ge=0)
    decimation_v: float = Field(ge=0)
    period_v: float = Field(ge=0)


class Reading(Window):
    min_v: float
    max_v: float
    uniform_mean_v: float
    worst_at_ps: float
    worst_signed_v: float
    worst_abs_v: float = Field(ge=0)
    sign_over_window: Literal["positive", "negative", "unresolved"]
    changes: Changes
    observed_change_v: float = Field(ge=0)
    worst_case_budget: Literal["within", "exceeded", "uncertain", "not_requested"]


class Sampling(Spec):
    zero: Literal["incident_50_percent"]
    model: Literal["passive_parallel_rc_piecewise_linear"]
    dt_ps: Positive
    readings: list[Reading] = Field(min_length=1, max_length=32)


def clip(t, w):
    """Use the closed interval on the actual time axis. Never clamp to the record."""
    a, b = w.start_ps, w.stop_ps
    if a < t[0] or b > t[-1]:
        raise UnsupportedBoard(
            "sampling_window_outside_record",
            f"Requested interval is outside the available record [{t[0]:g}, {t[-1]:g}] ps",
        )
    if a == b:
        return np.array([a], dtype=float)
    lo, hi = np.searchsorted(t, a, side="right"), np.searchsorted(t, b, side="left")
    return np.r_[a, t[lo:hi], b]


def values(ts, v):
    if not (v.shape == ts.shape and ts.size and np.all(np.isfinite(v))):
        raise ArithmeticError("Invalid sampled voltage")
    idx = int(np.argmax(np.abs(v)))
    mean = v[0] if len(ts) == 1 else np.trapezoid(v, ts) / (ts[-1] - ts[0])
    return {
        "min_v": float(np.min(v)),
        "max_v": float(np.max(v)),
        "uniform_mean_v": float(mean),
        "worst_at_ps": float(ts[idx]),
        "worst_signed_v": float(v[idx]),
        "worst_abs_v": float(abs(v[idx])),
    }


def budget(value, observed, limit):
    if limit is None:
        return "not_requested"
    if value + observed <= limit:
        return "within"
    if value - observed > limit:
        return "exceeded"
    return "uncertain"


def read_window(t, wave, mesh, extent, period, window):
    if (core := current()) is not None:
        return core.signal.read_window(t, wave, mesh, extent, period, window)
    knots = clip(t, window)
    main = np.interp(knots, t, wave)
    stats = values(knots, main)

    def change(x, y):
        return float(np.max(abs(np.interp(knots, x, y) - main)))

    # Keep the same endpoints in both phases. Each coarser knot is also a fine knot.
    sampled = np.arange(len(t))
    choices = [np.unique(np.r_[0, sampled[k::2], len(t) - 1]) for k in (0, 1)]
    changes = {
        "mesh_v": change(t, mesh),
        "extent_v": change(t, extent),
        "decimation_v": max(change(t[ix], wave[ix]) for ix in choices),
        "period_v": float(period),
    }
    observed = sum(changes.values())
    sign = "unresolved"
    if stats["min_v"] > observed:
        sign = "positive"
    if stats["max_v"] < -observed:
        sign = "negative"
    return {
        **window.model_dump(),
        **stats,
        "sign_over_window": sign,
        "changes": changes,
        "observed_change_v": observed,
        "worst_case_budget": budget(stats["worst_abs_v"], observed, window.limit_v),
    }


def traces(model: Model, quality, signals=None):
    """Three line solutions on a common time base, V per specified incident step."""
    if not quality["passed"] or model.job.victim is None:
        raise ValueError("Sampling needs an accepted loaded SI analysis")
    edge = model.job.edge
    grid = time_grid(edge, float(model.delays.max()))
    if signals is None:
        signals = [
            waveforms(lines, model.job, grid, check_wrap=False, lane=lane)[0][-2:] * edge.incident_v
            for lines, lane in zip(
                (model.lines, model.coarse, model.small_domain),
                ("step", "step_mesh", "step_extent"),
                strict=True,
            )
        ]
    if len(signals) != 3 or any(v.shape != (2, len(grid.times_ps)) for v in signals):
        raise ArithmeticError("Incomplete time-domain sensitivity variants")
    period = quality["time"]["wrap_change_abs"] * edge.incident_v
    return grid.times_ps, signals, period


def observe(capture, windows: list[Window]):
    """Query a previously screened waveform without re-solving it."""
    (t, signals, period), limit, step = capture
    if limit is not None and any(w.stop_ps > limit for w in windows):
        raise UnsupportedBoard(
            "sampling_window_outside_record",
            f"Requested interval extends beyond the declared post-trigger window ({limit:g} ps)",
        )
    readings = []
    for w in windows:
        port = int(w.port == "far")
        readings.append(read_window(t, *(v[port] for v in signals), period, w))
    report = {
        "zero": "incident_50_percent",
        "model": "passive_parallel_rc_piecewise_linear",
        "dt_ps": step,
        "readings": readings,
    }
    Sampling.model_validate(report)
    return report
