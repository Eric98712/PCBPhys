"""Dimensioned, versioned contracts for a passive load interval."""

from __future__ import annotations

from typing import Annotated, Literal, Self

from pydantic import Field, model_validator

from ..schema import Name, Positive, SolverRecord, Spec
from ..si.schema import SiTask
from ..stream.sampling import Window

Hash = Annotated[str, Field(pattern="^[0-9a-f]{64}$")]
Magnitude = Annotated[float, Field(ge=0)]


class Request(Spec):
    format: Literal["pcbphys.caprange/1"]
    task: SiTask
    min_pf: float = Field(ge=0, le=1e6)
    max_pf: float = Field(ge=0, le=1e6)
    source: Name
    window: Window
    resolution_v: Positive = 1e-6
    max_intervals: int = Field(default=1024, ge=2, le=4096)

    @model_validator(mode="after")
    def check_interval(self) -> Self:
        if not self.task.victim or not self.task.edge:
            raise ValueError("Expected a passive victim and a transient edge")
        if not self.min_pf < self.max_pf:
            raise ValueError("Expected a positive width interval, use stream for a fixed load")
        if not self.min_pf <= self.task.victim.far.capacitance_pf <= self.max_pf:
            raise ValueError("The task nominal far capacitance must lie inside the range")
        return self


class Provenance(SolverRecord):
    version: Name
    code_sha256: Hash
    input_sha256: Hash
    board_sha256: Hash | None


class Point(Spec):
    pf: Magnitude
    peak_v: Magnitude
    observed_change_v: Magnitude
    peak_at_ps: float


class Interval(Spec):
    lo_pf: Magnitude
    hi_pf: Magnitude
    chord_change_v: Magnitude
    upper_v: Magnitude
    screened_upper_v: Magnitude
    time_screen: Magnitude


class Metrics(Spec):
    peak_lower_v: Magnitude
    peak_upper_v: Magnitude
    peak_witness_pf: Magnitude
    peak_at_ps: float
    screened_witness_pf: Magnitude
    screened_floor_v: Magnitude
    screened_ceiling_v: Magnitude
    worst_case_budget: Literal["within", "exceeded", "uncertain", "not_requested"]
    points: list[Point] = Field(min_length=2, max_length=4097)
    intervals: list[Interval] = Field(min_length=1, max_length=4096)


class Quality(Spec):
    passed: Literal[True]
    reasons: list[str] = Field(max_length=0)
    si_at_max_pf: dict
    determinant_floor: float = Field(ge=1e-7)
    peak_replay_change_v: Magnitude
    time_screen_max: Magnitude
    screen_limit: Positive
    dt_ps: Positive
    intervals: int = Field(ge=1, le=4096)


class Refusal(Spec):
    passed: Literal[False]
    reasons: list[str] = Field(min_length=1)
    detail: str
    coordinates_mm: list[float] | None


class Header(Spec):
    format: Literal["pcbphys.caprange.result/1"]
    scope: Literal["finite_fourier_grid_piecewise_linear_far_shunt_capacitance"]
    hardware_validation: Literal["not_established"]
    provenance: Provenance
    specification: Request
    result_sha256: Hash


class Accepted(Header):
    status: Literal["ok"]
    quality: Quality
    metrics: Metrics

    @model_validator(mode="after")
    def covered(self) -> Self:
        req, q, m = self.specification, self.quality, self.metrics
        best = max(m.points, key=lambda p: p.peak_v)
        worst = max(m.points, key=lambda p: p.peak_v - p.observed_change_v)
        limit = req.window.limit_v
        expected = "not_requested"
        if limit is not None:
            expected = (
                "within"
                if m.screened_ceiling_v <= limit
                else "exceeded"
                if m.screened_floor_v > limit
                else "uncertain"
            )
        if not (
            q.intervals == len(m.intervals) == len(m.points) - 1 <= req.max_intervals
            and max(r.time_screen for r in m.intervals) == q.time_screen_max <= q.screen_limit
            and q.screen_limit == req.task.settings.step_atol
            and q.si_at_max_pf.get("passed") is True
            and m.points[0].pf == req.min_pf
            and m.points[-1].pf == req.max_pf
            and m.peak_witness_pf == best.pf
            and m.peak_at_ps == best.peak_at_ps
            and m.screened_witness_pf == worst.pf
            and m.worst_case_budget == expected
            and m.peak_upper_v == max(r.upper_v for r in m.intervals)
            and m.screened_ceiling_v == max(r.screened_upper_v for r in m.intervals)
            and m.screened_floor_v <= m.peak_lower_v <= m.peak_upper_v <= m.screened_ceiling_v
            and m.peak_upper_v - m.peak_lower_v <= req.resolution_v
        ):
            raise ValueError("Incomplete interval search")
        for a, b, cell in zip(m.points[:-1], m.points[1:], m.intervals, strict=True):
            if not (
                a.pf == cell.lo_pf < cell.hi_pf == b.pf
                and max(a.peak_v, b.peak_v) + cell.chord_change_v
                == cell.upper_v
                <= cell.screened_upper_v
                and cell.time_screen <= q.screen_limit
            ):
                raise ValueError("Inconsistent load interval")
        return self


class Abstained(Header):
    status: Literal["abstain"]
    quality: Refusal
    metrics: None
