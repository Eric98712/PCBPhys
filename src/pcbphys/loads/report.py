"""Machine-readable reports. A refused result has no top-level metrics."""

from __future__ import annotations

from typing import Annotated, Literal

from pydantic import Field, TypeAdapter

from ..schema import Name, SolverRecord, Spec
from ..si.schema import Resistance, Stackup, Sweep
from .schema import C, LoadCase

Hash = Annotated[str, Field(pattern="^[a-f0-9]{64}$")]
Nonnegative = Annotated[float, Field(ge=0)]
Two = Annotated[list[float], Field(min_length=2, max_length=2)]


class Design(Spec):
    name: Name
    status: Literal["ok", "abstain"]
    reasons: list[str]
    coordinates_mm: Two | None
    affected_reference: str | None
    line_lengths_mm: Two | None
    port_geometry: Annotated[list[float], Field(min_length=5, max_length=5)] | None
    context: dict
    resolved_stackup: Stackup | None
    input_sha256: Hash
    board_sha256: Hash | None
    solver_sha256: Hash
    result_sha256: Hash


class Point(Spec):
    peak_v_per_v: Nonnegative
    frequency_hz: Nonnegative
    transfer_ri: Two


class CapacitorPoint(Point):
    c_pf: C


class LoadPoint(Point):
    reflection_ri: Two


class MaximumRC(Spec):
    worst: CapacitorPoint
    endpoints: Annotated[list[CapacitorPoint], Field(min_length=1, max_length=2)]


class MaximumDisk(Spec):
    worst: LoadPoint
    matched_receiver: LoadPoint


class Numerical(Spec):
    max_fixed_condition_inf: Nonnegative
    max_fixed_residual: Nonnegative
    closure_margin_lower: Nonnegative
    mesh_v_per_v: Nonnegative
    extent_v_per_v: Nonnegative
    midpoint_worst_increase_v_per_v: Nonnegative
    sensitivity_v_per_v: Nonnegative


class Passed(Spec):
    passed: Literal[True]
    reasons: Annotated[list[str], Field(max_length=0)]
    diagnostics: Numerical


class Failed(Spec):
    passed: Literal[False]
    reasons: Annotated[list[str], Field(min_length=1)]
    diagnostics: dict


class Envelope(SolverRecord):
    hardware_validation: Literal["not_established"]
    code_sha256: Hash
    conditions: LoadCase
    scope: str
    result_sha256: Hash


class One(Envelope):
    format: Literal["pcbphys.loads.result/1"]
    design: Design
    reference_ohm: Resistance
    sweep: Sweep


class Accepted(One):
    status: Literal["ok"]
    quality: Passed
    metrics: MaximumRC | MaximumDisk


class Abstained(One):
    status: Literal["abstain"]
    quality: Failed
    metrics: None


class Direction(Spec):
    direction: Literal["lower", "higher"]
    delta_window_v_per_v: Two


class Witness(Direction):
    c_pf: C
    baseline: CapacitorPoint
    candidate: CapacitorPoint
    delta_v_per_v: float


class Coverage(Spec):
    checked_intervals: int
    budget: int
    resolved_intervals: int
    unresolved_intervals: Literal[0]
    witnesses: Annotated[list[Witness], Field(min_length=1, max_length=1)]


class Complete(Spec):
    passed: Literal[True]
    reasons: Annotated[list[str], Field(max_length=0)]
    diagnostics: Coverage


class Pair(Envelope):
    format: Literal["pcbphys.loads.comparison/1"]
    fixed_conditions: dict
    candidate_conditions: dict
    baseline_design: Design
    candidate_design: Design


class Decided(Pair):
    status: Literal["ok"]
    baseline: Accepted
    candidate: Accepted
    quality: Complete
    metrics: Direction


class Unresolved(Pair):
    status: Literal["abstain"]
    baseline: Accepted | Abstained | None
    candidate: Accepted | Abstained | None
    quality: Failed
    metrics: None


class Multiplier(Spec):
    unresolved_points: int
    upper_factor: Nonnegative | None
    critical_frequency_hz: Nonnegative | None
    nominal_factor: Nonnegative | None


class PassiveChecks(Spec):
    positive_points_including_midpoints: int
    dc_tie: bool
    short_allowed: bool
    candidate_over_baseline: Multiplier
    baseline_over_candidate: Multiplier


class Dominance(Spec):
    direction: Literal["never_higher", "never_lower"]
    smaller_over_larger_max: float = Field(ge=0, lt=1)
    critical_frequency_hz: float = Field(gt=0)


class Pointwise(Spec):
    passed: Literal[True]
    reasons: Annotated[list[str], Field(max_length=0)]
    diagnostics: PassiveChecks


class Dominated(Pair):
    status: Literal["ok"]
    baseline: Accepted
    candidate: Accepted
    quality: Pointwise
    metrics: Dominance


RESULT = TypeAdapter(Accepted | Abstained | Decided | Dominated | Unresolved)
