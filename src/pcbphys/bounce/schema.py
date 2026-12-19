"""A reduced, passive ground-return multiport and explicitly timed current edges."""

from __future__ import annotations

from typing import Annotated, Literal, Self

import numpy as np
from pydantic import Field, model_validator

from ..physics.common import Record
from ..schema import Name, Spec

Coordinate = Annotated[float, Field(ge=-1e5, le=1e5)]
XY = Annotated[list[Coordinate], Field(min_length=2, max_length=2)]
Entry = Annotated[float, Field(ge=-1e9, le=1e9)]
Row = Annotated[list[Entry], Field(min_length=1, max_length=32)]
Matrix = Annotated[list[Row], Field(min_length=1, max_length=32)]
Time = Annotated[float, Field(ge=0, le=1e12)]


class Sample(Spec):
    time_ns: Time
    current_a: float = Field(ge=-1e5, le=1e5)


class Waveform(Spec):
    interpolation: Literal["linear", "smoothstep"]
    points: list[Sample] = Field(min_length=2, max_length=4097)

    @model_validator(mode="after")
    def order(self) -> Self:
        if self.points[0].time_ns != 0 or np.any(np.diff([p.time_ns for p in self.points]) < 1e-6):
            raise ValueError("Supply strictly increasing samples starting at 0, spaced by at least 1 fs")
        return self


class Port(Spec):
    id: Name
    at_mm: XY
    layer: Name
    limit_mv: float = Field(gt=0, le=1e9)
    drive: Waveform | None = Field(
        description="Positive current enters the local ground. Null for a quiet port."
    )


class ReturnModel(Spec):
    reference: Name
    source: Name
    r_mohm: Matrix
    l_nh: Matrix
    min_transition_ns: float = Field(
        ge=1e-6,
        le=1e12,
        description="Shortest full-scale current transition supported by the supplied lumped model",
    )


class BounceTask(Spec):
    format: Literal["pcbphys.bounce/1"]
    name: Name
    network: ReturnModel
    ports: list[Port] = Field(min_length=1, max_length=32)
    include_waveform: bool = False

    @model_validator(mode="after")
    def consistent(self) -> Self:
        ids = {p.id for p in self.ports}
        if len(ids) != len(self.ports) or self.network.reference in ids:
            raise ValueError("Local ground ports and the reference must have distinct names")
        pulses = [p.drive.points for p in self.ports if p.drive]
        if not pulses or len({pts[-1].time_ns for pts in pulses}) != 1:
            raise ValueError("Require at least one drive and a common simulation horizon")
        knots = sorted({p.time_ns for ps in pulses for p in ps})
        if len(knots) > 4097 or np.any(np.diff(knots) < 1e-6):
            raise ValueError("At most 4096 merged intervals with at least 1 fs between knots")
        n = len(self.ports)
        for matrix in (self.network.r_mohm, self.network.l_nh):
            if len(matrix) != n or any(len(row) != n for row in matrix):
                raise ValueError("Matrix axes must both follow ports in input order")
            a = np.array(matrix)
            if not np.array_equal(a, a.T) or np.any(a.diagonal() < 0):
                raise ValueError("R and L must be reciprocal with nonnegative diagonals")
            if np.linalg.eigvalsh(a)[0] < -1e-12 * a.diagonal().max():
                raise ValueError("R and L must be passive (positive semidefinite)")
        return self


class Event(Spec):
    time_ns: Time
    side: Literal["left", "right", "interior"]
    mv: float


class Contribution(Spec):
    drive: Name
    current_a: float
    slope_a_per_ns: float
    resistive_mv: float
    inductive_mv: float


class Probe(Spec):
    id: Name
    at_mm: XY
    layer: Name
    minimum: Event
    maximum: Event
    worst: Event
    limit_mv: float
    margin_mv: float
    contributions: list[Contribution]
    reference_current_a: float


class Marker(Spec):
    kind: Literal["ground_bounce"]
    port: Name
    at_mm: XY
    layer: Name
    event: Event
    limit_mv: float


class Trace(Spec):
    knots_ns: list[float]
    ports: list[Name]
    voltage_mv: list[list[list[float]]]
    basis: Literal["ascending powers of u=(t-t0)/(t1-t0)"]


class Quality(Spec):
    passed: bool
    reasons: list[str]
    intervals: int
    max_contribution_error_mv: float
    energy_balance_relative: float
    resistive_loss_nj: float
    stored_change_nj: float


class BounceResult(Record):
    format: Literal["pcbphys.bounce.result/1"]
    verdict: Literal["pass", "fail", "abstain"]
    reference: Name
    model_source: Name
    quality: Quality
    probes: list[Probe]
    markers: list[Marker]
    waveform: Trace | None
