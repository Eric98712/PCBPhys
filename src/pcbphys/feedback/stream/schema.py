"""Geometry is the only input that may vary within one resident comparison."""

from __future__ import annotations

from typing import Annotated, Literal

from pydantic import Field, TypeAdapter

from ...coupling.schema import Coating, Piece
from ...loads.report import Direction, Dominance, Hash, Witness
from ...loads.schema import LoadCase
from ...schema import Name, Point, SolverRecord, Spec
from ...si.schema import Resistance, Sweep


class Explicit(Spec):
    id: Name
    sections: Annotated[list[Piece], Field(min_length=1, max_length=128)]


class Board(Spec):
    id: Name
    board: Annotated[Name, Field(pattern=r"^[^/\\:\x00]+\.kicad_pcb$")]


REQUEST = TypeAdapter(Explicit | Board)


class Reading(Spec):
    value: float
    sensitivity_abs: float = Field(ge=0)
    frequency_hz: float | None


class Layout(Spec):
    board_sha256: Hash | None
    input_sha256: Hash
    coordinates_mm: Point | None
    affected_reference: str | None
    reasons: list[Name]
    readout: Reading | None
    load_sensitivity_v_per_v: float | None = Field(ge=0)


class Change(Spec):
    direction: Literal["higher", "lower", "indeterminate"]
    delta: float
    combined_sensitivity_abs: float = Field(ge=0)


class Scenario(Spec):
    coating: Coating | None
    baseline: Layout
    candidate: Layout | None
    reasons: list[Name]
    change: Change | Direction | Dominance | None
    witnesses: list[Witness]


class Span(Spec):
    direction: Literal["lower", "higher"]
    delta_min: float
    delta_max: float


class Factor(Spec):
    direction: Literal["never_higher", "never_lower"]
    smaller_over_larger_max: float = Field(ge=0, lt=1)


class Body(SolverRecord):
    format: Literal["pcbphys.feedback.stream/1"]
    hardware_validation: Literal["not_established"]
    session_sha256: Hash
    code_sha256: Hash
    result_sha256: Hash
    candidate_input_sha256: Hash
    comparisons_sha256: list[Hash]
    resolution: int = Field(ge=8, le=32, multiple_of=2)
    metric: Literal[
        "integrated_cm_pf",
        "integrated_lm_nh",
        "max_k_c",
        "max_k_l",
        "next",
        "fext",
        "loaded_peak",
        "passive_transfer",
    ]
    units: Literal["1", "pF", "nH", "V/V"]
    reference_ohm: Resistance | None
    sweep: Sweep | None
    load: LoadCase | None
    scenarios: Annotated[list[Scenario], Field(min_length=1)]


class Verdict(Body):
    candidate_evaluated: Literal[True]
    comparisons_sha256: Annotated[list[Hash], Field(min_length=1)]
    reasons: Annotated[list[Name], Field(max_length=0)]
    metrics: Span | Direction | Factor


class Rejected(Body):
    candidate_evaluated: bool
    reasons: Annotated[list[Name], Field(min_length=1)]
    metrics: None


class Good(Spec):
    id: Name
    status: Literal["ok"]
    result: Verdict
    error: None


class Unresolved(Spec):
    id: Name
    status: Literal["abstain"]
    result: Rejected
    error: None


class Bad(Spec):
    id: Name | None
    status: Literal["invalid"]
    result: None
    error: Literal["invalid_request", "line_too_long", "invalid_geometry", "processing_error"]


RESPONSE = TypeAdapter(Annotated[Good | Unresolved | Bad, Field(discriminator="status")])
