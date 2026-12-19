"""Public feedback contract. A rejected route has no per-section scores."""

from __future__ import annotations

from typing import Annotated, Literal

from pydantic import Field, TypeAdapter

from ..schema import Name, Point, SolverRecord, Spec
from ..si.schema import Stackup
from .schema import Coating, CouplingTask, Piece, Widths

Digest = Annotated[str, Field(pattern="^[0-9a-f]{64}$")]
ComplexPair = Annotated[list[float], Field(min_length=2, max_length=2, description="[real, imaginary]")]
Scope = Literal["intrinsic_quasi_static", "lossless_four_port"]


class Peak(Spec):
    frequency_hz: float
    peak_abs: float
    response_ri: ComplexPair
    sensitivity_abs: float
    projection_resolved: bool


class IntrinsicSensitivity(Spec):
    """Sum of absolute mesh and domain changes, in each quantity's own units."""

    integrated_cm_pf: float = Field(ge=0)
    integrated_lm_nh: float = Field(ge=0)
    max_k_c: float = Field(ge=0)
    max_k_l: float = Field(ge=0)


class IntervalSensitivity(Spec):
    cm_pf_per_m: float = Field(ge=0)
    lm_nh_per_m: float = Field(ge=0)
    k_c: float = Field(ge=0)
    k_l: float = Field(ge=0)


class Metrics(Spec):
    line_lengths_mm: Point
    coupled_length_mm: float
    integrated_cm_pf: float
    integrated_lm_nh: float
    max_k_c: float
    max_k_l: float
    sensitivity_abs: IntrinsicSensitivity
    next: Peak | None
    fext: Peak | None


class Contribution(Spec):
    electric_ri: ComplexPair
    magnetic_ri: ComplexPair
    projection: float | None


class Source(Spec):
    line: Literal[1, 2]
    start_mm: Point
    end_mm: Point
    uuid: str | None


class Interval(Spec):
    index: int = Field(ge=0)
    offsets_mm: Point
    length_mm: float
    widths_mm: Widths
    gap_mm: float
    sources: list[Source]
    cm_pf_per_m: float
    lm_nh_per_m: float
    k_c: float
    k_l: float
    sensitivity_abs: IntervalSensitivity
    next: Contribution | None
    fext: Contribution | None


class Checks(Spec):
    passed: bool
    reasons: list[Name]
    detail: str | None
    coordinates_mm: Point | None
    section_index: int | None
    diagnostics: dict[str, float]


class Context(Spec):
    type: Literal["kicad", "explicit"]
    coating: Coating | None
    net_names: list[Name] | None
    signal_layer: Name | None
    reference_layers: list[Name] | None
    reference_net: Name | None
    affected_reference: Name | None


class Feedback(Spec):
    family: Literal["coupling"]
    scope: Scope
    context: Context
    reference_ohm: float | None
    port_order: list[Name] | None
    warnings: list[str]


class GoodChecks(Checks):
    passed: Literal[True]
    reasons: list[Name] = Field(max_length=0)


class BadChecks(Checks):
    passed: Literal[False]
    reasons: list[Name] = Field(min_length=1)


class Success(Feedback):
    status: Literal["ok"]
    metrics: Metrics
    intervals: list[Interval] = Field(min_length=1, max_length=128)
    quality: GoodChecks


class Refusal(Feedback):
    status: Literal["abstain"]
    metrics: None
    intervals: list[Interval] = Field(max_length=0)
    quality: BadChecks


class Provenance(SolverRecord):
    version: Name
    python: Name
    numpy: Name
    scipy: Name
    shapely: Name
    code_sha256: Digest
    input_sha256: Digest
    board_sha256: Digest | None


class Header(Spec):
    format: Literal["pcbphys.coupling.result/1"]
    hardware_validation: Literal["not_established"]
    specification: CouplingTask
    provenance: Provenance
    result_sha256: Digest


Matrix = Annotated[list[Point], Field(min_length=2, max_length=2)]
Vector4 = Annotated[list[float], Field(min_length=4, max_length=4)]
M4 = Annotated[list[Vector4], Field(min_length=4, max_length=4)]


class Spectrum(Spec):
    frequency_hz: list[float]
    s_real: list[M4]
    s_imag: list[M4]


class SectionRecord(Spec):
    index: int
    geometry: Piece
    sources: list[Source]
    c_f_m: Matrix
    c0_f_m: Matrix
    l_h_m: Matrix
    field_residual: float


class Accepted(Header, Success):
    resolved_stackup: Stackup
    sections: list[SectionRecord] = Field(min_length=1, max_length=128)
    sweep: Spectrum | None


class Rejected(Header, Refusal):
    resolved_stackup: Stackup | None
    sections: list[SectionRecord] = Field(max_length=0)
    sweep: None


RESULT = TypeAdapter(Accepted | Rejected)
