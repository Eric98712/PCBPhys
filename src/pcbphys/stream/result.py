"""Schema for a compact evaluation. Accepted, refused and malformed rows are disjoint."""

from __future__ import annotations

from typing import Annotated, Literal

from pydantic import Field, TypeAdapter

from ..coupling.report import Refusal as CouplingRefusal
from ..coupling.report import Success as CouplingSuccess
from ..loops.evaluate import HASH, Refinement, SlotMetrics, ViaMetrics
from ..loops.schema import Frequency, Slot, Via
from ..schema import Layer, Name, Point, Positive, SolverRecord, Spec
from ..si.schema import Broadband, Edge, Lossless, Segment, Stackup, Sweep, Victim
from ..transition import Marker, Metrics
from .sampling import Sampling, Window


class Provenance(SolverRecord):
    code_sha256: HASH
    input_sha256: HASH
    board_sha256: HASH | None
    local_check_hz: Frequency | None
    sampling_windows: list[Window] = Field(max_length=32)
    version: Name
    python: Name
    numpy: Name
    scipy: Name
    shapely: Name


class Quality(Spec):
    coordinates_mm: Point | None
    detail: str | None = None
    electrical_length: float | None = None
    electrical_limit: float | None = None
    span_mm: float | None = None
    observed_change_nh: float | None = None
    max_relative_change: float | None = None
    max_fraction_change: float | None = None
    refinement: Refinement | None = None
    mesh_relative_change: float | None = None
    extent_relative_change: float | None = None
    max_transverse_wavelength_fraction: float | None = None
    frequency_step_times_flight: float | None = None


class Accepted(Quality):
    passed: Literal[True]
    reasons: list[str] = Field(max_length=0)
    metric_changes: dict[str, float] | None = None


class Refusal(Spec):
    passed: Literal[False]
    reasons: list[Name] = Field(min_length=1)


class Rejected(Quality, Refusal):
    pass


class Base(Spec):
    format: Literal["pcbphys.stream.result/1"]
    hardware_validation: Literal["not_established"]


class Evaluated(Base):
    id: Name
    name: Name
    provenance: Provenance
    evaluation_sha256: HASH
    warnings: list[str]


class Passed(Spec):
    status: Literal["ok"]
    quality: Accepted


class Abstained(Spec):
    status: Literal["abstain"]
    quality: Rejected
    metrics: None


class Transition(Evaluated):
    family: Literal["transition"]
    scope: Literal["local_through_via_geometry"]
    markers: list[Marker]
    net: Name
    reference_net: Name
    probe_offset_mm: Positive


class TransitionOK(Transition, Passed):
    metrics: Metrics
    markers: list[Marker] = Field(min_length=1)


class TransitionRefusal(Transition, Abstained):
    pass


class Local(Spec):
    family: Literal["loop"]
    scope: Literal["local_pec_external_inductance"]
    test_frequency_hz: Frequency
    er: float = Field(ge=1, le=30)
    reference_ohm: Positive
    resolved: Slot | Via | None
    markers: dict
    exclusions: list[Name]


class SlotOK(Evaluated, Local, Passed):
    resolved: Slot
    metrics: SlotMetrics


class ViaOK(Evaluated, Local, Passed):
    resolved: Via
    metrics: ViaMetrics


class LocalRefusal(Evaluated, Local, Abstained):
    pass


class Diagnostic(Local):
    supplementary_only: Literal[True]
    input_sha256: HASH
    board_sha256: HASH
    warnings: list[str]


class DiagnosticOK(Diagnostic, Passed):
    resolved: Slot
    metrics: SlotMetrics


class DiagnosticRefusal(Diagnostic, Abstained):
    resolved: Slot | None


class Conditions(Spec):
    stackup: Stackup | Literal["from_board"]
    edge: Edge | None
    victim: Victim | None
    sweep: Sweep
    loss: Lossless | Broadband


class TransmissionLine(Evaluated):
    markers: dict | None = None
    family: Literal["si"]
    scope: Literal["quasi_tem_passive_symmetric"]
    reference_ohm: Positive
    port_order: list[Name] = Field(min_length=2, max_length=4)
    conditions: Conditions
    segments: list[Segment] | None
    stackup_overrides: dict[str, dict[str, float]]


class LineMetrics(Spec):
    max_s11_abs: float
    max_insertion_loss_db: float
    max_reflected_fraction: float | None = None
    max_flight_ps: float
    max_z_deviation_ohm: float
    mode_skew_ps: float
    max_through_v: float | None = None
    max_differential_insertion_loss_db: float | None = None
    max_differential_reflected_fraction: float | None = None
    max_sdd11_abs: float | None = None
    max_next_abs: float | None = None
    max_fext_abs: float | None = None
    next_peak_v: float | None = None
    fext_peak_v: float | None = None
    loaded_near_peak_v: float | None = None
    loaded_far_peak_v: float | None = None


class SignalOK(TransmissionLine, Passed):
    metrics: LineMetrics
    sampling: Sampling | None = None
    segments: list[Segment] = Field(min_length=1, max_length=128)


class SignalRefusal(TransmissionLine, Abstained):
    local_diagnostic: DiagnosticOK | DiagnosticRefusal | None = None


class Load(Spec):
    id: Name
    currents_a: dict[Name, float]
    observation_v: dict[Name, float]
    observation_sign_resolved: dict[Name, bool]
    port_v: dict[Name, float]
    dissipated_w: float
    power_interval_w: Point | None = None
    kelvin: dict


class DcMetrics(Spec):
    port_order: list[Name]
    observation_order: list[Name]
    z_ohm: list[list[float]]
    h_ohm: list[list[float]]
    cases: list[Load]


class DirectCurrent(Evaluated):
    resolved_layers: list[Layer] | None = None
    family: Literal["dc"]
    scope: Literal["isothermal_ohmic_dc"]
    temperature_c: float


class DcOK(DirectCurrent, Passed):
    metrics: DcMetrics


class DcRefusal(DirectCurrent, Abstained):
    pass


class Issue(Spec):
    at: list[str | int]
    reason: str


class CouplingOK(Evaluated, CouplingSuccess):
    pass


class CouplingRejected(Evaluated, CouplingRefusal):
    pass


class Invalid(Base):
    id: Name | None
    family: None
    status: Literal["invalid"]
    metrics: None
    quality: Refusal
    error: str | Annotated[list[Issue], Field(min_length=1, max_length=8)]


RESULT = TypeAdapter(
    DcOK
    | DcRefusal
    | SignalOK
    | SignalRefusal
    | SlotOK
    | ViaOK
    | LocalRefusal
    | TransitionOK
    | TransitionRefusal
    | CouplingOK
    | CouplingRejected
    | Invalid
)


def result_schema():
    return {"title": "PCBPhys stream result v1", **RESULT.json_schema()}
