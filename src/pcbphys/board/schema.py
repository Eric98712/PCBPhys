"""One physical source, explicit excitations, and named independent analyses."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated, Literal, Self

from pydantic import Field, model_validator

from ..contract import decode
from ..eye.schema import Limits
from ..jlceda.reader import COPPER
from ..jlceda.schema import Anchor, LayerId, PlaneRequest
from ..schema import LoadCase, Material, Name, Observation, Pair, Positive, Resistor, Settings, Spec
from ..si.schema import Broadband, Edge, Er, Lossless, Resistance, Sweep, Victim, Width
from ..si.schema import Settings as SiSettings


class Channel(Spec):
    nets: list[Name] = Field(min_length=1, max_length=2)
    signal_layer: LayerId | Name
    reference_net: Name
    clearance_mm: Width
    reference_ohm: Resistance
    loss: Annotated[Lossless | Broadband, Field(discriminator="model")]
    settings: SiSettings = Field(default_factory=SiSettings)
    reverse: bool = False
    port_inset_mm: float = Field(default=0.0, ge=0, le=10000)
    side_er: Er | None = None

    @model_validator(mode="after")
    def signals(self) -> Self:
        if len({*self.nets, self.reference_net}) != len(self.nets) + 1:
            raise ValueError("Choose distinct signals and a separate reference")
        if isinstance(self.signal_layer, int) and self.signal_layer not in COPPER:
            raise ValueError("Choose a signal copper layer")
        return self


class SLimits(Spec):
    max_s11_abs: Positive | None = None
    max_insertion_loss_db: Positive | None = None
    max_next_abs: Positive | None = None
    max_fext_abs: Positive | None = None
    max_sdd11_abs: Positive | None = None
    max_differential_insertion_loss_db: Positive | None = None
    max_impedance_error_ohm: Positive | None = Field(
        default=None, description="Single-ended Z0 error or pair differential error relative to 2R"
    )


class SignalRequest(Channel):
    kind: Literal["si"]
    sweep: Sweep
    edge: Edge | None = None
    victim: Victim | None = None
    limits: SLimits | None = None

    @model_validator(mode="after")
    def pair(self) -> Self:
        if self.victim and (len(self.nets) != 2 or not self.edge):
            raise ValueError("A loaded victim needs a pair and an incident edge")
        if self.limits:
            selected = self.limits.model_dump(exclude_none=True)
            if not selected:
                raise ValueError("Choose at least one SI limit, or omit limits")
            common = {"max_s11_abs", "max_insertion_loss_db", "max_impedance_error_ohm"}
            if len(self.nets) == 1 and selected.keys() - common:
                raise ValueError("A coupled or differential SI limit needs two nets")
        return self


class EyeRequest(Channel):
    kind: Literal["eye"]
    edge: Edge
    bitrate_bps: float = Field(ge=1, le=1e12)
    samples_per_ui: Literal[64, 128, 256, 512, 1024, 2048, 4096] = 256
    limits: Limits | None = None

    @model_validator(mode="after")
    def periodic(self) -> Self:
        if self.edge.window_ps is not None:
            raise ValueError("No end time for a periodic eye")
        return self


class Terminal(Anchor):
    mode: Literal["ideal", "uniform", "interface"] = "ideal"
    contact_ohm_mm2: Positive | None = None

    @model_validator(mode="after")
    def interface(self) -> Self:
        if (self.mode == "interface") != (self.contact_ohm_mm2 is not None):
            raise ValueError("Specify contact_ohm_mm2 exactly for interface contacts")
        return self


class DcRequest(Spec):
    kind: Literal["dc"]
    contacts: list[Terminal] = Field(min_length=2, max_length=256)
    probes: list[Anchor] = Field(default_factory=list)
    resistors: list[Resistor] = Field(default_factory=list)
    ports: list[Pair] = Field(min_length=1, max_length=128)
    observations: list[Observation] = Field(default_factory=list, max_length=2048)
    cases: list[LoadCase] = Field(min_length=1, max_length=10000)
    temperature_c: float = Field(default=20.0, gt=-273.15)
    material: Material = Field(default_factory=Material)
    plating_um: Positive | None = Field(
        default=None, description="Required for vias and for the KiCad DC reader"
    )
    hole_diameter: Literal["finished_inside"] | None = Field(
        default=None, description="Confirm EasyEDA holeDiameter is the finished inner bore"
    )
    via_model: Literal["axial", "shell"] = "axial"
    max_drop_mv: dict[Name, Positive] = Field(default_factory=dict, description="By port ID")
    max_observation_mv: dict[Name, Positive] = Field(
        default_factory=dict, description="By observation ID"
    )
    settings: Settings = Field(default_factory=Settings)

    @model_validator(mode="after")
    def targets(self) -> Self:
        ports = {p.id for p in self.ports}
        if not self.max_drop_mv.keys() <= ports or not self.max_observation_mv.keys() <= {
            o.id for o in self.observations
        }:
            raise ValueError("DC limit names must be actual port or observation IDs")
        if len({p.pad_id for p in self.contacts}) != len(self.contacts):
            raise ValueError("Repeated contact pad")
        if any(c.currents_a.keys() - ports for c in self.cases):
            raise ValueError("Unknown current port")
        return self


AnalysisRequest = Annotated[
    SignalRequest | EyeRequest | DcRequest | PlaneRequest, Field(discriminator="kind")
]


class BoardTask(Spec):
    format: Literal["pcbphys.board/1"]
    name: Name
    project: Name = Field(description="One .epcb2, indexed .eprj3 or .kicad_pcb")
    pcb: Name | None = None
    thickness_unit: Literal["0.1mm", "mil"] | None = None
    source: Name = Field(description="Stackup, materials and operating-point provenance")
    analyses: dict[Name, AnalysisRequest] = Field(default_factory=dict, max_length=32)

    @property
    def kicad(self) -> bool:
        return Path(self.project).suffix.lower() == ".kicad_pcb"

    @model_validator(mode="after")
    def source_options(self) -> Self:
        if self.kicad:
            if self.pcb is not None or self.thickness_unit is not None:
                raise ValueError("KiCad uses the saved board and its stackup in mm")
        elif Path(self.project).suffix.lower() not in {".epcb2", ".eprj3"} or not self.thickness_unit:
            raise ValueError("Select an EasyEDA Pro file with explicit thickness_unit or a .kicad_pcb")
        for req in self.analyses.values():
            if isinstance(req, Channel):
                if self.kicad != isinstance(req.signal_layer, str):
                    raise ValueError("Use KiCad copper names or EasyEDA integer layer IDs")
                if not self.kicad and (req.port_inset_mm or req.side_er is not None):
                    raise ValueError("port_inset_mm and side_er require KiCad")
                if self.kicad and req.kind == "si" and req.reverse:
                    raise ValueError("The KiCad sweep follows its canonical near-to-far axis")
            if self.kicad and req.kind == "pdn":
                raise ValueError("Projected plane-pair ports require an EasyEDA Pro board")
            if self.kicad and req.kind == "dc" and req.plating_um is None:
                raise ValueError("KiCad DC requires plating_um")
            if self.kicad and req.kind == "dc" and req.hole_diameter is not None:
                raise ValueError("hole_diameter applies only to the EasyEDA via reader")
        return self


Verdict = Literal["pass", "fail", "inconclusive", "not_evaluated"]
Sha = Annotated[str, Field(pattern="^[0-9a-f]{64}$")]


class AnalysisResult(Spec):
    kind: Literal["si", "eye", "dc", "pdn"]
    board_sha256: Sha
    status: Literal["ok", "abstain"]
    verdict: Verdict
    reasons: list[str]
    detail: str | None
    checks: list[dict]
    markers: list[dict]
    mapping: dict
    result: dict | None


class BoardSource(Spec):
    type: Literal["jlceda", "kicad"]
    title: str
    source: Name
    board_sha256: Sha
    project_sha256: Sha | None = None
    uuid: str | None = None
    coordinate_unit: Literal["mil", "mm"]
    thickness_unit: Literal["0.1mm", "mil"] | None = None
    y_axis: Literal["up", "down"]
    layer_order: list[int | str]


class Neighbor(Spec):
    overlap_mm: float = Field(ge=0)
    gap_mm: float = Field(ge=0)
    layer: int | str
    object_ids: list[str | None] = Field(min_length=2, max_length=2)


class Candidate(Spec):
    net: str
    roles: list[str] = Field(min_length=1)
    evidence: list[str] = Field(min_length=1)
    priority_points: int = Field(gt=0)
    layers: list[int | str]
    object_ids_sample: list[str] = Field(max_length=12)
    object_counts: dict[str, int]
    straight_length_mm: float = Field(ge=0)
    widths_mm: list[Positive]
    pair_candidates: dict[str, Literal["declared_pair", "paired_name"]]
    parallel_neighbors: dict[str, Neighbor]


class Discovery(Spec):
    mode: Literal["heuristic_review_only"]
    nets_seen: int = Field(ge=0)
    unclassified: list[str]
    skipped_records: dict[str, int]
    parallel_search_truncated: bool
    parallel_rule: str
    scope: str


class BoardResult(Spec):
    format: Literal["pcbphys.board.result/1"]
    name: Name
    status: Literal["ok", "abstain", "partial"]
    verdict: Verdict
    scope: Literal["independent_same_board_models"]
    hardware_validation: Literal["not_established"]
    board: BoardSource
    provenance: dict
    critical_nets: list[Candidate]
    discovery: Discovery
    analyses: dict[Name, AnalysisResult]
    markers: list[dict]
    limitations: list[str]
    result_sha256: Sha


def schema_for(kind: Literal["request", "result"]) -> dict:
    return {"request": BoardTask, "result": BoardResult}[kind].model_json_schema()


def load_task(path: str | Path) -> BoardTask:
    return BoardTask.model_validate(decode(Path(path).read_bytes()))
