"""One physical source, explicit excitations, and named independent analyses."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated, Literal, Self

from pydantic import Field, model_serializer, model_validator

from ..contract import decode
from ..eye.schema import Limits
from ..jlceda.reader import COPPER
from ..jlceda.schema import Anchor, LayerId
from ..pdn.schema import Port, Probe, Shunt
from ..pdn.schema import Settings as PdnSettings
from ..pdn.schema import Sweep as PdnSweep
from ..planes.schema import MeshSettings
from ..schema import LoadCase, Material, Name, Observation, Pair, Positive, Resistor, Settings, Spec
from ..si.schema import Broadband, Edge, Er, Lossless, Resistance, Sweep, Victim, Width
from ..si.schema import Settings as SiSettings
from .route_schema import CrosstalkSettings, RouteRequest


class Channel(Spec):
    nets: list[Name] = Field(min_length=1, max_length=2)
    auto_window: bool = Field(
        default=False,
        description="Select the longest clear straight part of one EasyEDA signal on the requested layer. Local response only.",
    )
    min_window_mm: float | None = Field(
        default=None,
        ge=1e-5,
        le=100000,
        description="Shortest automatic window to keep. Defaults to clearance_mm.",
    )
    line_ids: list[Name] | None = Field(
        default=None,
        min_length=1,
        max_length=2,
        description="Explicit local EasyEDA straight window. One physical LINE ID per net, in the same order.",
    )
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
        if self.min_window_mm is not None and not self.auto_window:
            raise ValueError("min_window_mm requires auto_window")
        if self.auto_window and (self.line_ids or self.port_inset_mm or len(self.nets) != 1):
            raise ValueError("auto_window requires one net without line_ids or port_inset_mm")
        if self.line_ids is not None and (
            len(self.line_ids) != len(self.nets) or len(set(self.line_ids)) != len(self.line_ids)
        ):
            raise ValueError("Select one distinct LINE per net for a local window")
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


class DcAnchor(Anchor):
    pad_id: Name = Field(
        description="Board PAD ID or Designator.Pin. For repeated pins use Designator.Pin#localPadID"
    )
    layer: Annotated[int, Field(ge=1, le=2)] | None = Field(
        default=None,
        description="EasyEDA plated pad face, default top. Surface pads use their own layer.",
    )


class Terminal(DcAnchor):
    radius_mm: Positive | None = Field(
        default=None,
        description="Optional centered circular contact inside the EasyEDA pad, before drilling",
    )
    mode: Literal["ideal", "uniform", "interface"] = "ideal"
    contact_ohm_mm2: Positive | None = None

    @model_validator(mode="after")
    def interface(self) -> Self:
        if (self.mode == "interface") != (self.contact_ohm_mm2 is not None):
            raise ValueError("Specify contact_ohm_mm2 exactly for interface contacts")
        return self


class SheetRequest(Spec):
    auto_mesh: bool | None = Field(
        default=None,
        description="Opt in to bounded multi-attempt sheet meshing within settings.max_nodes. "
        "False disables retries. Explicit zero adaptive_passes, single levels and shells remain fixed.",
    )

    @model_serializer(mode="wrap")
    def _mesh_option(self, handler):
        data = handler(self)
        if self.auto_mesh is None:
            data.pop("auto_mesh", None)
        return data


class DcRequest(SheetRequest):
    kind: Literal["dc"]
    contacts: list[Terminal] = Field(min_length=2, max_length=256)
    probes: list[DcAnchor] = Field(default_factory=list)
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
        if len({(p.pad_id, p.layer or 1) for p in self.contacts}) != len(self.contacts):
            raise ValueError("Repeated contact pad")
        if any(c.currents_a.keys() - ports for c in self.cases):
            raise ValueError("Unknown current port")
        return self


class MutualLimit(Spec):
    modes: list[Name] = Field(min_length=2, max_length=2)
    max_abs_nh: Positive


class MagneticPaths(SheetRequest):
    """Port currents are positive from the positive pad to the negative pad in copper."""

    contacts: list[Terminal] = Field(min_length=2, max_length=24)
    ports: list[Pair] = Field(min_length=1, max_length=12)
    temperature_c: float = Field(default=20.0, gt=-273.15)
    material: Material = Field(default_factory=Material)
    plating_um: Positive | None = None
    hole_diameter: Literal["finished_inside"] | None = None
    settings: Settings = Field(default_factory=Settings)
    cell_mm: float | None = Field(
        default=None,
        ge=0.005,
        le=10,
        description="Fine square magnetic cell. Omit for automatic sizing and at most one finer retry.",
    )
    relative_tolerance: float = Field(default=0.02, ge=0, le=0.05)
    absolute_tolerance_nh: float = Field(default=0.005, ge=0, le=0.05)

    @model_validator(mode="after")
    def physical_ports(self) -> Self:
        contacts = {t.id for t in self.contacts}
        ports = {p.id for p in self.ports}
        ends = {c for p in self.ports for c in (p.positive, p.negative)}
        if len(contacts) != len(self.contacts) or contacts != ends or len(ports) != len(self.ports):
            raise ValueError("Use unique contacts and ports, and connect every declared contact")
        if len({(t.pad_id, t.layer or 1) for t in self.contacts}) != len(self.contacts):
            raise ValueError("Repeated magnetic contact pad")
        if any(t.mode == "interface" for t in self.contacts):
            raise ValueError("Magnetic contacts must be ideal or uniform")
        return self


class MagneticRequest(MagneticPaths):
    kind: Literal["magnetic"]
    modes: dict[Name, dict[Name, Annotated[float, Field(ge=-100, le=100)]]] = Field(
        default_factory=dict,
        max_length=24,
        description="Signed port A per mode A. Defaults to one unit mode per port.",
    )
    max_partial_nh: dict[Name, Positive] = Field(
        default_factory=dict, description="Mode diagonal budgets"
    )
    mutual_limits: list[MutualLimit] = Field(default_factory=list, max_length=276)

    @property
    def drives(self):
        return self.modes or {p.id: {p.id: 1.0} for p in self.ports}

    @model_validator(mode="after")
    def physical_modes(self) -> Self:
        contacts = {t.id for t in self.contacts}
        ports = {p.id for p in self.ports}
        for name, drive in self.drives.items():
            if drive.keys() - ports:
                raise ValueError(f"{name}: unknown magnetic port")
            balance = dict.fromkeys(contacts, 0.0)
            for p in self.ports:
                balance[p.positive] += drive.get(p.id, 0)
                balance[p.negative] -= drive.get(p.id, 0)
            if max(map(abs, balance.values())) < 1e-9:
                raise ValueError(f"{name}: magnetic mode has no net excitation")
        if self.max_partial_nh.keys() - self.drives.keys():
            raise ValueError("Unknown magnetic mode limit")
        seen = set()
        for limit in self.mutual_limits:
            pair = frozenset(limit.modes)
            if len(pair) != 2 or pair - self.drives.keys() or pair in seen:
                raise ValueError("Use each pair of distinct magnetic modes once")
            seen.add(pair)
        return self

    def dc_request(self) -> DcRequest:
        return DcRequest(
            kind="dc",
            auto_mesh=self.auto_mesh,
            contacts=self.contacts,
            ports=self.ports,
            settings=self.settings,
            temperature_c=self.temperature_c,
            material=self.material,
            plating_um=self.plating_um,
            hole_diameter=self.hole_diameter,
            cases=[
                LoadCase(id=str(i), currents_a=u)
                for i, u in enumerate([*({p.id: 1.0} for p in self.ports), *self.modes.values()])
            ],
        )


class PowerLoopRequest(MagneticPaths):
    """One ampere along every declared PCB branch, including the directed return."""

    kind: Literal["power_loop"]
    ports: list[Pair] = Field(
        min_length=2,
        max_length=12,
        description="Distinct pad pairs in current direction, e.g. CIN+ to VIN, PGND to CIN-.",
    )
    max_loop_nh: Positive | None = None
    switch_node: Name | None = None
    sensitive_nets: list[Name] = Field(default_factory=list, max_length=32)
    reference_net: Name = "GND"
    reference_ohm: Resistance = 50.0
    clearance_mm: Width = 1.0
    min_window_mm: float | None = Field(default=None, ge=1e-5, le=100000)
    max_windows: int = Field(default=64, ge=1, le=256)
    side_er_by_layer: dict[Name, Er] = Field(default_factory=dict, max_length=32)
    sweep: Sweep = Field(default_factory=lambda: Sweep(stop_hz=1e9, points=101))
    crosstalk: CrosstalkSettings = Field(default_factory=CrosstalkSettings)

    @model_validator(mode="after")
    def loop(self) -> Self:
        if len(self.contacts) != 2 * len(self.ports):
            raise ValueError("Each hot-loop contact must occur once across the directed branches")
        if bool(self.switch_node) != bool(self.sensitive_nets):
            raise ValueError("Specify switch_node and sensitive_nets together")
        if (
            len({self.switch_node, self.reference_net, *self.sensitive_nets})
            != len(self.sensitive_nets) + 2
        ):
            raise ValueError("Use distinct switch, reference and sensitive nets")
        if self.sweep.stop_hz > 1e9 or self.max_windows * self.sweep.points > 262144:
            raise ValueError("Hot-loop coupling supports at most 1 GHz and 262144 local samples")
        return self

    def magnetic_request(self) -> MagneticRequest:
        return MagneticRequest(
            kind="magnetic",
            **self.model_dump(include=set(MagneticPaths.model_fields)),
            modes={"loop": {p.id: 1.0 for p in self.ports}},
            max_partial_nh={"loop": self.max_loop_nh} if self.max_loop_nh is not None else {},
        )


class PlaneRequest(Spec):
    """Adjacent saved fills. Ports are pad projections or explicit uniform rectangles in board mm."""

    kind: Literal["pdn"]
    power_layer: LayerId | Name
    return_layer: LayerId | Name
    power_net: Name
    return_net: Name
    rho_ohm_m: float = Field(ge=1e-10, le=1e-5)
    tan_delta: float | None = Field(default=None, ge=0, le=0.2)
    ports: list[Anchor | Port] = Field(min_length=1, max_length=16)
    shunts: list[Shunt] = Field(default_factory=list, max_length=128)
    auto_decoupling: bool = False
    probes: list[Probe] = Field(min_length=1, max_length=32)
    sweep: PdnSweep
    settings: PdnSettings | MeshSettings | None = None

    @model_validator(mode="after")
    def topology(self) -> Self:
        if self.power_net == self.return_net or self.power_layer == self.return_layer:
            raise ValueError("Select distinct power and return layers and nets")
        if any(isinstance(v, int) and v not in COPPER for v in (self.power_layer, self.return_layer)):
            raise ValueError("Select copper layers for the plane pair")
        ids = [p.pad_id for p in self.ports if isinstance(p, Anchor)]
        if len(set(ids)) != len(ids):
            raise ValueError("Duplicate pad anchors")
        return self

    @model_serializer(mode="wrap")
    def _explicit_settings(self, handler):
        data = handler(self)
        if self.settings is not None:
            # Keep implicit rectangular modes and FEM edge sizes out of revalidated tasks.
            data["settings"] = self.settings.model_dump(exclude_unset=True)
        return data


AnalysisRequest = Annotated[
    SignalRequest
    | EyeRequest
    | DcRequest
    | PlaneRequest
    | RouteRequest
    | MagneticRequest
    | PowerLoopRequest,
    Field(discriminator="kind"),
]


Sha = Annotated[str, Field(pattern="^[0-9a-f]{64}$")]


class DecapReview(Spec):
    package: str
    power_net: str
    return_net: str
    at_mm: list[float] = Field(min_length=2, max_length=2, description="Midpoint of the two pads")
    shunt: Shunt
    uncertainty: str


class DeferredRoute(Spec):
    nets: list[str] = Field(min_length=1, max_length=2)
    reason: str


class ComponentReview(Spec):
    reference: str
    reasons: list[str]


class PlaneReview(Spec):
    power_net: str
    return_net: str
    power_layer: int | str
    return_layer: int | str
    dielectric_mm: Positive
    component: int = Field(ge=1)
    area_mm2: Positive
    bounds_mm: list[float] = Field(min_length=4, max_length=4)
    holes: int = Field(ge=0)
    decoupling: list[str]


class DraftReview(Spec):
    """Advisory inventory at generation time. Never applies loads, shunts or currents."""

    board_sha256: Sha
    layer_order: list[int | str]
    y_axis: Literal["up", "down"]
    decoupling: list[DecapReview]
    pdn_pairs: list[PlaneReview] = Field(default_factory=list)
    supplies_needing_current: list[str]
    unresolved_components: list[ComponentReview]
    deferred_routes: list[DeferredRoute]
    checklist: list[str]


class BoardTask(Spec):
    format: Literal["pcbphys.board/1"]
    name: Name
    project: Name = Field(description="One .epcb2, indexed .eprj3 or .kicad_pcb")
    pcb: Name | None = None
    thickness_unit: Literal["0.1mm", "mil"] | None = None
    source: Name = Field(description="Stackup, materials and operating-point provenance")
    analyses: dict[Name, AnalysisRequest] = Field(default_factory=dict, max_length=32)
    review: DraftReview | None = None

    @model_serializer(mode="wrap")
    def _optional_review(self, handler):
        data = handler(self)
        if self.review is None:
            data.pop("review", None)
        return data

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
            if isinstance(req, RouteRequest) and any(
                self.kicad != isinstance(layer, str)
                for probe in req.barrels
                for layer in probe.reference_layers
            ):
                raise ValueError("Select the reference pair by KiCad layer names or EasyEDA integer IDs")
            if isinstance(req, Channel):
                if self.kicad != isinstance(req.signal_layer, str):
                    raise ValueError("Use KiCad copper names or EasyEDA integer layer IDs")
                if self.kicad and (req.line_ids is not None or req.auto_window):
                    raise ValueError("line_ids and auto_window select an EasyEDA local window")
                if not self.kicad and (
                    req.side_er is not None or (req.port_inset_mm and not req.line_ids)
                ):
                    raise ValueError("EasyEDA inset requires line_ids. side_er requires KiCad")
                if self.kicad and req.kind == "si" and req.reverse:
                    raise ValueError("The KiCad sweep follows its canonical near-to-far axis")
            if req.kind == "pdn" and any(
                self.kicad != isinstance(layer, str) for layer in (req.power_layer, req.return_layer)
            ):
                raise ValueError("Select PDN layers by KiCad copper names or EasyEDA integer IDs")
            if self.kicad and isinstance(req, SheetRequest) and req.plating_um is None:
                raise ValueError("KiCad DC requires plating_um")
            if self.kicad and isinstance(req, SheetRequest) and req.hole_diameter is not None:
                raise ValueError("hole_diameter applies only to the EasyEDA via reader")
            if (
                self.kicad
                and isinstance(req, SheetRequest)
                and (
                    any(t.layer is not None for t in (*req.contacts, *getattr(req, "probes", ())))
                    or any(t.radius_mm is not None for t in req.contacts)
                )
            ):
                raise ValueError("Pad face and contact radius apply only to EasyEDA DC")
        return self


Verdict = Literal["pass", "fail", "inconclusive", "not_evaluated"]


class AnalysisResult(Spec):
    kind: Literal["si", "eye", "dc", "pdn", "route", "magnetic", "power_loop"]
    board_sha256: Sha
    status: Literal["ok", "abstain", "partial"]
    verdict: Verdict
    reasons: list[str]
    detail: str | None
    checks: list[dict]
    markers: list[dict]
    mapping: dict
    result: dict | None

    @model_validator(mode="after")
    def partial_route(self) -> Self:
        if self.status == "partial" and (self.kind != "route" or self.verdict != "inconclusive"):
            raise ValueError("Only a route with unresolved parts may report partial coverage")
        return self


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
    trace_layers: list[int | str] = Field(default_factory=list)
    fill_layers: list[int | str] = Field(default_factory=list)
    declared_positive: bool | None = None
    object_ids_sample: list[str] = Field(max_length=12)
    object_counts: dict[str, int]
    straight_length_mm: float = Field(ge=0)
    widths_mm: list[Positive]
    pair_candidates: dict[str, Literal["declared_pair", "paired_name"]]
    parallel_neighbors: dict[str, Neighbor]


class ComponentPad(Spec):
    pad_id: str
    net: str
    at_mm: list[float] = Field(min_length=2, max_length=2)


class PackageEstimate(Spec):
    esr_mohm: Positive
    esl_nh: Positive
    source: Literal["estimated_package_default"]
    uncertainty: str


class PassiveComponent(ComponentReview):
    value: str
    footprint: str
    package: str | None
    pads: list[ComponentPad]
    status: Literal["resolved", "unresolved"]
    role: Literal[
        "capacitor",
        "resistor",
        "decoupling_candidate",
        "current_sense_candidate",
        "series_termination_candidate",
    ] | None = None
    at_mm: list[float] | None = Field(default=None, min_length=2, max_length=2)
    c_nf: Positive | None = None
    r_ohm: float | None = Field(default=None, ge=0)
    power_net: str | None = None
    return_net: str | None = None
    parasitics: PackageEstimate | None = None


class Discovery(Spec):
    geometry: dict | None = None
    components: list[PassiveComponent] = Field(default_factory=list)
    shunts: list[Shunt] = Field(default_factory=list)
    mode: Literal["heuristic_review_only"]
    nets_seen: int = Field(ge=0)
    unclassified: list[str]
    skipped_records: dict[str, int]
    parallel_search_truncated: bool
    parallel_rule: str
    scope: str


class Recommendation(Spec):
    severity: Literal["error", "warning", "info"]
    category: str
    target_nets: list[str]
    at_mm: list[float] | None = Field(min_length=2, max_length=2)
    action: str
    rationale: str
    evidence: dict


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
    recommendations: list[Recommendation] = Field(default_factory=list)
    limitations: list[str]
    result_sha256: Sha


def schema_for(kind: Literal["request", "result"]) -> dict:
    return {"request": BoardTask, "result": BoardResult}[kind].model_json_schema()


def load_task(path: str | Path) -> BoardTask:
    return BoardTask.model_validate(decode(Path(path).read_bytes()))
