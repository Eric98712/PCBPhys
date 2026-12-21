"""Versioned, dimensioned input contract for a passive isothermal DC test."""

from __future__ import annotations

from itertools import pairwise
from pathlib import Path
from typing import Annotated, Literal, Self

from pydantic import BaseModel, ConfigDict, Field, model_serializer, model_validator

from .contract import decode

# Absolute floor for a branch transfer coefficient, in A per unit A.
LINK_ABS_A_PER_A = 1e-5

Name = Annotated[str, Field(min_length=1, max_length=256, pattern=r"^\S(?:.*\S)?$")]
Positive = Annotated[float, Field(gt=0)]
Point = Annotated[list[float], Field(min_length=2, max_length=2)]
Ring = Annotated[list[Point], Field(min_length=3)]
Edge = Annotated[list[Point], Field(min_length=2)]


class Spec(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False, strict=True)


class SolverRecord(Spec):
    """Keep pre-core report bytes and their digests stable when no backend was specified."""

    backend: Name | None = None

    @model_serializer(mode="wrap")
    def _serialize_backend(self, wrap):
        result = wrap(self)
        if "backend" not in self.model_fields_set:
            result.pop("backend", None)
        return result


class Material(Spec):
    rho20_ohm_m: Positive = 1.724e-8
    alpha_per_k: float = 0.00393
    source: Name = "Nominal copper, linear temperature coefficient"

    def rho(self, temperature_c: float) -> float:
        return self.rho20_ohm_m * (1 + self.alpha_per_k * (temperature_c - 20))


class Layer(Spec):
    id: Name
    z_mm: float = Field(description="Copper midplane coordinate in ascending stack order")
    thickness_um: Positive
    material: Material | None = None


class Copper(Spec):
    layer: Name
    net: Name
    outline_mm: Ring
    holes_mm: list[Ring] = Field(default_factory=list)


class Via(Spec):
    id: Name
    net: Name
    at_mm: Point
    drill_mm: Positive = Field(description="Finished hole inside diameter, not tool diameter")
    plating_um: Positive
    layers: Annotated[list[Name], Field(min_length=2, max_length=2)]
    material: Material | None = None
    model: Literal["axial", "shell"] = "axial"
    slot_vector_mm: Point | None = Field(
        default=None,
        description="Vector between semicircle centres of a plated slot, centred at at_mm. "
        "drill_mm is its finished minor width. Axial model only.",
    )

    @model_validator(mode="after")
    def slot(self) -> Self:
        if self.slot_vector_mm is not None and (self.model != "axial" or not any(self.slot_vector_mm)):
            raise ValueError("A plated slot requires a nonzero vector and the axial model")
        return self

    @model_serializer(mode="wrap")
    def _save(self, wrap):
        data = wrap(self)
        if self.slot_vector_mm is None:
            data.pop("slot_vector_mm", None)
        return data


class KiCad(Spec):
    path: Name
    plating_um: Positive
    via_model: Literal["axial", "shell"] = "axial"


class Location(Spec):
    id: Name
    layer: Name | None = None
    net: Name | None = None
    pad: Name | None = None
    outline_mm: Ring | None = None
    holes_mm: list[Ring] = Field(default_factory=list)

    def check_location(self, geometry: object) -> None:
        if self.pad is not None:
            if geometry is not None or self.layer or self.net or self.outline_mm or self.holes_mm:
                raise ValueError(f"{self.id}: pad selects geometry, net and layer together")
        elif (
            self.layer is None
            or self.net is None
            or (geometry is None) == (self.outline_mm is None)
            or (self.holes_mm and not self.outline_mm)
        ):
            raise ValueError(f"{self.id}: provide layer, net and one geometry, or a KiCad pad")


class Contact(Location):
    mode: Literal["ideal", "uniform", "interface"] = "ideal"
    edge_mm: Edge | None = None
    contact_ohm_mm2: Positive | None = Field(
        default=None, description="Specific contact resistivity for a finite distributed interface"
    )

    @model_validator(mode="after")
    def location(self) -> Self:
        self.check_location(self.edge_mm)
        if self.edge_mm and self.mode == "interface":
            raise ValueError("Specific contact resistivity requires an area")
        if (self.mode == "interface") != (self.contact_ohm_mm2 is not None):
            raise ValueError("contact_ohm_mm2 must be given exactly for interface contacts")
        return self


class Probe(Location):
    at_mm: Point | None = None

    @model_validator(mode="after")
    def location(self) -> Self:
        self.check_location(self.at_mm)
        return self


class Pair(Spec):
    id: Name
    positive: Name
    negative: Name

    @model_validator(mode="after")
    def distinct(self) -> Self:
        if self.positive == self.negative:
            raise ValueError(f"{self.id}: endpoints must be different")
        return self


class Resistor(Pair):
    resistance_ohm: Positive
    source: Name = "Ideal lumped resistor at the specified operating point"


class KelvinReference(Spec):
    resistor: Name
    reference_ohm: Positive | None = None


class Observation(Pair):
    kelvin: KelvinReference | None = None


class LoadCase(Spec):
    id: Name
    currents_a: dict[Name, float] = Field(min_length=1)


class Settings(Spec):
    max_edge_mm: Positive = 0.8
    levels: int = Field(default=2, ge=1, le=5)
    max_nodes: int = Field(default=250_000, ge=8, le=2_000_000)
    via_sides: int = Field(default=48, ge=12, le=512, multiple_of=4)
    relative_tolerance: float = Field(default=0.01, ge=0, le=1)
    absolute_tolerance_ohm: float = Field(default=1e-7, ge=0)
    adaptive_passes: int | None = Field(
        default=None,
        ge=0,
        le=16,
        description="Local flux-driven passes before the normal nested checks. Zero disables them. Omit for the standard mesh (populated EasyEDA board requests may retry).",
    )

    @model_serializer(mode="wrap")
    def _preserve_standard_mesh_protocol(self, handler):
        result = handler(self)
        if self.adaptive_passes is None:
            result.pop("adaptive_passes", None)
        return result


def _unique(items: list, label: str) -> set[str]:
    names = {item.id for item in items}
    if len(names) != len(items):
        raise ValueError(f"Duplicate {label} id")
    return names


class Job(Spec):
    format: Literal["pcbphys.dc/1"]
    name: Name
    layers: Annotated[list[Layer], Field(min_length=1)] | Literal["from_board"]
    temperature_c: float = Field(default=20.0, gt=-273.15)
    material: Material = Field(default_factory=Material)
    copper: list[Copper] = Field(default_factory=list)
    vias: list[Via] = Field(default_factory=list)
    kicad: KiCad | None = None
    contacts: list[Contact] = Field(min_length=2)
    probes: list[Probe] = Field(default_factory=list)
    resistors: list[Resistor] = Field(default_factory=list)
    ports: list[Pair] = Field(min_length=1, max_length=128)
    observations: list[Observation] = Field(default_factory=list, max_length=2048)
    cases: list[LoadCase] = Field(default_factory=list, max_length=10000)
    settings: Settings = Field(default_factory=Settings)

    @model_validator(mode="after")
    def references(self) -> Self:
        if self.kicad and (self.copper or self.vias):
            raise ValueError("Specify KiCad or explicit copper/vias, never both")
        if not self.kicad and not self.copper:
            raise ValueError("Missing copper geometry")
        if self.layers == "from_board" and not self.kicad:
            raise ValueError("Automatic copper layers require a KiCad source")
        listed = [] if self.layers == "from_board" else self.layers
        layers = _unique(listed, "layer")
        for a, b in pairwise(listed):
            if b.z_mm - a.z_mm <= (a.thickness_um + b.thickness_um) * 0.0005:
                raise ValueError("Layers must be ordered by increasing z with dielectric in between")
        for part in [*listed, *self.vias]:
            if (part.material or self.material).rho(self.temperature_c) <= 0:
                raise ValueError("Material has nonpositive resistivity at specified temperature")
        for area in [*self.copper, *self.contacts, *self.probes]:
            if listed and area.layer and area.layer not in layers:
                raise ValueError(f"Unknown layer {area.layer!r}")
            if getattr(area, "pad", None) and not self.kicad:
                raise ValueError("Pad references require KiCad input")
        for v in self.vias:
            if not set(v.layers) <= layers or v.layers[0] == v.layers[1]:
                raise ValueError(f"{v.id}: invalid via span")
        points = _unique([*self.contacts, *self.probes], "contact/probe")
        contacts = {c.id for c in self.contacts}
        uniform = {c.id for c in self.contacts if c.mode == "uniform"}
        _unique([*self.vias, *self.resistors], "via/resistor")
        resistors = {r.id for r in self.resistors}
        ports = _unique(self.ports, "port")
        _unique(self.observations, "observation")
        _unique(self.cases, "case")
        for p in [*self.ports, *self.resistors]:
            if not {p.positive, p.negative} <= contacts:
                raise ValueError(f"{p.id}: current endpoints must reference contacts")
            if isinstance(p, Resistor) and {p.positive, p.negative} & uniform:
                raise ValueError("Resistors require physical terminals, not uniform injection")
        for o in self.observations:
            if not {o.positive, o.negative} <= points:
                raise ValueError(f"{o.id}: unknown observation endpoint")
            if o.kelvin and o.kelvin.resistor not in resistors:
                raise ValueError(f"{o.id}: unknown Kelvin reference resistor")
        for case in self.cases:
            if not case.currents_a.keys() <= ports:
                raise ValueError(f"{case.id}: unknown drive port")
        return self


def load_job(path: str | Path) -> Job:
    data = decode(Path(path).read_bytes())
    return Job.model_validate(data)
