"""Dimensioned input contracts for passive, symmetric transmission lines."""

from __future__ import annotations

from math import log
from pathlib import Path
from typing import Annotated, Literal, Self

from pydantic import Field, model_serializer, model_validator

from ..contract import decode
from ..schema import Name, Spec

Length = Annotated[float, Field(ge=1e-5, le=100_000)]
Width = Annotated[float, Field(ge=1e-5, le=300)]
Resistance = Annotated[float, Field(ge=0.1, le=1e5)]
Er = Annotated[float, Field(ge=1, le=30)]


class Ply(Spec):
    height_mm: float = Field(gt=0, le=10)
    er: Er


class Stackup(Spec):
    kind: Literal["microstrip", "stripline"]
    height_mm: float = Field(
        ge=0.001,
        le=10,
        description="Total dielectric below copper. Mirrored for stripline unless upper_plies are provided.",
    )
    thickness_mm: float = Field(ge=0, le=10, description="Zero for an ideal sheet")
    er: Er
    source: Name = "user_specified_nominal"
    lower_plies: list[Ply] | None = Field(default=None, min_length=1, max_length=64)
    upper_plies: list[Ply] | None = Field(default=None, min_length=1, max_length=64)
    side_er: Er | None = Field(
        default=None, description="Dielectric in the copper thickness beside an internal trace"
    )

    @property
    def lower(self):
        return (
            tuple((p.height_mm, p.er) for p in self.lower_plies)
            if self.lower_plies
            else ((self.height_mm, self.er),)
        )

    @property
    def upper(self):
        if self.kind == "microstrip":
            return ()
        return tuple((p.height_mm, p.er) for p in self.upper_plies) if self.upper_plies else self.lower

    @property
    def upper_height(self):
        return sum(h for h, _ in self.upper)

    @property
    def max_height(self):
        return max(self.height_mm, self.upper_height)

    @property
    def min_height(self):
        return min(self.height_mm, self.upper_height or self.height_mm)

    @property
    def wall_er(self):
        if self.kind == "microstrip":
            return 1.0
        return self.side_er if self.side_er is not None else self.er

    @property
    def max_er(self):
        return max(self.wall_er, *(e for _, e in self.lower + self.upper))

    @model_validator(mode="after")
    def physical(self) -> Self:
        if self.lower_plies and (
            abs(sum(h for h, _ in self.lower) - self.height_mm) > 1e-10 or self.lower[0][1] != self.er
        ):
            raise ValueError("height_mm must be the lower gap total and er the first lower ply")
        if self.kind == "microstrip" and (self.upper_plies or self.side_er is not None):
            raise ValueError("Surface lines require air above and beside the trace")
        if self.upper and not 0.001 <= self.upper_height <= 10:
            raise ValueError("Invalid upper dielectric thickness")
        if self.max_height > 30 * self.min_height:
            raise ValueError("Unsupported dielectric height ratio")
        if (
            self.upper
            and self.lower[0][1] != self.upper[0][1]
            and self.thickness_mm
            and self.side_er is None
        ):
            raise ValueError("Specify side_er for dissimilar dielectrics next to finite internal copper")
        if self.thickness_mm > self.min_height:
            raise ValueError("thickness_mm must not exceed height_mm")
        if 0 < self.thickness_mm < self.height_mm * 1e-10:
            raise ValueError("Use explicit zero thickness for an ideal sheet")
        return self


class Lossless(Spec):
    model: Literal["lossless"]


class Broadband(Spec):
    """Uniform slab diffusion and a finite, log-uniform distribution of relaxations."""

    model: Literal["broadband"]
    rho_ohm_m: float = Field(
        ge=1e-10, le=1e-4, description="Conductor resistivity at operating temperature"
    )
    faces: int = Field(ge=1, le=2, description="Assumed effective current-carrying broad faces")
    return_factor: float = Field(
        ge=0, le=10, description="Effective return contribution divided by trace impedance"
    )
    tan_delta: float = Field(ge=0, le=0.1)
    reference_hz: float = Field(gt=0, le=1e13, description="Frequency of er and loss tangent")
    low_hz: float = Field(default=1e5, ge=1, le=1e12)
    high_hz: float = Field(default=1e12, ge=1e6, le=1e15)
    source: Name

    @model_validator(mode="after")
    def physical(self) -> Self:
        if not self.low_hz < self.reference_hz < self.high_hz or log(self.high_hz / self.low_hz) < 1:
            raise ValueError("Loss model requires low_hz < reference_hz < high_hz and a resolvable band")
        return self


class Segment(Spec):
    length_mm: Length
    width_mm: Width
    gap_mm: Width | None = Field(default=None, description="Edge-to-edge. Omit for a single trace.")
    coplanar_gap_mm: Width | None = Field(
        default=None, description="Equal outer edge gaps to both grounded rails."
    )

    @model_serializer(mode="wrap")
    def _serialize(self, handler):
        data = handler(self)
        if self.coplanar_gap_mm is None:
            data.pop("coplanar_gap_mm", None)
        return data

    def check_shape(self, h: float):
        if self.coplanar_gap_mm is not None and not 0.03 <= self.coplanar_gap_mm / h <= 1000:
            raise ValueError("Invalid coplanar gap/height ratio")
        for dim in (self.width_mm, self.gap_mm):
            if dim is not None and not 0.03 <= dim / h <= 30:
                raise ValueError("width/height and gap/height must be between 0.03 and 30")


class BoardSource(Spec):
    path: Name
    nets: list[Name] = Field(min_length=1, max_length=2, description="First net is the aggressor")
    reference_net: Name
    clearance_mm: Width
    signal_layer: Name | None = None
    port_inset_mm: float = Field(default=0.0, ge=0, le=10000)
    side_er: Er | None = None

    @model_validator(mode="after")
    def distinct(self) -> Self:
        if len({*self.nets, self.reference_net}) != len(self.nets) + 1:
            raise ValueError("Select distinct nets and a separate reference plane")
        return self


class Sweep(Spec):
    start_hz: float = Field(default=0.0, ge=0)
    stop_hz: float = Field(gt=0, le=1e12)
    points: int = Field(ge=2, le=16385)

    @model_validator(mode="after")
    def increasing(self) -> Self:
        if self.stop_hz - self.start_hz < self.stop_hz * self.points * 1e-14:
            raise ValueError("Sweep must have distinct increasing frequencies")
        return self


class Edge(Spec):
    rise_ps: float = Field(ge=2.5, le=1e7, description="Incident Gaussian step 10 to 90 percent")
    incident_v: float = Field(
        ge=1e-9, le=1e4, description="Incident wave amplitude, not open-circuit EMF"
    )
    window_ps: float | None = Field(
        default=None, gt=0, le=1e9, description="End time after incident midpoint"
    )


class Shunt(Spec):
    resistance_ohm: float = Field(ge=0.01, le=1e10)
    capacitance_pf: float = Field(ge=0, le=1e6)


class Victim(Spec):
    """Passive small-signal endpoints, with all independent victim sources turned off."""

    near: Shunt
    far: Shunt
    source: Name


class Settings(Spec):
    resolution: int = Field(default=12, ge=8, le=48, multiple_of=2)
    extent_h: float = Field(default=48.0, ge=12, le=96)
    modal_rtol: float = Field(default=0.015, gt=0, le=0.1)
    scattering_atol: float = Field(default=0.02, gt=0, le=0.1)
    step_atol: float = Field(default=0.01, gt=0, le=0.1, description="Fraction of incident voltage")


class SiTask(Spec):
    format: Literal["pcbphys.si/1"]
    name: Name
    stackup: Stackup | Literal["from_board"]
    loss: Annotated[Lossless | Broadband, Field(discriminator="model")]
    segments: list[Segment] | None = Field(default=None, min_length=1, max_length=128)
    kicad: BoardSource | None = None
    reference_ohm: Resistance
    sweep: Sweep
    edge: Edge | None = None
    victim: Victim | None = None
    settings: Settings = Field(default_factory=Settings)

    @property
    def lines(self) -> int:
        if self.kicad:
            return len(self.kicad.nets)
        return 2 if self.segments[0].gap_mm is not None else 1

    @model_validator(mode="after")
    def consistency(self) -> Self:
        if (self.segments is None) == (self.kicad is None):
            raise ValueError("Specify either explicit segments or a KiCad source")
        if self.stackup == "from_board":
            if not self.kicad:
                raise ValueError("Automatic SI stackup requires a KiCad source")
        elif self.segments:
            check_segments(self.segments, self.stackup, self.lines)
        elif (
            self.stackup.kind != "microstrip"
            or self.kicad.signal_layer
            or self.kicad.side_er is not None
            or self.kicad.port_inset_mm
            or self.stackup.lower_plies
        ):
            raise ValueError(
                "For KiCad layer selection, inset ports and inner lines use stackup='from_board'"
            )
        if self.victim and (self.lines != 2 or self.edge is None):
            raise ValueError("Loaded victim analysis needs a coupled pair and an incident edge")
        if isinstance(self.loss, Broadband) and self.stackup != "from_board":
            if not self.stackup.thickness_mm:
                raise ValueError("Conductor loss requires finite copper thickness")
            from .network import dielectric_infinity

            if min(
                dielectric_infinity(e, self.loss) for _, e in self.stackup.lower + self.stackup.upper
            ) < 1 or (self.stackup.upper and dielectric_infinity(self.stackup.wall_er, self.loss) < 1):
                raise ValueError(
                    "Loss parameters imply a high-frequency relative permittivity below one"
                )
        return self


def check_segments(segments: list[Segment], stackup: Stackup, lines: int):
    if not 1 <= len(segments) <= 128:
        raise ValueError("Expected 1 to 128 segments")
    for seg in segments:
        if (seg.gap_mm is not None) != (lines == 2):
            raise ValueError("Cannot mix single and paired segments")
        seg.check_shape(stackup.min_height)


def load_task(path: str | Path) -> SiTask:
    return SiTask.model_validate(decode(Path(path).read_bytes()))


def schema_for(kind: str) -> dict:
    if kind == "task":
        s = SiTask.model_json_schema()
        s["oneOf"] = [
            {"properties": {field: {"type": typ}, other: {"type": "null"}}, "required": [field]}
            for field, typ, other in (("segments", "array", "kicad"), ("kicad", "object", "segments"))
        ]
        return s
    if kind == "result":
        from .export import result_schema

        return result_schema()
    from .variants import BatchSpec, CompareSpec

    return {"batch": BatchSpec, "compare": CompareSpec}[kind].model_json_schema()
