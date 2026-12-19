"""Contracts for local magnetic energy differences. Dimensions are explicit."""

from __future__ import annotations

from math import dist
from pathlib import Path
from typing import Annotated, Literal, Self

from pydantic import Field, model_validator

from ..contract import decode
from ..schema import Name, Spec

Distance = Annotated[float, Field(ge=0.001, le=1000)]
Coord = Annotated[float, Field(ge=-10000, le=10000)]
Frequency = Annotated[float, Field(gt=0, le=1e12)]


class Aperture(Spec):
    along_mm: Distance
    across_mm: Distance
    offset_mm: Coord = Field(default=0, description="Signed slot centre offset from the trace centre")


class Slot(Spec):
    kind: Literal["slot"]
    width_mm: Distance
    height_mm: Distance = Field(description="Spacing between ideal signal and return sheets")
    negative_mm: Distance = Field(description="From trace centre to the negative transverse plane edge")
    positive_mm: Distance = Field(description="From trace centre to the positive transverse plane edge")
    aperture: Aperture | None = Field(description="Null is the unbroken control with zero excess L")

    @model_validator(mode="after")
    def layout(self) -> Self:
        if min(self.negative_mm, self.positive_mm) <= self.width_mm / 2:
            raise ValueError("Trace must lie over the interior of the nominal plane")
        return self


class Source(Spec):
    path: Name
    net: Name
    reference_net: Name

    @model_validator(mode="after")
    def nets(self) -> Self:
        if self.net == self.reference_net:
            raise ValueError("Signal and return must be distinct")
        return self


class SlotBoard(Source):
    kind: Literal["slot_board"]


class Barrel(Spec):
    id: Name
    x_mm: Coord
    y_mm: Coord
    radius_mm: Distance = Field(description="Outside conducting barrel radius, excluding annular pad")


class Via(Spec):
    kind: Literal["via"]
    height_mm: Distance = Field(description="Uniform vertical section between facing reference planes")
    signal: Barrel
    returns: list[Barrel] = Field(
        default_factory=list, max_length=12, description="All tied to the same reference"
    )
    antipad_radius_mm: Distance | None = Field(
        default=None, description="Optional alternative effective source boundary for plane spreading"
    )

    @model_validator(mode="after")
    def physical(self) -> Self:
        wires = [self.signal, *self.returns]
        if len({w.id for w in wires}) != len(wires):
            raise ValueError("Barrel IDs must be unique")
        if self.antipad_radius_mm is not None and self.antipad_radius_mm <= self.signal.radius_mm:
            raise ValueError("Signal antipad radius must be larger than barrel radius")
        for i, a in enumerate(wires):
            for b in wires[i + 1 :]:
                if dist([a.x_mm, a.y_mm], [b.x_mm, b.y_mm]) <= a.radius_mm + b.radius_mm:
                    raise ValueError("Overlapping or touching barrels")
        return self


class ViaBoard(Source):
    kind: Literal["via_board"]
    reference_layers: list[Name] | None = Field(
        default=None,
        min_length=2,
        max_length=2,
        description="One adjacent inner pair, in F-to-B order. Required when more than two inner planes exist.",
    )
    drill_basis: Literal["finished", "tool"]
    plating_um: float | None = Field(default=None, gt=0, le=300)

    @model_validator(mode="after")
    def plating(self) -> Self:
        if self.reference_layers and len(set(self.reference_layers)) != 2:
            raise ValueError("Select two different inner planes")
        if (self.drill_basis == "finished") != (self.plating_um is not None):
            raise ValueError("Provide radial plating_um exactly when drill_basis is finished")
        return self


Geometry = Annotated[Slot | SlotBoard | Via | ViaBoard, Field(discriminator="kind")]


class Settings(Spec):
    slot_order: int = Field(default=12, ge=6, le=32, multiple_of=2)
    via_order: int = Field(default=10, ge=6, le=24, multiple_of=2)
    relative_change: float = Field(default=0.015, gt=0, le=0.05)
    fraction_change: float = Field(default=0.01, gt=0, le=0.05)
    refine_on_failure: bool = Field(
        default=False,
        description="Retry an unresolved discretization once at higher order without changing tolerances.",
    )


class LoopJob(Spec):
    format: Literal["pcbphys.loop/1"]
    name: Name
    geometry: Geometry
    source: Name = Field(description="Basis for the geometry, idealizations and dielectric assumption")
    er: float = Field(ge=1, le=30, description="Used for the electrical-size screen only")
    test_frequency_hz: Frequency
    reference_ohm: float = Field(ge=0.01, le=1e5)
    settings: Settings = Field(default_factory=Settings)


class BatchCase(Spec):
    id: Name
    path: Name | None = None
    task: LoopJob | None = None

    @model_validator(mode="after")
    def single_source(self) -> Self:
        if (self.path is None) == (self.task is None):
            raise ValueError("Provide either path or an inline task for every case")
        return self


class BatchSpec(Spec):
    format: Literal["pcbphys.loop.batch/1"]
    cases: list[BatchCase] = Field(min_length=1, max_length=512)

    @model_validator(mode="after")
    def distinct(self) -> Self:
        if len({item.id for item in self.cases}) != len(self.cases):
            raise ValueError("Case IDs must be distinct")
        return self


class Scenario(Spec):
    id: Name
    height_scale: float = Field(default=1.0, ge=0.5, le=2)
    radius_scale: float = Field(default=1.0, ge=0.5, le=2)


class CompareSpec(Spec):
    format: Literal["pcbphys.loop.compare/1"]
    margin_nh: float = Field(ge=0, le=1e6)
    scenarios: list[Scenario] = Field(default_factory=list, max_length=32)

    @model_validator(mode="after")
    def distinct(self) -> Self:
        if len({s.id for s in self.scenarios} | {"nominal"}) != len(self.scenarios) + 1:
            raise ValueError("Scenario names must be unique. nominal is reserved")
        return self


def load_job(path: str | Path) -> LoopJob:
    return LoopJob.model_validate(decode(Path(path).read_bytes()))


def schema_for(kind):
    if kind == "observe":
        from .observe import Observation

        return Observation.model_json_schema()
    if kind == "result":
        from .evaluate import result_schema

        return result_schema()
    return {"task": LoopJob, "batch": BatchSpec, "compare": CompareSpec}[kind].model_json_schema()
