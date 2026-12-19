"""Dimensioned inputs for a stack of thermal sheets and optional DC feedback."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated, Literal, Self

from pydantic import Field, model_validator

from ..contract import decode
from ..schema import Job, Name, Point, Spec

Rect = Annotated[list[float], Field(min_length=4, max_length=4)]
Conductivity = Annotated[float, Field(gt=0, le=1e5)]
Thickness = Annotated[float, Field(gt=0, le=1000)]
Temperature = Annotated[float, Field(gt=-273.15, le=2000)]


class Layer(Spec):
    id: Name
    thickness_mm: Thickness
    k_xy_w_mk: Conductivity
    k_z_w_mk: Conductivity
    copper_k_w_mk: Conductivity | None = Field(
        default=None, description="Use local DC copper area fraction in the background material"
    )
    source: Name


class Boundary(Spec):
    ambient_c: Temperature
    top_w_m2k: float = Field(ge=0, le=1e8)
    bottom_w_m2k: float = Field(ge=0, le=1e8)
    source: Name


class Source(Spec):
    id: Name
    layer: Name
    rect_mm: Rect
    power_w: float = Field(ge=0, le=1e7)


class Via(Spec):
    id: Name
    at_mm: Point
    layers: Annotated[list[Name], Field(min_length=2, max_length=2)]
    drill_mm: Thickness
    plating_um: Thickness
    k_w_mk: Conductivity


class Electrical(Spec):
    job: Job
    currents_a: dict[Name, float] = Field(min_length=1)
    via_k_w_mk: Conductivity | None = None
    resistor_sites: dict[Name, Name] = Field(default_factory=dict)

    @model_validator(mode="after")
    def check_drives(self) -> Self:
        if set(self.currents_a) != {p.id for p in self.job.ports}:
            raise ValueError("Give a prescribed current for every DC port, including zero currents")
        if set(self.resistor_sites) != {r.id for r in self.job.resistors}:
            raise ValueError("Each lumped resistor needs exactly one thermal site")
        return self


class Settings(Spec):
    nx: int = Field(default=12, ge=1, le=512)
    ny: int = Field(default=8, ge=1, le=512)
    mesh_abs_k: float = Field(default=0.25, ge=0, le=25)
    mesh_rtol: float = Field(default=0.035, ge=0, le=0.25)
    relaxation: float = Field(default=0.75, gt=0, le=1)
    max_iterations: int = Field(default=40, ge=1, le=200)
    tolerance_k: float = Field(default=1e-6, ge=1e-10, le=1e-2)
    max_model_c: Temperature = 120.0


class ThermalTask(Spec):
    format: Literal["pcbphys.thermal/1"]
    name: Name
    board_mm: Rect = Field(description="Rectangle [xmin, ymin, xmax, ymax] in board coordinates")
    layers: list[Layer] = Field(min_length=1, max_length=32)
    boundary: Boundary
    sources: list[Source] = Field(min_length=1, max_length=32)
    vias: list[Via] = Field(default_factory=list, max_length=4096)
    electrical: Electrical | None = None
    limit_c: Temperature | None = None
    uncertainty_k: float = Field(
        default=0, ge=0, le=1000, description="Additional user-supplied decision margin"
    )
    settings: Settings = Field(default_factory=Settings)

    @model_validator(mode="after")
    def check_geometry(self) -> Self:
        xmin, ymin, xmax, ymax = self.board_mm
        if not xmin < xmax or not ymin < ymax or max(map(abs, self.board_mm)) > 1e6:
            raise ValueError("Invalid board rectangle")
        for group in (self.layers, self.sources, self.vias):
            if len({item.id for item in group}) != len(group):
                raise ValueError("Layer, source and via IDs must be unique within each group")
        layer_ids = {layer.id for layer in self.layers}
        for source in self.sources:
            x0, y0, x1, y1 = source.rect_mm
            if source.layer not in layer_ids or not (
                xmin <= x0 < x1 <= xmax and ymin <= y0 < y1 <= ymax
            ):
                raise ValueError(f"{source.id}: heat source outside the board or unknown layer")
        for via in self.vias:
            if not set(via.layers) <= layer_ids or len(set(via.layers)) != 2:
                raise ValueError(f"{via.id}: invalid thermal via span")
        if self.boundary.ambient_c >= self.settings.max_model_c:
            raise ValueError("max_model_c must exceed the ambient temperature")
        if self.electrical:
            if not set(self.electrical.resistor_sites.values()) <= {s.id for s in self.sources}:
                raise ValueError("Unknown thermal site for a DC resistor")
        elif any(layer.copper_k_w_mk for layer in self.layers):
            raise ValueError("A copper mask requires an electrical job")
        return self


def load_task(path: str | Path) -> ThermalTask:
    return ThermalTask.model_validate(decode(Path(path).read_bytes()))
