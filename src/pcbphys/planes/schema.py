"""Read-only geometry and finite perturbations. All component data are explicit."""

from __future__ import annotations

from typing import Annotated, Literal, Self

import shapely as shp
from pydantic import Field, model_validator

from ..pdn.schema import XY, PdnTask, Port, Probe, Shunt, Sweep
from ..schema import Name, Spec

Ring = Annotated[list[XY], Field(min_length=3, max_length=1024)]


def patch(port: Port) -> shp.Polygon:
    x, y = port.at_mm
    w, h = port.size_mm
    return shp.box(x - w / 2, y - h / 2, x + w / 2, y + h / 2)


class PolygonPlane(Spec):
    """A common simple outline for exactly one power/return pair."""

    power_net: Name
    return_net: Name
    layers: list[Name] = Field(min_length=2, max_length=2)
    outline_mm: Ring
    holes_mm: list[Ring] = Field(default_factory=list, max_length=64)
    dielectric_mm: float = Field(ge=0.005, le=5)
    er: float = Field(ge=1, le=30)
    tan_delta: float = Field(ge=0, le=0.2)
    copper_um: list[Annotated[float, Field(ge=1, le=1000)]] = Field(min_length=2, max_length=2)
    rho_ohm_m: float = Field(ge=1e-10, le=1e-5)
    source: Name


class MeshSettings(Spec):
    max_edge_mm: float = Field(default=1.0, ge=0.001, le=100, description="Fine mesh, coarse is 2x")
    max_nodes: int = Field(default=50000, ge=32, le=80000)
    steps: int = Field(
        default=8, ge=4, le=12, description="Block Krylov levels, checked against steps-2"
    )
    mesh_rtol: float = Field(default=0.05, ge=1e-5, le=0.10)
    rom_rtol: float = Field(default=0.0001, ge=1e-9, le=0.005)
    peak_rtol: float = Field(default=0.005, ge=1e-6, le=0.02)


class PolygonTask(Spec):
    format: Literal["pcbphys.planes.polygon/1"]
    name: Name
    plane: PolygonPlane
    ports: list[Port] = Field(min_length=1, max_length=16)
    shunts: list[Shunt] = Field(max_length=128)
    probes: list[Probe] = Field(min_length=1, max_length=32)
    sweep: Sweep
    settings: MeshSettings = Field(default_factory=MeshSettings)

    @model_validator(mode="after")
    def topology(self) -> Self:
        p = self.plane
        outline = shp.Polygon(p.outline_mm)
        if not outline.is_valid or not outline.area or not outline.boundary.is_simple:
            raise ValueError("Provide one simple, nondegenerate polygon without self-intersections")
        # Reuse the existing network, port overlap and target-coverage checks.
        # The enclosing rectangle is used here only for input validation.
        x0, y0, x1, y1 = outline.bounds
        PdnTask.model_validate(
            {
                **self.model_dump(exclude={"settings"}),
                "format": "pcbphys.pdn/1",
                "plane": {
                    **p.model_dump(exclude={"outline_mm", "holes_mm"}),
                    "origin_mm": [x0, y0],
                    "size_mm": [x1 - x0, y1 - y0],
                },
            }
        )
        for port in self.ports:
            if not outline.covers(patch(port)):
                raise ValueError(f"Port {port.id} extends outside the common polygon")
        return self


class Variable(Spec):
    shunt: Name
    parameter: Literal["r_mohm", "l_nh", "c_nf"]


class Sensitivity(Spec):
    probe: Name
    fraction: float = Field(default=0.05, ge=0.001, le=0.2)
    variables: list[Variable] = Field(min_length=1, max_length=16)


class PlanesTask(Spec):
    format: Literal["pcbphys.planes/1"]
    pdn: Annotated[PdnTask | PolygonTask, Field(discriminator="format")]
    sensitivity: Sensitivity | None = None
    include_curves: bool = True

    @model_validator(mode="after")
    def references(self) -> Self:
        s = self.sensitivity
        if not s:
            return self
        if s.probe not in {p.id for p in self.pdn.probes}:
            raise ValueError("Unknown sensitivity probe")
        shunts = {b.id: b for b in self.pdn.shunts}
        seen = set()
        for v in s.variables:
            key = (v.shunt, v.parameter)
            if v.shunt not in shunts or key in seen:
                raise ValueError("Unknown or duplicate sensitivity variable")
            seen.add(key)
            branch = shunts[v.shunt]
            value = getattr(branch, v.parameter)
            if not value:
                raise ValueError("Relative perturbations require a present, strictly positive parameter")
            for sign in (-1, 1):
                Shunt.model_validate(
                    {**branch.model_dump(), v.parameter: value * (1 + sign * s.fraction)}
                )
        return self
