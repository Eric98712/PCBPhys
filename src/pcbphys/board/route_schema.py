"""Explicit contracts for trace screening and optional, conditional circuit reduction."""

from __future__ import annotations

from typing import Annotated, Literal, Self

from pydantic import Field, model_validator

from ..schema import Name, Spec
from ..si.schema import Broadband, Er, Lossless, Resistance, Settings, Sweep, Width


class PadLoad(Spec):
    kind: Literal["open", "shunt"]
    resistance_ohm: float | None = Field(default=None, ge=0.01, le=1e10)
    capacitance_pf: float = Field(default=0.0, ge=0, le=1e6)

    @model_validator(mode="after")
    def labelled(self) -> Self:
        if (self.kind == "open") != (self.resistance_ohm is None and self.capacitance_pf == 0):
            raise ValueError("Use open for no load, or shunt for parallel R and/or C")
        return self


class ViaPi(Spec):
    """Incremental discontinuity between two trace centreline taps, including the return."""

    series_ohm: float = Field(ge=0, le=1e5)
    series_nh: float = Field(gt=0, le=1e5)
    total_shunt_pf: float = Field(gt=0, le=1e5, description="Half goes on each side")
    valid_to_hz: float = Field(gt=0, le=1e12)
    source: Name


class RouteCircuit(Spec):
    model: Literal["ideal_junction_tree"]
    ports: list[Name] = Field(min_length=2, max_length=2, description="Ordered physical SMD pad IDs")
    loads: dict[Name, PadLoad] = Field(default_factory=dict, max_length=128)
    vias: dict[Name, ViaPi] = Field(default_factory=dict, max_length=128)
    source: Name = Field(description="Basis for ideal pads, corners, tees and loads")

    @model_validator(mode="after")
    def terminals(self) -> Self:
        if len(set(self.ports)) != 2 or set(self.ports) & self.loads.keys():
            raise ValueError("Two distinct ports are required. Loads apply only to other pads")
        return self


class BarrelProbe(Spec):
    """Select a vertical interval. The solver must find all direct returns there."""

    via_id: Name
    reference_layers: list[int | Name] = Field(min_length=2, max_length=2)
    drill_basis: Literal["finished", "tool"]
    plating_um: float | None = Field(default=None, gt=0, le=300)

    @model_validator(mode="after")
    def hole(self) -> Self:
        if (self.drill_basis == "finished") != (self.plating_um is not None):
            raise ValueError("Supply plating_um exactly for a finished bore")
        if len(set(self.reference_layers)) != 2:
            raise ValueError("Select two distinct adjacent internal reference layers")
        return self


class RouteRequest(Spec):
    kind: Literal["route"]
    net: Name
    reference_net: Name
    clearance_mm: Width
    min_window_mm: float | None = Field(default=None, ge=1e-5, le=100000)
    max_windows: int = Field(default=64, ge=1, le=256)
    probe_offset_mm: float | None = Field(
        default=None,
        gt=0,
        le=100,
        description="Fixed distance on each via arm, or choose inside its usable interval",
    )
    reference_ohm: Resistance
    sweep: Sweep
    loss: Annotated[Lossless | Broadband, Field(discriminator="model")]
    side_er_by_layer: dict[Name, Er] = Field(
        default_factory=dict,
        max_length=32,
        description="Permittivity beside buried copper, keyed by saved layer name or decimal ID",
    )
    settings: Settings = Field(default_factory=Settings)
    barrels: list[BarrelProbe] = Field(default_factory=list, max_length=16)
    circuit: RouteCircuit | None = None

    @model_validator(mode="after")
    def different(self) -> Self:
        if self.net == self.reference_net:
            raise ValueError("Choose distinct signal and return nets")
        if len({(b.via_id, *b.reference_layers) for b in self.barrels}) != len(self.barrels):
            raise ValueError("Duplicate barrel interval")
        if self.sweep.points * self.max_windows > 262144:
            raise ValueError("Reduce max_windows or frequency points to at most 262144 local samples")
        return self
