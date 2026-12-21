"""Explicit contracts for trace screening and optional, conditional circuit reduction."""

from __future__ import annotations

from typing import Annotated, Literal, Self

from pydantic import ConfigDict, Field, model_serializer, model_validator

from ..coupling.schema import Controls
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
    auto_via_model: bool = Field(
        default=False, description="Estimate missing via cards from saved geometry, at most 1 GHz"
    )
    auto_via_plating_um: float = Field(
        default=20.0, gt=0, le=300, description="Assumed radial plating; saved drill is a finished bore"
    )
    auto_via_max_return_mm: float = Field(default=5.0, gt=0, le=5)
    source: Name = Field(description="Basis for ideal pads, corners, tees and loads")

    @model_validator(mode="after")
    def terminals(self) -> Self:
        if len(set(self.ports)) != 2 or set(self.ports) & self.loads.keys():
            raise ValueError("Two distinct ports are required. Loads apply only to other pads")
        return self


class PairCircuit(Spec):
    """A point-to-point differential channel with automatic paired via estimates."""

    model: Literal["differential_pair"] = "differential_pair"
    ports: list[Name] = Field(
        min_length=4,
        max_length=4,
        json_schema_extra={"uniqueItems": True},
        description="Physical SMD pad IDs in P_near, N_near, P_far, N_far order",
    )
    auto_via_model: bool = True
    auto_via_plating_um: float = Field(default=20.0, gt=0, le=300)
    auto_via_max_return_mm: float = Field(default=5.0, gt=0, le=5)
    source: Name = "Ideal pad centres and bends, symmetric quasi-static via pairs"

    @model_validator(mode="after")
    def terminals(self) -> Self:
        if len(set(self.ports)) != 4:
            raise ValueError("Four distinct differential channel ports are required")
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


class PairSettings(Spec):
    max_gap_mm: Width = 1.0
    max_via_spacing_mm: Width = 2.0
    max_return_mm: Width = 5.0
    max_skew_mm: float | None = Field(default=None, ge=0)
    max_skew_ps: float | None = Field(default=None, ge=0)


class CrosstalkSettings(Spec):
    max_gap_mm: Width = 1.0
    settings: Controls = Field(default_factory=Controls)


class RouteRequest(Spec):
    model_config = ConfigDict(
        json_schema_extra={
            "oneOf": [
                {
                    "required": ["net"],
                    "properties": {
                        "net": {"type": "string"},
                        "nets": {"type": "null"},
                        "pair": {"type": "null"},
                        "circuit": {"properties": {"ports": {"maxItems": 2}}},
                    },
                },
                {
                    "required": ["nets"],
                    "properties": {
                        "nets": {"type": "array", "uniqueItems": True},
                        "net": {"type": "null"},
                        "circuit": {"properties": {"ports": {"minItems": 4}}},
                        "barrels": {"maxItems": 0},
                        "crosstalk": {"type": "null"},
                    },
                },
            ]
        }
    )

    kind: Literal["route"]
    net: Name | None = None
    nets: list[Name] | None = Field(default=None, min_length=2, max_length=2, description="P, N")
    pair: PairSettings | None = None
    crosstalk: CrosstalkSettings | None = None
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
    circuit: RouteCircuit | PairCircuit | None = None

    @model_serializer(mode="wrap")
    def _serialize_route(self, wrap):
        # Keep existing single-ended specifications and input digests stable.
        data = wrap(self)
        for key in ("net", "nets", "pair", "crosstalk"):
            if data.get(key) is None:
                data.pop(key, None)
        return data

    @model_validator(mode="after")
    def different(self) -> Self:
        if (self.net is None) == (self.nets is None):
            raise ValueError("Choose either net or the two differential nets")
        if self.nets:
            if isinstance(self.circuit, RouteCircuit) or self.barrels or self.crosstalk:
                raise ValueError("Two-port circuits, barrels and crosstalk require a single net")
            if self.pair is None:
                self.pair = PairSettings()
        elif self.pair or isinstance(self.circuit, PairCircuit):
            raise ValueError("Pair settings and four-port circuits require two nets")
        if self.crosstalk and not isinstance(self.loss, Lossless):
            raise ValueError("Local four-port crosstalk requires lossless lines")
        signals = self.nets or [self.net]
        if len({*signals, self.reference_net}) != len(signals) + 1:
            raise ValueError("Choose distinct signal and return nets")
        if len({(b.via_id, *b.reference_layers) for b in self.barrels}) != len(self.barrels):
            raise ValueError("Duplicate barrel interval")
        if self.sweep.points * self.max_windows > 262144:
            raise ValueError("Reduce max_windows or frequency points to at most 262144 local samples")
        return self
