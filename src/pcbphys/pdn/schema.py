"""Dimensioned, passive plane-pair jobs. No default component or stackup guesses."""

from __future__ import annotations

from itertools import pairwise
from math import log10
from pathlib import Path
from typing import Annotated, Literal, Self

from pydantic import Field, model_validator

from ..contract import decode
from ..schema import Name, Spec

Size = Annotated[float, Field(ge=0.005, le=1500)]
Pair = Annotated[list[Size], Field(min_length=2, max_length=2)]
Position = Annotated[float, Field(ge=-1e5, le=1e5)]
XY = Annotated[list[Position], Field(min_length=2, max_length=2)]
Frequency = Annotated[float, Field(ge=1, le=1e10)]
Impedance = Annotated[float, Field(ge=1e-6, le=1e10)]


class Plane(Spec):
    """Coincident, unperforated rectangles with a homogeneous dielectric."""

    power_net: Name
    return_net: Name
    layers: list[Name] = Field(min_length=2, max_length=2)
    origin_mm: XY
    size_mm: Pair
    dielectric_mm: float = Field(ge=0.005, le=5)
    er: float = Field(ge=1, le=30)
    tan_delta: float = Field(ge=0, le=0.2)
    copper_um: list[Annotated[float, Field(ge=1, le=1000)]] = Field(min_length=2, max_length=2)
    rho_ohm_m: float = Field(ge=1e-10, le=1e-5)
    source: Name

    @model_validator(mode="after")
    def distinct(self) -> Self:
        if self.power_net == self.return_net or self.layers[0] == self.layers[1]:
            raise ValueError("Select distinct power/return nets and corresponding layers")
        return self


class Port(Spec):
    id: Name
    at_mm: XY = Field(description="Centre of a uniform projected current/voltage port")
    size_mm: Pair


class Shunt(Spec):
    id: Name
    port: Name
    kind: Literal["source", "decap"]
    r_mohm: float = Field(ge=1e-4, le=1e9, description="Total including mounting/contact resistance")
    l_nh: float = Field(ge=0, le=1e6, description="Total series inductance including mounting")
    c_nf: float | None = Field(default=None, ge=1e-6, le=1e10)
    source: Name

    @model_validator(mode="after")
    def circuit(self) -> Self:
        if (self.kind == "decap") != (self.c_nf is not None):
            raise ValueError("A decap is a series RLC. A source is a source-off series RL")
        return self


class Target(Spec):
    hz: Frequency
    mohm: Impedance


class Probe(Spec):
    id: Name
    drive: Name
    observe: Name
    target_mohm: Impedance | list[Target] | None = None
    budget_mv: float | None = Field(default=None, ge=1e-6, le=1e6)
    step_a: float | None = Field(default=None, ge=1e-6, le=1e6)

    @model_validator(mode="after")
    def budget(self) -> Self:
        if self.target_mohm is None:
            if self.budget_mv is None or self.step_a is None:
                raise ValueError("Provide a target_mohm or both budget_mv and step_a")
        elif self.budget_mv is not None or self.step_a is not None:
            raise ValueError("Choose a direct target or a budget, not both")
        if isinstance(self.target_mohm, list):
            curve = self.target_mohm
            if not 2 <= len(curve) <= 64 or any(b.hz <= a.hz * (1 + 1e-9) for a, b in pairwise(curve)):
                raise ValueError("A target curve requires 2–64 distinct, increasing frequency knots")
        return self


class Sweep(Spec):
    start_hz: Frequency
    stop_hz: Frequency
    points_per_decade: int = Field(default=64, ge=16, le=256)

    @model_validator(mode="after")
    def increasing(self) -> Self:
        if self.stop_hz < self.start_hz * 1.00001:
            raise ValueError("Use a nonzero frequency band, with stop_hz above start_hz")
        if self.points_per_decade * log10(self.stop_hz / self.start_hz) > 1600:
            raise ValueError("Split the band or reduce points_per_decade (up to 1600 base intervals)")
        return self


class Settings(Spec):
    modes: int = Field(default=384, ge=16, le=1536, description="Highest index on the longer axis")
    peak_rtol: float = Field(default=0.005, ge=1e-6, le=0.05)


class PdnTask(Spec):
    format: Literal["pcbphys.pdn/1"]
    name: Name
    plane: Plane
    ports: list[Port] = Field(min_length=1, max_length=16)
    shunts: list[Shunt] = Field(max_length=128)
    probes: list[Probe] = Field(min_length=1, max_length=32)
    sweep: Sweep
    settings: Settings = Field(default_factory=Settings)

    @model_validator(mode="after")
    def topology(self) -> Self:
        for group in (self.ports, self.shunts, self.probes):
            if len({item.id for item in group}) != len(group):
                raise ValueError("IDs must be unique within ports, shunts and probes respectively")
        ports = {p.id for p in self.ports}
        for i, p in enumerate(self.ports):
            for d in (0, 1):
                x = p.at_mm[d] - self.plane.origin_mm[d]
                if min(x, self.plane.size_mm[d] - x) < p.size_mm[d] / 2 - 1e-10:
                    raise ValueError(f"Port {p.id} extends outside the plane pair")
            for q in self.ports[:i]:
                if all(
                    abs(x - y) < (a + b) / 2 - 1e-10
                    for x, y, a, b in zip(p.at_mm, q.at_mm, p.size_mm, q.size_mm)
                ):
                    raise ValueError(f"Overlapping ports {q.id}/{p.id}. Share one ID for a common port")
        for branch in self.shunts:
            if branch.port not in ports:
                raise ValueError(f"Unknown shunt port {branch.port}")
        for probe in self.probes:
            if {probe.drive, probe.observe} - ports:
                raise ValueError(f"Unknown drive or observation port for {probe.id}")
            curve = probe.target_mohm
            if isinstance(curve, list) and (
                curve[0].hz > self.sweep.start_hz or curve[-1].hz < self.sweep.stop_hz
            ):
                raise ValueError(f"The target curve for {probe.id} must cover the sweep")
        return self


def load_task(path: str | Path) -> PdnTask:
    return PdnTask.model_validate(decode(Path(path).read_bytes()))
