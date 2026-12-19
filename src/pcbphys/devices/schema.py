"""Versioned passive equivalent circuits with explicit inclusion boundaries."""

from __future__ import annotations

from itertools import pairwise
from typing import Annotated, Literal, Self

from pydantic import Field, model_validator

from ..physics.common import Hash, Record
from ..schema import Name, Spec

Value = Annotated[float, Field(ge=0, le=1e12)]
Temp = Annotated[float, Field(ge=-273.15, le=1000)]
Bias = Annotated[float, Field(ge=-1e6, le=1e6)]
Frequency = Annotated[float, Field(ge=0, le=1e12)]
Kind = Literal["dc_resistor", "series_rl", "series_rlc", "parallel_rc"]
PARAMETERS = {
    "dc_resistor": {"r_ohm": (1e-12, 1e9)},
    "series_rl": {"r_mohm": (1e-4, 1e9), "l_nh": (0, 1e6)},
    "series_rlc": {"r_mohm": (1e-4, 1e9), "l_nh": (0, 1e6), "c_nf": (1e-6, 1e10)},
    "parallel_rc": {"r_ohm": (0.01, 1e10), "c_pf": (1e-12, 1e6)},
}


class Range(Spec):
    nominal: Value
    low: Value
    high: Value

    @model_validator(mode="after")
    def order(self) -> Self:
        if not self.low <= self.nominal <= self.high:
            raise ValueError("Nominal parameter must be within the inclusive interval")
        return self


class Domain(Spec):
    min_hz: Frequency
    max_hz: Frequency
    min_temp_c: Temp
    max_temp_c: Temp
    min_bias_v: Bias
    max_bias_v: Bias

    @model_validator(mode="after")
    def order(self) -> Self:
        if (
            self.min_hz > self.max_hz
            or self.min_temp_c > self.max_temp_c
            or self.min_bias_v > self.max_bias_v
        ):
            raise ValueError("Reversed device operating domain")
        return self


class Device(Spec):
    format: Literal["pcbphys.device/1"]
    id: Name
    revision: Name
    package: Name
    kind: Kind
    pins: list[Name] = Field(min_length=2, max_length=2)
    reference_plane: Literal["component_pins", "mounted_port"]
    origin: Literal[
        "illustrative", "published_nominal", "local_measurement", "user_assumption", "vendor_data"
    ]
    source: Name
    data_sha256: Hash | None = None
    parameters: dict[Name, Range]
    domain: Domain
    exclusions: list[Name] = Field(min_length=1, max_length=16)

    @model_validator(mode="after")
    def physical(self) -> Self:
        if self.pins[0] == self.pins[1]:
            raise ValueError("A device needs two distinct terminals")
        expected = PARAMETERS[self.kind]
        if set(expected) != set(self.parameters):
            raise ValueError(f"Expected exactly {sorted(expected)} for {self.kind}")
        for k, (lo, hi) in expected.items():
            p = self.parameters[k]
            if not lo <= p.low <= p.high <= hi:
                raise ValueError(f"Unsupported range for {k}, expected {lo} to {hi}")
        if self.kind == "dc_resistor" and self.domain.max_hz != 0:
            raise ValueError("A DC nominal resistance cannot stand in for an RF model")
        if self.kind == "series_rlc" and self.domain.min_hz <= 0:
            raise ValueError("Exclude DC from finite series capacitor impedance")
        if self.origin in {"local_measurement", "vendor_data"} and self.data_sha256 is None:
            raise ValueError("Identify the original measurement or vendor data by SHA-256")
        return self


class Mounting(Spec):
    source: Name
    r_mohm: float = Field(ge=0, le=1e9)
    l_nh: float = Field(ge=0, le=1e6)


class DeviceTask(Spec):
    format: Literal["pcbphys.devices/1"]
    name: Name
    model: Name | Device
    temperature_c: Temp
    bias_v: Bias
    frequencies_hz: list[Frequency] = Field(min_length=1, max_length=4096)
    mounting: Mounting | None = None
    corners: bool = False

    @model_validator(mode="after")
    def increasing(self) -> Self:
        f = self.frequencies_hz
        if any(a >= b for a, b in pairwise(f)):
            raise ValueError("Frequencies must be strictly increasing")
        return self


class Variant(Spec):
    label: Name
    effective_parameters: dict[Name, float]
    z_real_ohm: list[float]
    z_imag_ohm: list[float]
    series_resonance_hz: float | None
    in_band_resonance: bool


class DeviceResult(Record):
    format: Literal["pcbphys.devices.result/1"]
    model: Device
    model_sha256: Hash
    frequencies_hz: list[float]
    temperature_c: float
    bias_v: float
    mounting: Mounting | None
    reasons: list[str]
    variants: list[Variant]
    scope: Literal["discrete_scenarios_only"]
