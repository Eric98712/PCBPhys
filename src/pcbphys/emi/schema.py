"""Prescribed uniform currents and free-space observations, SI units at the API boundary."""

from typing import Annotated, Literal, Self

import numpy as np
from pydantic import Field, model_validator

from ..bounce.schema import Coordinate, Waveform
from ..physics.common import Record
from ..schema import Name, Spec

Vertex = Annotated[list[Coordinate], Field(min_length=3, max_length=3)]
ObserverPoint = Annotated[
    list[Annotated[float, Field(ge=-1e9, le=1e9)]], Field(min_length=3, max_length=3)
]
Frequency = Annotated[float, Field(ge=1e3, le=1e11)]


class Tone(Spec):
    rms_a: float = Field(ge=0, le=1e5)
    phase_deg: float = Field(ge=-360, le=360)


class Tones(Spec):
    kind: Literal["phasors"]
    values: list[Tone] = Field(
        min_length=1, max_length=1024, description="One RMS phasor per requested frequency"
    )


class Periodic(Spec):
    kind: Literal["periodic"]
    waveform: Waveform

    @model_validator(mode="after")
    def continuous(self) -> Self:
        if self.waveform.points[0].current_a != self.waveform.points[-1].current_a:
            raise ValueError("One full period with equal endpoint currents is required")
        return self


class Emitter(Spec):
    id: Name
    source: Name
    kind: Literal["uniform_loop", "short_common_mode"]
    vertices_mm: list[Vertex] = Field(min_length=2, max_length=1025)
    drive: Annotated[Tones | Periodic, Field(discriminator="kind")]

    @model_validator(mode="after")
    def path(self) -> Self:
        path = np.array(self.vertices_mm)
        if np.any(np.linalg.norm(np.diff(path, axis=0), axis=1) < 1e-6):
            raise ValueError("Consecutive vertices must be separated by at least 1 nm")
        if self.kind == "short_common_mode":
            if len(path) != 2:
                raise ValueError("Specify one effective short common-mode current element")
        elif (
            len(path) < 4
            or not np.array_equal(path[0], path[-1])
            or len({tuple(v) for v in self.vertices_mm[:-1]}) != len(path) - 1
        ):
            raise ValueError("Provide a closed loop with distinct interior vertices and explicit return")
        return self


class Observer(Spec):
    id: Name
    at_mm: ObserverPoint
    limit_uv_m: float = Field(
        gt=0, le=1e12, description="Per-tone RMS vector field budget, not a regulatory limit"
    )


class EmiTask(Spec):
    format: Literal["pcbphys.emi/1"]
    name: Name
    environment: Literal["free_space"]
    aggregation: Literal["coherent", "upper_bound"]
    frequencies_hz: list[Frequency] = Field(min_length=1, max_length=1024)
    emitters: list[Emitter] = Field(min_length=1, max_length=32)
    observers: list[Observer] = Field(min_length=1, max_length=64)
    include_spectrum: bool = False

    @model_validator(mode="after")
    def consistent(self) -> Self:
        for items in (self.emitters, self.observers):
            if len({p.id for p in items}) != len(items):
                raise ValueError("Repeated emitter or observer ID")
        f = np.array(self.frequencies_hz)
        if np.any(np.diff(f) <= 0):
            raise ValueError("Frequencies must be strictly increasing")
        cost = 0
        for e in self.emitters:
            if e.drive.kind == "phasors":
                if len(e.drive.values) != len(f):
                    raise ValueError("Expected one RMS phasor per frequency")
            else:
                points = e.drive.waveform.points
                order = f * (points[-1].time_ns * 1e-9)
                if (
                    np.any(np.abs(order - np.rint(order)) > 1e-7)
                    or order.min() < 1 - 1e-7
                    or order.max() > 1e6
                ):
                    raise ValueError("Only positive integer harmonics up to order 1000000 are supported")
                cost += len(points)
            cost += len(e.vertices_mm) * len(self.observers)
        if cost * len(f) > 4_000_000:
            raise ValueError("Split the radiation sweep into smaller batches")
        return self


class EmitterInfo(Spec):
    id: Name
    kind: Literal["uniform_loop", "short_common_mode"]
    centre_mm: Vertex
    length_mm: float
    vector_area_mm2: Annotated[list[float], Field(min_length=3, max_length=3)] | None
    max_length_in_wavelengths: float


class Contribution(Spec):
    emitter: Name
    centre_mm: Vertex
    rms_a: float
    rms_uv_m: float


class Spectrum(Spec):
    rms_uv_m: list[float]
    bound_uv_m: list[float]
    real_uv_m: list[list[float]]
    imag_uv_m: list[list[float]]


class Peak(Spec):
    observer: Name
    at_mm: ObserverPoint
    frequency_hz: float
    rms_uv_m: float
    bound_uv_m: float
    screened_uv_m: float
    limit_uv_m: float
    margin_db: float | None
    contributions: list[Contribution]
    spectrum: Spectrum | None


class Marker(Spec):
    kind: Literal["radiation_risk"]
    emitter: Name
    centre_mm: Vertex
    observer: Name
    frequency_hz: float
    screened_uv_m: float
    limit_uv_m: float


class EmiQuality(Spec):
    passed: bool
    reasons: list[str]
    min_distance_in_wavelengths: float
    max_length_in_wavelengths: float


class EmiResult(Record):
    format: Literal["pcbphys.emi.result/1"]
    verdict: Literal["within_budget", "risk", "abstain"]
    aggregation: Literal["coherent", "upper_bound"]
    compliance: Literal["not_assessed"]
    quality: EmiQuality
    frequencies_hz: list[float]
    emitters: list[EmitterInfo]
    peaks: list[Peak]
    markers: list[Marker]
