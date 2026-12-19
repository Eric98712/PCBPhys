"""Explicit association of a predicted board and a four-port observation."""

from __future__ import annotations

from typing import Annotated, Literal, Self

from pydantic import Field, TypeAdapter, model_validator

from ..schema import Name, Spec
from ..si.schema import Resistance

Hash = Annotated[str, Field(pattern=r"^[a-f0-9]{64}$")]
Port = Literal["near1", "near2", "far1", "far2"]
Metric = Literal["next", "fext"]
Nonnegative = Annotated[float, Field(ge=0)]
Tolerance = Annotated[float, Field(ge=0, le=1)]
Bound = Annotated[float, Field(gt=0, le=1)]
Sign = Literal["lower", "higher"]
Interval = Annotated[list[float], Field(min_length=2, max_length=2)]


class Capture(Spec):
    path: Name = Field(description="Relative .s4p filename inside the manifest folder")
    sha256: Hash
    prediction_sha256: Hash = Field(description="result_sha256 from this exact coupling report")
    port_order: list[Port] = Field(
        min_length=4,
        max_length=4,
        description="Physical labels of file ports 1 through 4, in that order",
    )
    absolute_error: Bound | None = Field(
        description="Declared absolute amplitude uncertainty per sample. Use null if unknown."
    )

    @model_validator(mode="after")
    def check(self) -> Self:
        if len(set(self.port_order)) != 4:
            raise ValueError("Assign every single-ended port exactly once")
        name = self.path.replace("\\", "/")
        if (
            ":" in name
            or any(v in ("", ".", "..") for v in name.split("/"))
            or not name.lower().endswith(".s4p")
            or "\x00" in name
        ):
            raise ValueError("Use a relative .s4p path without traversal")
        return self


class Observation(Spec):
    format: Literal["pcbphys.s4p/1"]
    provenance: Literal["numerical", "measured"]
    source: Name
    calibration: Name
    reference_planes: Name
    uncertainty_source: Name
    reference_ohm: Resistance
    min_hz: Nonnegative
    max_hz: Nonnegative
    max_reciprocity_abs: Tolerance
    max_passivity_excess: Tolerance
    baseline: Capture
    candidate: Capture

    @model_validator(mode="after")
    def match(self) -> Self:
        if self.max_hz <= self.min_hz:
            raise ValueError("Expected an increasing band")
        if self.baseline.sha256 == self.candidate.sha256 or self.baseline.path == self.candidate.path:
            raise ValueError("Two distinct capture files are required")
        if self.baseline.prediction_sha256 == self.candidate.prediction_sha256:
            raise ValueError("Two distinct predictions are required")
        return self


class Peak(Spec):
    magnitude: Nonnegative
    frequency_hz: Nonnegative
    response_ri: Interval


class Side(Spec):
    predicted: Peak
    observed: Peak
    model_sensitivity_abs: Nonnegative
    observation_error_abs: Bound | None
    predicted_minus_observed_peak: float
    max_complex_difference_abs: Nonnegative
    max_magnitude_difference_abs: Nonnegative
    worst_complex_frequency_hz: Nonnegative
    matrix_max_complex_difference_abs: Nonnegative
    reciprocity_abs: Nonnegative
    sigma_max: Nonnegative
    passivity_excess: Nonnegative


class Checks(Spec):
    baseline: Side
    candidate: Side
    predicted_delta: float
    observed_delta: float
    observed_minus_predicted_delta: float
    predicted_interval: Interval
    observed_interval: Interval | None
    predicted_direction: Sign | None
    observed_direction: Sign | None
    nominal_same_direction_samples: int
    nominal_opposite_direction_samples: int
    nominal_unresolved_samples: int
    max_delta_difference_abs: Nonnegative


class Body(Spec):
    format: Literal["pcbphys.s4p.result/1"]
    specification: Observation
    metric: Metric
    frequency_hz: list[Nonnegative] = Field(min_length=2)
    hardware_validation: Literal["not_established"]
    provenance_verified: Literal[False]
    scope: str
    code_sha256: Hash
    diagnostics: Checks
    result_sha256: Hash


class Verdict(Spec):
    predicted_direction: Sign
    observed_direction: Sign
    comparison: Literal["consistent", "contradicted"]


class Resolved(Body):
    status: Literal["ok"]
    reasons: list[str] = Field(max_length=0)
    metrics: Verdict


class Refused(Body):
    status: Literal["abstain"]
    reasons: list[str] = Field(min_length=1)
    metrics: None


RESULT = TypeAdapter(Annotated[Resolved | Refused, Field(discriminator="status")])
