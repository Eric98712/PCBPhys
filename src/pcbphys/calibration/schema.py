"""Separate a frozen test plan from the measurements later used for fitting."""

from typing import Annotated, Literal, Self

from pydantic import Field, model_validator

from ..contract import digest
from ..physics.common import Hash, Record
from ..schema import Name, Spec

Number = Annotated[float, Field(ge=-1e12, le=1e12)]
Features = Annotated[dict[Name, Number], Field(min_length=1, max_length=16)]
Quantity = Literal[
    "resistance_mohm", "transfer_uohm", "flight_ps", "rise_k", "thermal_resistance_k_per_w"
]
Method = Literal["relative_scale", "additive_offset"]


class Protocol(Spec):
    board_family: Name
    source: Name
    instrument: Name
    calibration: Name
    fixture: Name
    conditions: Name
    model_revision: Name
    evidence: Literal["published", "local", "synthetic"]
    quantity: Quantity


class Specimen(Spec):
    id: Name
    group: Name
    role: Literal["fit", "holdout"]
    geometry_sha256: Hash
    prediction_sha256: Hash
    predicted: Number
    features: Features


class Plan(Spec):
    format: Literal["pcbphys.calibration.plan/1"]
    name: Name
    protocol: Protocol
    method: Method
    specimens: list[Specimen] = Field(min_length=3, max_length=2048)

    @model_validator(mode="after")
    def separate(self) -> Self:
        axes = set(self.specimens[0].features)
        groups, geometry, ids, predictions = {}, {}, set(), set()
        for s in self.specimens:
            if s.id in ids or s.prediction_sha256 in predictions:
                raise ValueError("Duplicate specimen or prediction. Put repeats under one specimen")
            if (
                groups.setdefault(s.group, s.role) != s.role
                or geometry.setdefault(s.geometry_sha256, s.role) != s.role
            ):
                raise ValueError(
                    "Keep each group and each physical geometry wholly on one side of the split"
                )
            if set(s.features) != axes:
                raise ValueError("Use identical design features and units for every specimen")
            if self.method == "relative_scale" and abs(s.predicted) < 1e-12:
                raise ValueError("Cannot calibrate a null with a relative scale")
            if self.protocol.quantity not in {"transfer_uohm", "rise_k"} and s.predicted <= 0:
                raise ValueError("Expected positive predictions for this quantity")
            ids.add(s.id)
            predictions.add(s.prediction_sha256)
        if list(groups.values()).count("fit") < 2 or "holdout" not in groups.values():
            raise ValueError("Require at least two fit groups and one untouched validation group")
        return self


class Measurements(Spec):
    specimen: Name
    raw_sha256: Hash
    readings: list[Number] = Field(min_length=1, max_length=256)
    uncertainty: float | None = Field(
        default=None,
        ge=0,
        le=1e12,
        description="Optional reported absolute uncertainty in the selected unit. Never inferred from scatter.",
    )


class CalibrationTask(Spec):
    format: Literal["pcbphys.calibration/1"]
    name: Name
    plan: Plan
    plan_sha256: Hash
    measurements: list[Measurements] = Field(min_length=3, max_length=2048)

    @model_validator(mode="after")
    def aligned(self) -> Self:
        if self.plan_sha256 != digest(self.plan.model_dump(mode="json")):
            raise ValueError("Frozen prediction plan changed")
        expected = {p.id for p in self.plan.specimens}
        if (
            len(self.measurements) != len(expected)
            or {v.specimen for v in self.measurements} != expected
        ):
            raise ValueError("Supply exactly one measurement record for each planned specimen")
        if self.plan.protocol.quantity not in {"transfer_uohm", "rise_k"} and any(
            min(x.readings) <= 0 for x in self.measurements
        ):
            raise ValueError("Expected positive measurements for this quantity")
        return self


class Stats(Spec):
    mae: float
    max_abs: float
    rmse: float
    bias: float
    mape_pct: float | None


class Evaluation(Spec):
    specimens: int
    groups: int
    readings: int
    before: Stats
    after: Stats


class Residual(Spec):
    id: Name
    group: Name
    role: Literal["fit", "holdout"]
    raw_sha256: Hash
    reading_count: int
    measured: float
    repeat_span: float
    uncertainty: float | None
    predicted: float
    adjusted: float
    before_error: float
    after_error: float
    in_domain: bool


class Estimate(Spec):
    method: Method
    parameter: float
    fit_sha256: Hash
    design_bounds: dict[Name, list[float]]
    leave_one_group_out: dict[Name, float]
    group_mean_t95: list[float] | None


class CalibrationResult(Record):
    format: Literal["pcbphys.calibration.result/1"]
    verdict: Literal["improved", "unchanged", "degraded", "abstain"]
    protocol: Protocol
    plan_sha256: Hash
    estimate: Estimate
    fit: Evaluation
    holdout: Evaluation
    residuals: list[Residual]
    reasons: list[str]
    automatic_application: Literal[False]
