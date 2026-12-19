"""Within-protocol, grouped residual calibration. No automatic change to solver inputs."""

from __future__ import annotations

from collections import defaultdict
from math import fsum, sqrt
from statistics import mean, stdev

from ..contract import digest
from ..physics import common
from .schema import CalibrationResult, CalibrationTask, Plan

__all__ = ["CalibrationTask", "Plan", "adjust", "code_hash", "freeze", "schema_for", "solve", "verify"]


def code_hash():
    return common.sources("calibration")


def schema_for(kind):
    return common.schema(kind, CalibrationTask, CalibrationResult)


def verify(report):
    common.verify(CalibrationResult, report, code_hash())


def freeze(plan):
    """Archive this plan before measuring. A hash alone cannot attest to its creation time."""
    data = common.validated(Plan, plan).model_dump(mode="json")
    return {"plan": data, "plan_sha256": digest(data)}


def _fit(plan, observations):
    values = defaultdict(list)
    training = []
    for x in plan.specimens:
        if x.role != "fit":
            continue
        entry = observations[x.id]
        y = mean(entry.readings)
        if plan.method == "relative_scale":
            if y * x.predicted <= 0:
                raise ValueError("A positive scale cannot correct a training-set polarity mismatch")
            values[x.group].append(y / x.predicted)
        else:
            values[x.group].append(y - x.predicted)
        training.append({"specimen": x.model_dump(), "observations": entry.model_dump()})
    means = {key: mean(row) for key, row in values.items()}
    beta = mean(means.values())
    loo = {key: mean(v for k, v in means.items() if k != key) for key in means}
    interval = None
    if len(means) >= 3:
        from scipy.stats import t

        half = float(t.ppf(0.975, len(means) - 1)) * stdev(means.values()) / sqrt(len(means))
        interval = [beta - half, beta + half]
    bounds = {}
    for name in plan.specimens[0].features:
        x = [row["specimen"]["features"][name] for row in training]
        bounds[name] = [min(x), max(x)]
    return {
        "parameter": beta,
        "method": plan.method,
        "leave_one_group_out": loo,
        "design_bounds": bounds,
        "group_mean_t95": interval,
        "fit_sha256": digest(
            {"protocol": plan.protocol.model_dump(), "method": plan.method, "training": training}
        ),
    }


def _inside(features, bounds):
    return set(features) == set(bounds) and all(
        lo <= features[name] <= hi for name, (lo, hi) in bounds.items()
    )


def _estimate(estimate, x):
    value = estimate["parameter"]
    return x * value if estimate["method"] == "relative_scale" else x + value


def _positive(quantity, value):
    return quantity in {"transfer_uohm", "rise_k"} or value > 0


def _stats(rows, column):
    e = [row[column] for row in rows]
    mape = None
    if all(abs(row["measured"]) >= 1e-12 for row in rows):
        mape = 100 * mean(abs(row[column] / row["measured"]) for row in rows)
    return {
        "mae": mean(map(abs, e)),
        "max_abs": max(map(abs, e)),
        "rmse": sqrt(fsum(v * v for v in e) / len(e)),
        "bias": mean(e),
        "mape_pct": mape,
    }


def _evaluation(rows):
    return {
        "specimens": len(rows),
        "groups": len({row["group"] for row in rows}),
        "readings": sum(row["reading_count"] for row in rows),
        "before": _stats(rows, "before_error"),
        "after": _stats(rows, "after_error"),
    }


def solve(task, *, base_dir="."):
    job = common.validated(CalibrationTask, task)
    plan = job.plan
    measurements = {x.specimen: x for x in job.measurements}
    estimate = _fit(plan, measurements)
    residuals, reasons = [], []
    for x in plan.specimens:
        obs = measurements[x.id]
        y = mean(obs.readings)
        adjusted = _estimate(estimate, x.predicted)
        inside = _inside(x.features, estimate["design_bounds"])
        if not inside:
            reasons.append(f"{x.id}: design outside fitted feature bounds")
        if not _positive(plan.protocol.quantity, adjusted):
            reasons.append(f"{x.id}: corrected value is not physical")
        if plan.method == "relative_scale" and y * x.predicted <= 0:
            reasons.append(f"{x.id}: holdout sign or zero mismatch")
        residuals.append(
            {
                "id": x.id,
                "group": x.group,
                "role": x.role,
                "raw_sha256": obs.raw_sha256,
                "reading_count": len(obs.readings),
                "measured": y,
                "repeat_span": max(obs.readings) - min(obs.readings),
                "uncertainty": obs.uncertainty,
                "predicted": x.predicted,
                "adjusted": adjusted,
                "before_error": x.predicted - y,
                "after_error": adjusted - y,
                "in_domain": inside,
            }
        )
    fit = _evaluation([x for x in residuals if x["role"] == "fit"])
    holdout = _evaluation([x for x in residuals if x["role"] == "holdout"])
    delta = holdout["after"]["mae"] - holdout["before"]["mae"]
    verdict = "unchanged" if delta == 0 else "improved" if delta < 0 else "degraded"
    validation = (
        {
            "published": "published_holdout_only",
            "local": "local_holdout_only",
            "synthetic": "not_established",
        }[plan.protocol.evidence]
        if not reasons
        else "not_established"
    )
    return common.finish(
        CalibrationResult,
        job,
        code_hash(),
        format="pcbphys.calibration.result/1",
        backend="python/grouped",
        hardware_validation=validation,
        status="abstain" if reasons else "ok",
        verdict="abstain" if reasons else verdict,
        protocol=plan.protocol.model_dump(),
        plan_sha256=job.plan_sha256,
        estimate=estimate,
        fit=fit,
        holdout=holdout,
        residuals=residuals,
        reasons=reasons,
        automatic_application=False,
    )


def adjust(task, *, protocol, features, predicted):
    """Explicit opt-in only. Re-evaluate the frozen data rather than trusting edited report fields."""
    from pydantic import TypeAdapter

    from .schema import Features, Number, Protocol

    report = solve(task)
    if report["verdict"] != "improved":
        raise ValueError("No demonstrated reduction of holdout MAE")
    if Protocol.model_validate(protocol).model_dump() != report["protocol"]:
        raise ValueError("Measurement protocol differs")
    estimate = report["estimate"]
    axes = TypeAdapter(Features).validate_python(features, strict=True)
    x = TypeAdapter(Number).validate_python(predicted, strict=True)
    if not _inside(axes, estimate["design_bounds"]):
        raise ValueError("Outside fitted feature bounds")
    y = _estimate(estimate, x)
    if not all(_positive(report["protocol"]["quantity"], v) for v in (x, y)) or (
        estimate["method"] == "relative_scale" and abs(x) < 1e-12
    ):
        raise ValueError("Invalid corrected observable")
    return y
