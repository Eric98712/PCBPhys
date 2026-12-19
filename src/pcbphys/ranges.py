"""Exact box extrema and cancellation-aware mesh checks for linear DC outputs."""

from __future__ import annotations

import math
from fractions import Fraction as Q
from typing import Annotated, Literal, Self

from pydantic import Field, model_validator

from .contract import digest
from .evaluate import Network
from .schema import Name, Spec

Interval = Annotated[list[float], Field(min_length=2, max_length=2)]


class RangeTarget(Spec):
    kind: Literal["observation", "kelvin_error"]
    id: Name
    limit_v: float | None = Field(default=None, ge=0)


class RangeSpec(Spec):
    format: Literal["pcbphys.dc.range/1"]
    currents_a: dict[Name, Interval] = Field(min_length=1, max_length=128)
    targets: list[RangeTarget] = Field(min_length=1, max_length=4096)

    @model_validator(mode="after")
    def intervals(self) -> Self:
        for name, (lo, hi) in self.currents_a.items():
            if lo > hi:
                raise ValueError(f"{name}: current interval is reversed")
        if len({(t.kind, t.id) for t in self.targets}) != len(self.targets):
            raise ValueError("Duplicate target kind and id")
        return self


def _as_float(x: Q) -> float:
    value = float(x)
    if not math.isfinite(value) or (not value and x):
        raise ArithmeticError("Range result is outside floating-point range")
    return value


def _dot(row, current):
    return sum((v * i for v, i in zip(row, current, strict=True)), Q(0))


def _extrema(row, box):
    low = [l if v >= 0 else u for v, (l, u) in zip(row, box, strict=True)]
    high = [u if v >= 0 else l for v, (l, u) in zip(row, box, strict=True)]
    return (_dot(row, low), low), (_dot(row, high), high)


def _signed_excess(h, d, box, absolute, relative):
    """Maximize d·I - a ||I||₁ - r |h·I|, including interior cancellation.

    Minimize a convex piecewise-linear dual over [-r,r]. Split each interval
    into negative and positive parts. Each contributes one slope jump, at most.
    All arithmetic here uses exact ratios of the input binary floats.
    """
    slope = Q(0)
    events = []
    for v, delta, (lo, hi) in zip(h, d, box, strict=True):
        if not v:
            continue
        for sign, l, u in ((-1, min(lo, 0), min(hi, 0)), (1, max(lo, 0), max(hi, 0))):
            # Right derivative at the left end. If tied, take the larger slope.
            q = delta - sign * absolute
            at_start = q + relative * v
            slope += -v * (u if at_start > 0 or (not at_start and v < 0) else l)
            if l != u:
                point = q / v
                if -relative < point < relative:
                    events.append((point, abs(v) * (u - l)))
    lam = -relative
    if slope < 0:
        for point, jump in sorted(events):
            slope += jump
            if slope >= 0:
                lam = point
                break
        else:
            lam = relative

    # Recover a primal witness. At a kink all convex combinations of the
    # maximizing endpoints are admissible. Move h·I towards zero as far as
    # possible while staying in those intervals, checking the dual identity.
    lower, upper = [], []
    dual = Q(0)
    for v, delta, (lo, hi) in zip(h, d, box, strict=True):
        possibilities = (lo, hi, Q(0)) if lo < 0 < hi else (lo, hi)
        scores = [((delta - lam * v) * x - absolute * abs(x), x) for x in possibilities]
        best = max(scores)[0]
        dual += best
        tied = [x for value, x in scores if value == best]
        lower.append(min(tied) if v >= 0 else max(tied))
        upper.append(max(tied) if v >= 0 else min(tied))
    missing = -_dot(h, lower)
    for i, v in enumerate(h):
        if missing <= 0:
            break
        if v:
            shift = min(missing, v * (upper[i] - lower[i]))
            lower[i] += shift / v
            missing -= shift
    optimum = _dot(d, lower) - absolute * sum(map(abs, lower)) - relative * abs(_dot(h, lower))
    if optimum != dual:
        raise ArithmeticError("Mesh range primal/dual mismatch")
    return optimum, lower


def _max_excess(h, d, box, absolute, relative):
    return max(
        (_signed_excess(h, [sign * x for x in d], box, absolute, relative) for sign in (1, -1)),
        key=lambda pair: pair[0],
    )


def _target_rows(report, network, target):
    if target.id not in network.observations:
        raise ValueError(f"Unknown observation {target.id!r}")
    i = network.observations.index(target.id)
    if target.kind == "observation":
        rows = (network.h_ohm[i].tolist(), network.delta_h_ohm[i].tolist())
    else:
        key = "kelvin_error_ohm_per_drive"
        if not report["observations"][i].get("kelvin"):
            raise ValueError(f"{target.id}: no Kelvin reference")
        rows = []
        for data in (report, report["mesh_delta"]):
            mapping = data.get(key)
            row = mapping.get(target.id) if isinstance(mapping, dict) else None
            if (
                not isinstance(row, list)
                or len(row) != len(network.ports)
                or any(type(x) not in (int, float) or not math.isfinite(x) for x in row)
            ):
                raise ValueError(f"{target.id}: invalid or missing Kelvin transfer row")
            rows.append(row)
    return tuple([Q(x) for x in row] for row in rows)


def evaluate_ranges(report: dict, spec: RangeSpec | dict) -> dict:
    """Use a numerically accepted fixed board. Budgets are separate from mesh gates."""
    network = Network.from_report(report)
    spec = RangeSpec.model_validate(spec.model_dump() if isinstance(spec, RangeSpec) else spec)
    if set(spec.currents_a) != set(network.ports):
        raise ValueError("currents_a must specify every drive port exactly once")
    box = [tuple(map(Q, spec.currents_a[p])) for p in network.ports]
    absolute = Q(network.absolute_tolerance_ohm)
    relative = Q(network.relative_tolerance)

    def named(x):
        return dict(zip(network.ports, map(_as_float, x), strict=True))

    results = []
    reasons = []
    for target in spec.targets:
        h, delta = _target_rows(report, network, target)
        (low, xlow), (high, xhigh) = _extrema(h, box)
        worst = max(abs(low), abs(high))
        coarse = max(abs(v) for v, _ in _extrema([v - d for v, d in zip(h, delta, strict=True)], box))
        change = max(abs(v) for v, _ in _extrema(delta, box))
        excess, witness = _max_excess(h, delta, box, absolute, relative)
        budget = None
        if target.limit_v is not None:
            limit = Q(target.limit_v)
            if max(worst, coarse) <= limit:
                budget = "within"
            elif min(worst, coarse) > limit:
                budget = "exceeded"
            else:
                budget = "disagreement"
        if excess > 0:
            reasons.append(f"{target.kind}/{target.id}: mesh_change_exceeds_tolerance")
        results.append(
            {
                **target.model_dump(),
                "min_v": _as_float(low),
                "max_v": _as_float(high),
                "min_currents_a": named(xlow),
                "max_currents_a": named(xhigh),
                "worst_abs_v": _as_float(worst),
                "coarse_worst_abs_v": _as_float(coarse),
                "max_mesh_change_v": _as_float(change),
                "max_mesh_excess_v": _as_float(excess),
                "mesh_witness_a": named(witness),
                "mesh_passed": excess <= 0,
                "budget": budget,
            }
        )
    return {
        "format": "pcbphys.dc.range.result/1",
        "status": "abstain" if reasons else "ok",
        "scope": "selected_linear_outputs_on_two_discrete_meshes",
        "result_sha256": report["result_sha256"],
        "range_sha256": digest(spec.model_dump()),
        "currents_a": spec.currents_a,
        "targets": results,
        "reasons": reasons,
    }
