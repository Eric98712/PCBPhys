"""Conservative worst-case voltage budgets from saved energy enclosures."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from itertools import product

import numpy as np

from ._intervals import VoltageIntervals, evaluate_intervals, normalize_currents, quadratic, safe_pair
from .contract import digest
from .evaluate import _matrix
from .ranges import RangeSpec
from .schema import Settings


def _column_extrema(c, d, box, *, tolerances=None):
    """Bounds for max |h I| for all h consistent with one energy enclosure.

    For up to twelve variable currents use the vertices, where the maximum
    of any fixed linear form's magnitude is attained. Otherwise use row-wise
    Cauchy-Schwarz and two feasible witnesses for the lower bound.
    """
    a, b = box.T
    free = a != b
    if free.sum() <= 12:
        current = np.array(list(product(*[(lo, hi) if lo != hi else (lo,) for lo, hi in box])))
        method = "corners"
    else:
        current = np.array([np.where(c >= 0, b, a), np.where(c >= 0, a, b)])
        method = "separable_upper_bound"
    value = current @ c
    # Scaling only the involved currents avoids a distant, disconnected
    # circuit setting the floating-point scale of a tiny observation.
    active = (np.diag(d) != 0) | (c != 0)
    unit, scale = normalize_currents(current * active)
    variance = quadratic(unit, d)
    if np.any(variance < -8 * (len(c) + 1) * np.finfo(float).eps * quadratic(np.abs(unit), np.abs(d))):
        raise ArithmeticError("Negative voltage uncertainty energy")
    radius = np.sqrt(np.maximum(variance, 0.0)) * scale
    signed = safe_pair(value, radius)
    lower = np.maximum(0.0, np.abs(value) - radius)
    lower_index = int(np.argmax(lower))
    if method == "corners":
        lower_signed = float(np.min(signed[:, 0]))
        upper_signed = float(np.max(signed[:, 1]))
    else:
        r = np.sqrt(np.maximum(np.diag(d), 0.0))
        lower_signed = float(np.minimum(a * c - np.abs(a) * r, b * c - np.abs(b) * r).sum())
        upper_signed = float(np.maximum(a * c + np.abs(a) * r, b * c + np.abs(b) * r).sum())
    result = {
        "method": method,
        "evaluated_currents": len(current),
        "signed_outer_interval_v": [lower_signed, upper_signed],
        "worst_abs_interval_v": [float(lower[lower_index]), max(abs(lower_signed), abs(upper_signed))],
        "witness_interval_v": [
            float(value[lower_index] - radius[lower_index]),
            float(value[lower_index] + radius[lower_index]),
        ],
    }
    if tolerances is not None:
        # The full width is convex, but subtracting the current-dependent
        # tolerance need not preserve convexity. Compare an upper bound on
        # all widths to a separate lower bound on every allowed tolerance.
        # A failed sufficient condition alone is *not* a violation.
        absolute, relative = tolerances
        l1_min = np.maximum(0.0, np.maximum(a, -b)).sum()
        min_voltage = max(0.0, lower_signed, -upper_signed)
        floor = float(absolute * l1_min + relative * min_voltage)
        width = 2 * (np.max(radius) if method == "corners" else np.maximum(np.abs(a), np.abs(b)) @ r)
        allowed = absolute * np.abs(current).sum(axis=1) + relative * np.abs(value)
        worst = int(np.argmax(2 * radius - allowed))
        if not np.isfinite([floor, width]).all() or not np.isfinite(allowed).all():
            raise ArithmeticError("Non-finite voltage tolerance")
        failed = 2 * radius[worst] > allowed[worst]
        result["width_check"] = {
            "status": "counterexample" if failed else ("within" if width <= floor else "undetermined"),
            "max_width_upper_v": float(width),
            "min_tolerance_lower_v": floor,
            "counterexample_a": current[worst].tolist() if failed else None,
        }
    return result, current[lower_index]


def _check_header(enclosure):
    if not isinstance(enclosure, dict) or enclosure.get("format") != "pcbphys.dc.enclosure/1":
        raise ValueError("Expected pcbphys.dc.enclosure/1")
    if enclosure.get("enclosure_sha256") != digest(
        {k: v for k, v in enclosure.items() if k != "enclosure_sha256"}
    ):
        raise ValueError("Enclosure digest mismatch")
    if (
        enclosure.get("method") not in ("p1_hybrid_rt0", "p2_hybrid_bdm1")
        or enclosure.get("scope") != "specified_continuum_sheet_and_shell_model_floating_point"
        or enclosure.get("status") not in {"ok", "abstain"}
    ):
        raise ValueError("Unsupported enclosure method, model or status")
    prov = enclosure["provenance"]
    for key in ("input_sha256", "geometry_sha256", "code_sha256", "protocol_sha256"):
        if not isinstance(prov.get(key), str) or not re.fullmatch("[0-9a-f]{64}", prov[key]):
            raise ValueError(f"Invalid {key}")
    if digest(enclosure["protocol"]) != prov["protocol_sha256"]:
        raise ValueError("Enclosure protocol digest mismatch")


def _validated(enclosure):
    _check_header(enclosure)
    if (
        enclosure.get("status") != "ok"
        or enclosure.get("available") is not True
        or enclosure.get("reasons") != []
        or enclosure.get("base_reasons") != []
        or enclosure.get("unavailable_point_observations") != []
    ):
        raise ValueError("A successful enclosure report is required")
    fields = (
        "max_primal_residual_a",
        "max_integrated_flux_residual_a",
        "hypercircle_mismatch_normalized",
    )
    checks = enclosure["checks"]
    stages = [checks]
    if enclosure["method"] == "p2_hybrid_bdm1":
        fields += ("max_hybrid_residual_a", "max_cell_divergence_error_a")
        steps = enclosure.get("adaptive_steps")
        history = checks.get("refinement")
        if (
            type(steps) is not int
            or not 0 <= steps <= 12
            or enclosure.get("extra_levels") != 0
            or not isinstance(history, list)
            or not 1 <= len(history) <= steps + 1
            or checks.get("completed_steps") != len(history) - 1
            or not all(isinstance(h, dict) for h in history)
            or any(checks.get(k) != v for k, v in history[-1].items())
        ):
            raise ValueError("Invalid adaptive refinement history")
        stages.extend(history)
    for stage in stages:
        for field in fields:
            v = stage[field]
            if type(v) not in (int, float) or not 0 <= v <= 1e-7:
                raise ValueError(f"Failed enclosure check {field}")
    labels = [(c["kind"], c["id"]) for c in enclosure["columns"]]
    n = len(labels)
    if not 1 <= n <= 256 or len(set(labels)) != n:
        raise ValueError("Invalid enclosure column layout")
    ports = [name for kind, name in labels if kind == "port"]
    if not ports or labels[: len(ports)] != [("port", k) for k in ports]:
        raise ValueError("Invalid drive order")
    protocol = enclosure["protocol"]
    if ports != [p["id"] for p in protocol["ports"]]:
        raise ValueError("Enclosure drive order disagrees with protocol")
    obs = [o for o in protocol["observations"] if ("observation", o["id"]) in labels]
    expected = [("observation", o["id"]) for o in obs]
    expected += [("kelvin_error", o["id"]) for o in obs if o["kelvin"]]
    if labels[len(ports) :] != expected:
        raise ValueError("Enclosure observations disagree with protocol")
    lo, hi = (_matrix(enclosure[key]) for key in ("lower_ohm", "upper_ohm"))
    for m in (lo, hi):
        if m.shape != (n, n) or not np.isfinite(m).all() or not np.array_equal(m, m.T):
            raise ValueError("Invalid matrix in enclosure")
    if (np.diag(hi)[: len(ports)] <= 0).any() or (np.diag(hi - lo) < 0).any():
        raise ValueError("Invalid diagonal in energy bounds")
    scale = max(np.diag(hi))
    if (
        np.linalg.eigvalsh(lo).min() < -1e-12 * scale
        or np.linalg.eigvalsh(hi - lo).min() < -1e-12 * scale
    ):
        raise ValueError("Inconsistent energy bounds")
    comp = enclosure["checks"]["column_component"]
    if len(comp) != n or any(type(i) is not int or i < 0 for i in comp):
        raise ValueError("Invalid component labels")
    for i, p in enumerate(comp):
        for j, q in enumerate(comp[:i]):
            if p != q and (lo[i, j] != 0 or hi[i, j] != 0):
                raise ValueError("Coupling across disconnected components")
    return ports, labels, comp, lo, hi


@dataclass(frozen=True)
class EnclosedNetwork:
    """Reusable energy matrices for voltages, Kelvin error and total loss."""

    ports: tuple[str, ...]
    columns: tuple[tuple[str, str], ...]
    component: tuple[int, ...]
    lower_ohm: np.ndarray
    upper_ohm: np.ndarray
    absolute_tolerance_ohm: float
    relative_tolerance: float
    enclosure_sha256: str

    @classmethod
    def from_report(cls, report: dict) -> EnclosedNetwork:
        ports, labels, comp, lo, hi = _validated(report)
        settings = Settings.model_validate(report["protocol"]["settings"])
        lo.setflags(write=False)
        hi.setflags(write=False)
        return cls(
            tuple(ports),
            tuple(labels),
            tuple(comp),
            lo,
            hi,
            settings.absolute_tolerance_ohm,
            settings.relative_tolerance,
            report["enclosure_sha256"],
        )

    def batch(self, currents_a) -> VoltageIntervals:
        current = _matrix(currents_a)
        if current.ndim != 2 or current.shape[1] != len(self.ports) or not np.isfinite(current).all():
            raise ValueError("Expected a finite, real (cases, ports) array in A")
        return evaluate_intervals(
            current,
            self.lower_ohm,
            self.upper_ohm,
            self.component,
            self.absolute_tolerance_ohm,
            self.relative_tolerance,
        )


def enclosed_ranges(enclosure: dict, spec: dict | RangeSpec) -> dict:
    """Check selected observation budgets over all independent current intervals."""
    spec = RangeSpec.model_validate(spec.model_dump() if isinstance(spec, RangeSpec) else spec)
    results = []
    reasons = []
    with np.errstate(over="raise", invalid="raise", divide="raise", under="raise"):
        ports, labels, comp, lo, hi = _validated(enclosure)
        center, half = (lo + hi) / 2, (hi - lo) / 2
        if set(ports) != set(spec.currents_a):
            raise ValueError("Each port must have exactly one current interval")
        n = len(ports)
        box = np.array([spec.currents_a[k] for k in ports])
        settings = Settings.model_validate(enclosure["protocol"]["settings"])
        tolerances = (settings.absolute_tolerance_ohm, settings.relative_tolerance)
        for target in spec.targets:
            key = (target.kind, target.id)
            if key not in labels:
                raise ValueError(f"No enclosed functional {key}")
            k = labels.index(key)
            connected = np.array([c == comp[k] for c in comp[:n]])
            # Disconnected components are independent in this model.
            d = half[:n, :n] * half[k, k] * np.outer(connected, connected)
            row, witness = _column_extrema(center[k, :n], d, box, tolerances=tolerances)
            vector = row["width_check"]["counterexample_a"]
            if vector is not None:
                row["width_check"]["counterexample_a"] = dict(zip(ports, vector, strict=True))
            low, high = row["worst_abs_interval_v"]
            decision = None
            if target.limit_v is not None:
                if high <= target.limit_v:
                    decision = "within"
                elif low > target.limit_v:
                    decision = "exceeded"
                else:
                    decision = "undecided"
                    reasons.append(f"{target.kind}/{target.id}: budget_overlap")
            if not 0 <= low <= high or not np.isfinite([low, high]).all():
                raise ArithmeticError("Non-finite or inverted voltage interval")
            results.append(
                {
                    **target.model_dump(),
                    **row,
                    "lower_bound_witness_a": dict(zip(ports, witness.tolist())),
                    "budget": decision,
                }
            )
    data = {
        "format": "pcbphys.dc.enclosed-ranges/1",
        "scope": "bounded_linear_observations_in_the_given_dc_model",
        "status": "abstain" if reasons else "ok",
        "reasons": reasons,
        "enclosure_sha256": enclosure["enclosure_sha256"],
        "range_sha256": digest(spec.model_dump()),
        "currents_a": spec.currents_a,
        "targets": results,
        "hardware_validation": "not_established",
    }
    data["evaluation_sha256"] = digest(data)
    return data


def compare_voltage(left: dict, right: dict, spec: dict | RangeSpec, *, margin_v: float) -> dict:
    """Rank each worst absolute voltage independently under one fixed protocol."""
    if type(margin_v) not in (float, int) or not math.isfinite(margin_v) or margin_v < 0:
        raise ValueError("Specify a finite nonnegative engineering margin in V")
    spec = RangeSpec.model_validate(spec.model_dump() if isinstance(spec, RangeSpec) else spec)
    reasons, rows = [], []
    for side, value in (("left", left), ("right", right)):
        _check_header(value)
        if value["status"] == "abstain":
            reasons.append(f"{side}_enclosure_abstained")
    for key in ("protocol_sha256", "code_sha256"):
        if left["provenance"][key] != right["provenance"][key]:
            reasons.append(f"{key}_mismatch")
    out = {
        "format": "pcbphys.dc.voltage-comparison/1",
        "scope": "worst_absolute_voltage_in_the_given_dc_model",
        "hardware_validation": "not_established",
        "margin_v": float(margin_v),
        "currents_a": spec.currents_a,
        "range_sha256": digest(spec.model_dump()),
        "left_enclosure_sha256": left["enclosure_sha256"],
        "right_enclosure_sha256": right["enclosure_sha256"],
        "protocol_sha256": None,
        "code_sha256": None,
        "targets": rows,
        "reasons": reasons,
    }
    if not reasons:
        out.update({k: left["provenance"][k] for k in ("code_sha256", "protocol_sha256")})
        a, b = (enclosed_ranges(value, spec) for value in (left, right))
        for first, second in zip(a["targets"], b["targets"], strict=True):
            x, y = first["worst_abs_interval_v"], second["worst_abs_interval_v"]
            lo, hi = x[0] - y[1], x[1] - y[0]
            if hi < -margin_v:
                decision = "left_lower"
            elif lo > margin_v:
                decision = "right_lower"
            elif lo >= -margin_v and hi <= margin_v:
                decision = "equivalent"
            else:
                decision = "abstain"
                reasons.append(f"{first['kind']}/{first['id']}: difference_not_resolved")
            rows.append(
                {
                    "kind": first["kind"],
                    "id": first["id"],
                    "limit_v": first["limit_v"],
                    "left_worst_abs_interval_v": x,
                    "right_worst_abs_interval_v": y,
                    "difference_interval_v": [lo, hi],
                    "decision": decision,
                    "left_budget": first["budget"],
                    "right_budget": second["budget"],
                }
            )
    out["status"] = "abstain" if reasons else "ok"
    out["comparison_sha256"] = digest(out)
    return out
