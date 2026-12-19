"""Compare a sequence of passive layouts against one fixed two-line design.

A direction is assigned to one named physical quantity only. Cases are matched
by material scenario, not combined into a reward or a confidence interval.
"""

from __future__ import annotations

from copy import deepcopy
from hashlib import sha256
from math import hypot, isclose
from pathlib import Path

from ..contract import digest
from ..core import backend, current, provenance
from ..coupling import CouplingTask, solve
from ..coupling import code_hash as coupling_hash
from ..coupling.schema import Coating

STATIC = ("integrated_cm_pf", "integrated_lm_nh", "max_k_c", "max_k_l")
METRICS = (*STATIC, "next", "fext")


def code_hash():
    core = current()
    return _source_hash() if core is None else core.snapshot("feedback", _source_hash)


def _source_hash():
    h = sha256(coupling_hash().encode())
    for file in sorted(Path(__file__).parent.glob("*.py")):
        h.update(file.name.encode())
        h.update(file.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def _task(data):
    return CouplingTask.model_validate(data.model_dump() if isinstance(data, CouplingTask) else data)


def _reference_planes(report):
    """Preserve orientation and longitudinal offsets. Lateral movement changes the gap."""
    if not report["specification"]["kicad"]:
        return None
    points = [p for s in report["sections"] for p in s["sources"]]
    near = [next(p["start_mm"] for p in points if p["line"] == i) for i in (1, 2)]
    far = [next(p["end_mm"] for p in reversed(points) if p["line"] == i) for i in (1, 2)]
    x, y = near[0]
    dx, dy = far[0][0] - x, far[0][1] - y
    length = hypot(dx, dy)
    ux, uy = dx / length, dy / length
    return [ux, uy, *((a - x) * ux + (b - y) * uy for a, b in [near[1], *far])]


def _readout(report, metric):
    m = report["metrics"]
    if m is None:
        return None
    if metric in STATIC:
        return {
            "value": m[metric],
            "sensitivity_abs": m["sensitivity_abs"][metric],
            "frequency_hz": None,
        }
    peak = m[metric]
    if peak is None:
        return None
    return {
        "value": peak["peak_abs"],
        "sensitivity_abs": peak["sensitivity_abs"],
        "frequency_hz": peak["frequency_hz"],
    }


def _snapshot(report, metric):
    return {
        "name": report["specification"]["name"],
        "status": report["status"],
        "reasons": report["quality"]["reasons"],
        "coordinates_mm": report["quality"]["coordinates_mm"],
        "affected_reference": report["context"]["affected_reference"],
        "readout": _readout(report, metric),
        "line_lengths_mm": report["metrics"]["line_lengths_mm"] if report["metrics"] else None,
        "port_geometry": _reference_planes(report) if report["metrics"] else None,
        "context": report["context"],
        "resolved_stackup": report["resolved_stackup"],
        "input_sha256": report["provenance"]["input_sha256"],
        "board_sha256": report["provenance"]["board_sha256"],
        "solver_sha256": report["provenance"]["code_sha256"],
        "result_sha256": report["result_sha256"],
    }


def _variants(task, folder, metric, extra):
    scenarios = [task, *(_task({**task.model_dump(), "coating": v}) for v in extra)]
    rows = [_snapshot(solve(job, base_dir=folder), metric) for job in scenarios]
    if len({r["board_sha256"] for r in rows}) != 1:
        raise ValueError("A board changed while comparing its scenarios")
    if len({r["solver_sha256"] for r in rows}) != 1:
        raise ValueError("Solver sources changed during evaluation")
    return rows


def _conditions(task):
    # Compare material, reference, layer selection, ordered net names, sweep and
    # tolerances. A board filename or task label is not an electrical parameter.
    manifest = task.model_dump(exclude={"sections", "name"})
    if manifest["kicad"] is not None:
        manifest["kicad"].pop("path")
    return manifest


def _issues(a, b, allow_length_change):
    failures = []
    for side, row in (("baseline", a), ("candidate", b)):
        if row["status"] != "ok":
            failures.append(side + "_abstained")
        elif row["readout"] is None:
            failures.append(side + "_missing_metric")
    if failures:
        return failures
    for k in ("context", "resolved_stackup", "solver_sha256"):
        if a[k] != b[k]:
            failures.append(k + "_mismatch")
    for k in ("line_lengths_mm", "port_geometry"):
        if k == "line_lengths_mm" and allow_length_change:
            continue
        if (a[k] is None) != (b[k] is None) or any(
            not isclose(x, y, abs_tol=1e-7, rel_tol=1e-10)
            for x, y in zip(a[k] or [], b[k] or [], strict=True)
        ):
            failures.append(k + "_mismatch")
    return failures


def _delta(a, b):
    delta = b["value"] - a["value"]
    spread = a["sensitivity_abs"] + b["sensitivity_abs"]
    state = "indeterminate" if abs(delta) <= spread else ("lower" if delta < 0 else "higher")
    return {"delta": delta, "combined_sensitivity_abs": spread, "direction": state}


class CouplingStudy:
    """Solve a baseline once. Each candidate is assessed against this snapshot.

    Set allow_length_change only for explicit models whose path identities are
    known outside the solver. KiCad port spans and insets remain fixed.
    """

    def __init__(
        self, baseline, *, metric, base_dir=".", additional_coatings=(), allow_length_change=False
    ):
        job = _task(baseline)
        if metric not in METRICS:
            raise ValueError("Choose a coupling metric from " + ", ".join(METRICS))
        if metric not in STATIC and job.sweep is None:
            raise ValueError("A wave metric requires a matched-port sweep")
        if type(allow_length_change) is not bool or (allow_length_change and job.kicad):
            raise ValueError("Length changes may be enabled only for explicit geometry")
        if not isinstance(additional_coatings, (tuple, list)):
            raise TypeError("Expected a list of additional coating scenarios")
        extra = [
            Coating.model_validate(v.model_dump() if isinstance(v, Coating) else v).model_dump()
            for v in additional_coatings
        ]
        if len({(item["thickness_mm"], item["er"]) for item in extra}) != len(extra):
            raise ValueError("Repeated coating parameters")
        if extra and job.coating is not None:
            raise ValueError("Use an uncoated starting point for additional coating scenarios")
        self._core = current()
        self._allow = allow_length_change
        self._metric = metric
        self._folder = Path(base_dir).resolve()
        self._extra = extra
        self._fixed = _conditions(job)
        self._engine = code_hash()
        self._baseline = _variants(job, self._folder, metric, extra)

    def evaluate(self, candidate, *, base_dir=None):
        """Return signed candidate-minus-baseline changes. Fail closed on incomparable inputs."""
        with backend(self._core):
            return self._evaluate(candidate, base_dir)

    def _evaluate(self, candidate, base_dir):
        job = _task(candidate)
        other = _conditions(job)
        reasons = [k + "_mismatch" for k in self._fixed if self._fixed[k] != other[k]]
        evidence = []
        if not reasons:
            folder = self._folder if base_dir is None else base_dir
            candidates = _variants(job, folder, self._metric, self._extra)
            for a, b in zip(self._baseline, candidates, strict=True):
                failures = _issues(a, b, self._allow)
                reasons.extend(failures)
                evidence.append(
                    {
                        "coating": a["context"]["coating"],
                        "baseline": deepcopy(a),
                        "candidate": b,
                        "reasons": failures,
                        "change": None if failures else _delta(a["readout"], b["readout"]),
                    }
                )
        metrics = None
        if not reasons:
            directions = {r["change"]["direction"] for r in evidence}
            if {"lower", "higher"} <= directions:
                reasons.append("scenario_reversal")
            if "indeterminate" in directions:
                reasons.append("within_numerical_sensitivity")
            if not reasons:
                deltas = [r["change"]["delta"] for r in evidence]
                metrics = {
                    "direction": next(iter(directions)),
                    "delta_min": min(deltas),
                    "delta_max": max(deltas),
                }
        data = {
            "format": "pcbphys.coupling.comparison/1",
            **provenance(),
            "status": "ok" if metrics else "abstain",
            "metric": self._metric,
            "units": {"integrated_cm_pf": "pF", "integrated_lm_nh": "nH"}.get(self._metric, "1"),
            "hardware_validation": "not_established",
            "conditions": deepcopy(self._fixed),
            "candidate_conditions": other,
            "allow_length_change": self._allow,
            "baseline_input_sha256": self._baseline[0]["input_sha256"],
            "candidate_input_sha256": digest(job.model_dump()),
            "additional_coatings": deepcopy(self._extra),
            "code_sha256": self._engine,
            "quality": {"passed": bool(metrics), "reasons": list(dict.fromkeys(reasons))},
            "metrics": metrics,
            "scenarios": evidence,
            "scope": "Candidate minus baseline, same stated assumptions. Only the finite listed scenarios were checked. Differences exceeding numerical sensitivity do not establish physical accuracy. Explicit geometry requires caller-verified path identity.",
        }
        return {**data, "result_sha256": digest(data)}
