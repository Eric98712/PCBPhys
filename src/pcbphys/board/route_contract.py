"""Evidence and conservative pair comparisons for engineering screens."""

from collections import defaultdict
from math import isfinite

import shapely as sh

from ..contract import digest
from .route_reference import _subtract


def _value(scope, value, unit, basis, reasons=()):
    return {
        "scope": scope,
        "status": "abstain" if value is None else "ok",
        "value": value,
        "unit": unit,
        "basis": basis if value is not None else "unknown",
        "reasons": list(reasons),
        "signoff_eligible": False,
    }


def annotate(data, s, req, checks):
    """Keep local evidence separate from eligibility for an end-to-end claim."""
    summary = data["summary"]
    condition = s.stack.get("thickness_check")
    basis = s.stack.get("basis", "saved_stackup")
    reasons = ["stackup_thickness"] if condition else []
    if summary.get("reference_conditions"):
        reasons.append("local_reference_only")
    if data.get("circuit") is not None and condition:
        circuit = data["circuit"]
        circuit.update(basis=basis, signoff_eligible=False, thickness_check=condition)
        circuit["result_sha256"] = digest({k: v for k, v in circuit.items() if k != "result_sha256"})
    for row in (data, summary):
        row.update(basis=basis, signoff_eligible=False)
        if condition:
            row["thickness_check"] = condition
    summary["stack_sha256"] = digest(s.stack)
    summary["source_board_sha256"] = s.fingerprint
    summary["violations"] = [c for c in checks if c["verdict"] == "fail"]
    summary["unverified_transitions"] = summary["via_count"] - summary["transitions_ok"]
    if any(w.get("basis") == "grounded_coplanar" for w in summary["windows"]):
        data["limitations"].append(
            "Coplanar reference fills are ideal grounded rails for this local field only. "
            "Stitching impedance, finite rail edges and slotline modes are not evaluated."
        )
    quantities = summary["quantities"] = {
        "coverage_fraction": _value("planar_inventory", summary["coverage_fraction"], "1", "geometry"),
    }
    for w in summary["windows"]:
        w.setdefault("basis", basis if condition else "screened_local_section")
        w.update(signoff_eligible=False, scope="local_section", status="ok")
        if condition:
            w.update(stack_basis=basis, thickness_check=condition)
        key = "z_diff_ohm" if req.nets else "z0_ohm"
        flight = "odd_flight_ps" if req.nets else "flight_ps"
        w["quantities"] = {
            key: _value("local_section", w[key], "ohm", w["basis"], reasons),
            flight: _value("local_section", w[flight], "ps", w["basis"], reasons),
        }
    if not req.nets:
        for run in data["runs"]:
            for w in run["windows"]:
                w.update(signoff_eligible=False, stack_basis=basis)
                w.setdefault("basis", basis if condition else "screened_local_section")
        return
    issues = summary["path_issues"]
    quantities["skew_mm"] = _value(
        "end_to_end",
        summary["skew_mm"],
        "mm",
        basis if condition and summary["via_count"] else "geometry",
        issues,
    )
    quantities["nominal_skew_ps"] = _value(
        "nominal_flight",
        summary["skew_ps"],
        "ps",
        basis if condition else "nominal_propagation",
        issues or (["flight_unavailable"] if summary["skew_ps"] is None else reasons),
    )
    summary["nominal_skew_ps"] = summary["skew_ps"]
    for lengths in summary["lengths"].values():
        lengths["inventory_mm"] = lengths["total_length_mm"]
        lengths["path_length_mm"] = None if issues else lengths["inventory_mm"]
        lengths["quantities"] = {
            "inventory_mm": _value(
                "copper_inventory",
                lengths["inventory_mm"],
                "mm",
                basis if condition and lengths["via_length_mm"] else "geometry",
            ),
            "path_length_mm": _value(
                "end_to_end",
                lengths["path_length_mm"],
                "mm",
                basis if condition and lengths["via_length_mm"] else "geometry",
                issues,
            ),
        }
    # Use run-local intervals on both legs. Never infer path order across a branch.
    spans = defaultdict(list)
    for w in summary["windows"]:
        for part in (w, w["mate"]):
            spans[part["run"]].append(part)
    blind = []
    for run in data["runs"]:
        axis = _axis(run)
        covered = sorted(
            sorted(axis.project(sh.Point(part[k])) for k in ("start_mm", "end_mm"))
            for part in spans[run["id"]]
        )
        run["covered_intervals_mm"] = covered
        run["blind_intervals_mm"] = _subtract([(0, axis.length)], covered)
        blind.extend(b - a for a, b in run["blind_intervals_mm"])
    summary["longest_blind_run_mm"] = max(blind, default=0.0)


def _axis(part):
    return sh.LineString([part["start_mm"], part["end_mm"]])


def _contains(outer, inner, *, gaps=False):
    """Require coverage of the original physical intervals, not just equal totals."""
    regions = defaultdict(list)

    def sides(rows):
        for w in rows:
            if gaps:
                yield (w["layer"], w["net"], w["reference_layer"]), _axis(w)
            else:
                for leg, side in enumerate((w, w["mate"])):
                    yield (w["layer"], leg), _axis(side)

    for key, line in sides(outer):
        regions[key].append(line)
    masks = {k: sh.union_all(lines).buffer(1e-7) for k, lines in regions.items()}
    return all(k in masks and masks[k].covers(line) for k, line in sides(inner))


def compare_pair(before, after, *, target_ohm):
    """Rank two intact differential route results. Positive gains mean improvement.

    Require the same model, preserved physical coverage, and no new blind spots.
    The worst error also counts newly evaluated windows, so new violations cannot hide.
    """
    if not isfinite(target_ohm) or target_ohm <= 0:
        raise ValueError("Expected a positive differential target")
    for row in (before, after):
        if row.get("scope") != "differential_route_review" or row.get("result_sha256") != digest(
            {k: v for k, v in row.items() if k != "result_sha256"}
        ):
            raise ValueError("Expected an intact pair route result")
    a, b = before["summary"], after["summary"]
    reasons = []
    if (
        before["specification"] != after["specification"]
        or a["stack_sha256"] != b["stack_sha256"]
        or before["provenance"]["code_sha256"] != after["provenance"]["code_sha256"]
    ):
        reasons.append("different_assumptions")
    if b["coverage_fraction"] + 1e-9 < a["coverage_fraction"] or not _contains(
        b["windows"], a["windows"]
    ):
        reasons.append("lost_coverage")
    if not _contains(a["reference_gaps"], b["reference_gaps"], gaps=True):
        reasons.append("new_reference_gap")
    if a.get("reference_conditions") != b.get("reference_conditions"):
        reasons.append("changed_reference_conditions")
    if before["status"] == "abstain" or after["status"] == "abstain":
        reasons.append("route_unavailable")

    def unresolved(row):
        return {tuple(v["via_ids"]) for v in row["via_pairs"] if v["status"] != "ok"}

    if unresolved(b) - unresolved(a):
        reasons.append("new_unverified_transition")
    if b["path_issues"] and not a["path_issues"]:
        reasons.append("lost_path")
    if b["violations"]:
        reasons.append("constraint_violation")
    skew = None
    if not reasons and a["skew_mm"] is not None and b["skew_mm"] is not None:
        skew = a["skew_mm"] - b["skew_mm"]
    z = None
    if not reasons and a["windows"] and b["windows"]:

        def worst(row):
            return max(abs(w["z_diff_ohm"] - target_ohm) for w in row["windows"])

        z = worst(a) - worst(b)
    return {
        "signoff_eligible": False,
        "reasons": reasons,
        "status": "abstain" if skew is None and z is None else "partial",
        "skew_gain_mm": skew,
        "impedance_gain_ohm": z,
    }
