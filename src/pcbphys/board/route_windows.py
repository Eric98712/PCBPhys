"""Find disjoint, fully screened spans per run and account for every excluded millimetre."""

from __future__ import annotations

from math import fsum, radians, sin

import shapely as sh

from .. import si
from ..contract import digest
from ..jlceda.geometry import Exclusion
from ..si.schema import SiTask
from . import route_coplanar
from .route_graph import runs
from .route_reference import _projection, _range, corridor_obstacles, distant_reference


def line_job(req, field, width, length, gap=None, *, coplanar=None):
    return SiTask(
        format="pcbphys.si/1",
        name="Isolated trace" if gap is None else "Local differential pair",
        stackup=field,
        segments=[{"width_mm": width, "length_mm": length, "gap_mm": gap, "coplanar_gap_mm": coplanar}],
        loss=req.loss,
        sweep=req.sweep,
        reference_ohm=req.reference_ohm,
        settings=req.settings,
    )


def _gap(axis, start, end, obstacles):
    active = [
        i
        for i, t in enumerate(obstacles)
        if any(b > start + 1e-9 and a < end - 1e-9 for a, b in t.get("offsets_mm", [[0, axis.length]]))
    ]
    reasons = list(dict.fromkeys(obstacles[i]["reason"] for i in active)) or ["no_clear_window"]
    return {**_range(axis, start, end), "reasons": reasons, "obstacles": active}


def _disturbances(s, req, run, axis, obstacles, height):
    """Allow only short, distant incursions into the outer part of a single-line corridor."""
    lid = run["layer"]
    possible = {
        item["object_id"]: item
        for item in obstacles
        if item["layer"] == lid
        and item.get("kind") in ("LINE", "VIA")
        and item["net"]
        and item["net"] != run.get("net", req.net)
    }
    if not possible:
        return {}
    width = run["width_mm"]
    radius = width / 2 + req.clearance_mm
    (x, y), (u, v) = axis.coords
    notices = {}
    extent = 0.0
    for g in s.layout.nearby(lid, axis, radius):
        if g.uid not in possible:
            continue
        gap = g.support.distance(axis) - g.radius - width / 2
        if gap < max(4 * height, 0.75 * req.clearance_mm):
            continue
        if g.kind == "LINE":
            (a, b), (c, d) = g.support.coords
            dot = (u - x) * (c - a) + (v - y) * (d - b)
            # Within 15 degrees of perpendicular. A true same-layer crossing fails the gap test.
            if (
                2 * g.radius > min(0.25, width)
                or abs(dot) > sin(radians(15)) * axis.length * g.support.length
            ):
                continue
        elif 2 * g.radius > 0.8 or any(
            f.uid != g.uid for f in s.layout.nearby(lid, g.support, g.radius + req.clearance_mm / 2)
        ):
            continue
        offsets = possible[g.uid]["offsets_mm"]
        length = fsum(b - a for a, b in offsets)
        if length > 8 * height:
            continue
        extent += length
        feature, on_axis = sh.shortest_line(g.support, axis).coords
        notices[g.uid] = {
            **possible[g.uid],
            "reason": "local_disturbance",
            "gap_mm": gap,
            "length_mm": length,
            "at_mm": list(on_axis),
            "feature_at_mm": list(feature),
        }
    # Many small disturbances do not constitute an isolated line.
    return notices if extent <= 0.2 * axis.length else {}


def _clip(s, req, run, axis, *, single=False):
    lid = run["layer"]
    refs = s.adjacent(lid)
    radius = run["width_mm"] / 2 + req.clearance_mm
    absent = [layer for layer in refs if (layer, req.reference_net) not in s.planes]
    if absent:
        return [], [{"reason": "missing_reference", "layer": layer} for layer in absent]
    try:
        field = s.section(lid, req)
    except ValueError as exc:
        return [], [
            {
                "reason": getattr(exc, "code", "unsupported_cross_section"),
                "layer": lid,
                "detail": str(exc)[:240],
            }
        ]
    if req.clearance_mm < 5 * field.max_height:
        return [], [
            {
                "reason": "insufficient_reference_clearance",
                "layer": lid,
                "required_mm": 5 * field.max_height,
            }
        ]
    obstacles = list(corridor_obstacles(s, req, run, axis, refs, radius))
    if single or req.nets:
        route_coplanar.screen(s, req, run, axis, field, obstacles)
    if (
        single
        and not run.get("coplanar_intervals")
        and (notices := _disturbances(s, req, run, axis, obstacles, field.max_height))
    ):
        run["disturbances"] = notices
        # One through via has the same ID on every layer. Plane boundaries
        # have no object ID and are always checked, including its antipad.
        obstacles = [item for item in obstacles if item.get("object_id") not in notices]
    # Every obstruction has already been intersected with this single axis.
    # Its interval union avoids constructing a polygon union of all neighbours.
    available = []
    cursor = 0.0
    for a, b in sorted(span for item in obstacles for span in item["offsets_mm"]):
        if a - cursor >= 1e-5:
            available.append((cursor, a))
        cursor = max(cursor, b)
    if axis.length - cursor >= 1e-5:
        available.append((cursor, axis.length))
    return available, obstacles


def check_span(s, req, run, line, *, coplanar=False):
    """Recheck the final clipped axis with actual distances and connected reference islands."""
    lid = run["layer"]
    radius = run["width_mm"] / 2 + req.clearance_mm
    for marker, region in s.local_reference(req.reference_net):
        if region.distance(line) <= radius:
            raise Exclusion(marker["reason"], "Unresolved reference in window", uid=marker["object_id"])
    if not s.layout.outline.covers(line) or s.layout.outline.boundary.distance(line) < radius + getattr(
        s.layout, "edge_guard", 0
    ):
        raise Exclusion("board_edge", "Trace too close to the board edge")
    regions = []
    refs = s.adjacent(lid)
    for layer in refs:
        plane = s.planes.get((layer, req.reference_net))
        matched = (
            []
            if plane is None
            else [
                p for p in sh.get_parts(plane) if p.covers(line) and p.boundary.distance(line) >= radius
            ]
        )
        if len(matched) != 1:
            raise Exclusion(
                "reference_margin", "No continuous reference with this clearance", layer=layer
            )
        regions.append(matched[0])
    for layer in [lid, *refs]:
        for g in s.layout.nearby(layer, line, radius):
            if g.uid in run.get("disturbances", {}):
                continue
            if layer == lid and g.uid in run["line_ids"]:
                continue
            if (layer != lid or coplanar) and g.kind == "FILL" and g.net == req.reference_net:
                continue
            raise Exclusion("nearby_copper", "Metal in the final trace corridor", layer=layer, uid=g.uid)
    if len(regions) == 2 and not s.returns(req.reference_net, regions):
        raise Exclusion(
            "unlinked_references", "No direct through connection between the two reference regions"
        )
    field = s.section(lid, req)
    if req.clearance_mm < 5 * field.max_height:
        raise Exclusion("insufficient_reference_clearance", "At least 5h clearance is required")
    return field


def _solve_window(s, req, run, span):
    line = sh.LineString([span["start_mm"], span["end_mm"]])
    cp = route_coplanar.section(run, *span["offset_mm"])
    field = check_span(s, req, run, line, coplanar=bool(cp))
    spec = line_job(
        req,
        field,
        run["width_mm"],
        span["length_mm"],
        coplanar=cp["geometry"]["coplanar_gap_mm"][0] if cp else None,
    )
    result = si.solve(spec)
    if result["status"] != "ok":
        return {
            "status": "abstain",
            "reasons": result["quality"]["reasons"],
            "quality": result["quality"],
        }
    result["geometry"] = {
        "type": "kicad" if s.is_kicad else "jlceda",
        "scope": "local_straight_window",
        "board_sha256": s.fingerprint,
        "signal_layer": run["layer"],
        "reference_layers": s.adjacent(run["layer"]),
        "reference_net": req.reference_net,
        "net_names": [run.get("net", req.net)],
        "clearance_mm": req.clearance_mm,
        "line_ids": run["line_ids"],
        "start_mm": span["start_mm"],
        "end_mm": span["end_mm"],
    }
    lo, hi = span["offset_mm"]
    if cp:
        result["geometry"].update(section=cp["geometry"], basis=cp["basis"])
    if s.local_reference(req.reference_net):
        result["geometry"].update(reference_scope="local_only", signoff_eligible=False)
    if "thickness_check" in s.stack:
        result["geometry"].update(
            stack_basis=s.stack["basis"],
            signoff_eligible=False,
            thickness_check=s.stack["thickness_check"],
        )
    local = [
        item
        for item in run.get("disturbances", {}).values()
        if any(a < hi and b > lo for a, b in item["offsets_mm"])
    ]
    if local:
        result["geometry"]["disturbances"] = local
    result.pop("result_sha256")
    result["result_sha256"] = digest(result)
    sec = result["sections"][0]
    return {
        "status": "ok",
        "reasons": [],
        "z0_ohm": sec["z_quasistatic_ohm"][0],
        **cp,
        "flight_ps": sec["flight_ps"][0],
        "result": result,
    }


def window_plan(s, req, graph):
    traces = []
    queue = []
    minimum = req.min_window_mm if req.min_window_mm is not None else req.clearance_mm
    for index, run in enumerate(runs(graph), 1):
        axis = sh.LineString([run["start_mm"], run["end_mm"]])
        run.update(
            id=f"R{index}",
            length_mm=axis.length,
            reference_layers=s.adjacent(run["layer"]),
            windows=[],
            excluded=[],
        )
        try:
            run["reference_projection"] = _projection(s, req, run, axis)
            spans, obstacles = _clip(s, req, run, axis, single=True)
        except sh.errors.GEOSException:
            run.setdefault("reference_projection", None)
            spans, obstacles = [], [{"reason": "geometry_overlay", "layer": run["layer"]}]
        # A diagnostic about more distant copper is never a solver input.
        try:
            run["distant_reference"] = (
                distant_reference(s, req, run, axis) if run["reference_projection"] else None
            )
        except (ArithmeticError, sh.errors.GEOSException):
            run["distant_reference"] = None
        run["obstacles"] = obstacles
        cursor = 0.0
        for a, b in spans:
            if a > cursor:
                run["excluded"].append(_gap(axis, cursor, a, obstacles))
            span = _range(axis, a, b)
            if b - a < minimum:
                run["excluded"].append({**span, "reasons": ["short_window"]})
            else:
                queue.append((run, span))
            cursor = b
        if cursor < axis.length:
            run["excluded"].append(_gap(axis, cursor, axis.length, obstacles))
        traces.append(run)
    return traces, queue


def windows(s, req, graph, plan=None):
    traces, queue = plan if plan is not None else window_plan(s, req, graph)
    for i, (run, span) in enumerate(sorted(queue, key=lambda pair: -pair[1]["length_mm"]), 1):
        if i > req.max_windows:
            run["excluded"].append({**span, "reasons": ["window_budget_exceeded"]})
            continue
        try:
            solved = _solve_window(s, req, run, span)
        except (ArithmeticError, ValueError, sh.errors.GEOSException) as exc:
            solved = {
                "status": "abstain",
                "reasons": [getattr(exc, "reason", getattr(exc, "code", "invalid_section"))],
                "detail": str(exc)[:256],
            }
        if solved["status"] == "ok":
            run["windows"].append({"id": f"W{i}", **span, **solved})
        else:
            run["excluded"].append({**span, **solved})
    for run in traces:
        for key in ("windows", "excluded"):
            run[key].sort(key=lambda x: x["offset_mm"][0])
        covered = fsum(x["length_mm"] for x in run["windows"])
        excluded = fsum(x["length_mm"] for x in run["excluded"])
        if abs(covered + excluded - run["length_mm"]) > 1e-7:
            raise ArithmeticError("Local intervals do not partition a run")
        run["covered_mm"] = covered
    total = graph["trace_length_mm"]
    counted = fsum(r["length_mm"] for r in traces) + graph.get("arc_length_mm", 0)
    if abs(total - counted) > max(5e-6, len(graph["edges"]) * 1e-6):
        raise ArithmeticError("Trace graph and saved route lengths disagree")
    return traces
