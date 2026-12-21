"""Convert supported straight channels and solid plane pairs to existing SI/PI contracts."""

from __future__ import annotations

from itertools import pairwise
from math import dist, hypot

from shapely import LineString, box, shortest_line, union_all

from ..pdn import PdnTask
from ..si.board import UnsupportedBoard, _slice
from .geometry import Exclusion, pad_info, planes, screen_board, stack
from .reader import COPPER, Board, layer_no, line_net, mm
from .schema import JlcTask
from .windows import longest_window

TOL = 1e-7


def _signal_clearance(layout, req, centers, radius, chosen):
    """Never drop a pad, via or another part of the selected net inside the window."""
    lid = req.signal_layer
    screened = []
    for layer, items in layout.layers.items():
        for f in items:
            if f.uid in chosen:
                continue
            if f.net in req.nets and not req.line_ids:
                raise Exclusion(
                    "signal_copper",
                    f"{f.kind} on {f.net} requires a local window (line_ids or auto_window)",
                    at=list(f.geom.centroid.coords[0]),
                    layer=layer,
                    uid=f.uid,
                )
            if layer != lid:
                continue
            if f.intersects(centers, radius):
                raise Exclusion(
                    "nearby_copper",
                    f"{f.kind} on {f.net or 'unassigned copper'} enters the declared clearance",
                    at=list(shortest_line(centers, f.geom).coords[-1]),
                    layer=lid,
                    uid=f.uid,
                )
            if f.kind != "LINE":
                screened.append(f.uid)
    return screened


def _reference(layout, layer, net, centers, radius):
    polygons, ids = [], []
    for f in layout.layers[layer]:
        if f.kind == "FILL" and f.net == net:
            polygons.append(f.geom)
            ids.append(f.uid)
        elif f.intersects(centers, radius):
            # Even a same-net plated hole interrupts the uniform reference.
            raise Exclusion(
                "ambiguous_plane",
                f"{f.kind} intersects the reference window",
                layer=layer,
                uid=f.uid,
                at=list(shortest_line(centers, f.geom).coords[-1]),
            )
    if not polygons:
        raise Exclusion("missing_fill", f"No saved {net} FILL on {layer}", layer=layer)
    return union_all(polygons), ids


def _tracks(board, req, layout, trim=None):
    local = getattr(req, "line_ids", None)
    if local:
        for net, uid in zip(req.nets, local, strict=True):
            row = board.atoms.get("LINE", {}).get(uid)
            if not row or row.get("netName") != net or row.get("layerId") != req.signal_layer:
                raise Exclusion(
                    "missing_line",
                    f"Select a LINE on {net} and layer {req.signal_layer}",
                    layer=req.signal_layer,
                    uid=uid,
                )
    elif layout is not None:
        # Explain a layer transition before picking a bend based on record order.
        for hole in layout.holes.values():
            if hole.net in req.nets:
                raise Exclusion(
                    "layer_change",
                    f"{hole.net} contains a plated hole. Use line_ids or auto_window for a local straight span.",
                    at=hole.xy,
                    layer=req.signal_layer,
                    uid=hole.uid,
                )
    direction = None
    rows = {net: [] for net in req.nets}
    excluded = []
    for uid, line in board.rows("LINE"):
        if local and uid not in local:
            continue
        layer = layer_no(line.get("layerId"))
        if layout is not None and layer not in COPPER:
            continue
        net = line_net(line)
        p = [mm(line.get("startX")), mm(line.get("startY"))]
        q = [mm(line.get("endX")), mm(line.get("endY"))]
        w = mm(line.get("width"))
        if w <= 0 or dist(p, q) <= TOL:
            raise ValueError(f"Degenerate LINE {uid}")
        if net not in rows:
            if layout is None and layer in (req.signal_layer, 12):
                excluded.append((uid, LineString([p, q]).buffer(w / 2)))
            continue
        if layer != req.signal_layer or line.get("partitionId"):
            raise Exclusion(
                "layer_change",
                "Selected signal leaves its layer or partition",
                at=p,
                layer=layer,
                uid=uid,
            )
        vx, vy = q[0] - p[0], q[1] - p[1]
        if direction is None:
            sign = 1 if vx > 0 or (vx == 0 and vy > 0) else -1
            if req.reverse:
                sign = -sign
            length = hypot(vx, vy)
            direction = (sign * vx / length, sign * vy / length)
        x, y = direction
        a, b = (px * x + py * y for px, py in (p, q))
        h = p[1] * x - p[0] * y
        if abs(vy * x - vx * y) > TOL or abs(a - b) < TOL:
            raise Exclusion(
                "bend_or_branch",
                "Only straight parallel channels are supported",
                at=p,
                layer=layer,
                uid=uid,
            )
        backwards = a > b
        if backwards:
            a, b, p, q = b, a, q, p
        if local:
            first, last = trim or (req.port_inset_mm, req.port_inset_mm)
            if backwards:
                first, last = last, first
            if b - a <= first + last + TOL:
                raise Exclusion(
                    "invalid_inset",
                    "No positive length after trimming both ends",
                    layer=layer,
                    uid=uid,
                    at=p,
                )
            a += first
            b -= last
            p, q = [a * x - h * y, a * y + h * x], [b * x - h * y, b * y + h * x]
        rows[net].append({"a": a, "b": b, "p": p, "q": q, "h": h, "w": w, "uuid": uid})
    traces = list(rows.values())
    for net, parts in rows.items():
        if not parts:
            raise ValueError(f"No straight tracks on net {net}")
        parts.sort(key=lambda r: r["a"])
        for left, right in pairwise(parts):
            if dist(left["q"], right["p"]) > TOL or abs(parts[0]["h"] - right["h"]) > TOL:
                raise Exclusion(
                    "noncontiguous_path",
                    f"{net} is branched, overlapping or disconnected",
                    at=right["p"],
                    layer=req.signal_layer,
                    uid=right["uuid"],
                )
    try:
        sections, slices = _slice(traces, direction)
    except UnsupportedBoard as exc:
        raise Exclusion(exc.code, str(exc), at=exc.coordinates_mm, layer=req.signal_layer) from exc
    centers = union_all([LineString((r[0]["p"], r[-1]["q"])) for r in traces]).convex_hull
    envelope = centers.buffer(max(s["width_mm"] for s in sections) / 2)
    corridor = envelope.buffer(req.clearance_mm)
    if layout is not None:
        chosen = {r["uuid"] for lane in traces for r in lane}
        radius = max(s["width_mm"] for s in sections) / 2 + req.clearance_mm
        screened = _signal_clearance(layout, req, centers, radius, chosen)
        return sections, slices, envelope, corridor, centers, screened
    for kind in ("FILL", "POUR", "PAD"):
        for uid, row in board.rows(kind):
            if layer_no(row.get("layerId")) in (req.signal_layer, 12) or row.get("netName") in req.nets:
                raise Exclusion(
                    "signal_copper",
                    f"{kind} requires a channel window isolated from pads and pours",
                    layer=row.get("layerId"),
                    uid=uid,
                )
    for uid, shape in excluded:
        if shape.intersects(corridor):
            raise Exclusion(
                "nearby_copper",
                "Another trace enters the declared clearance",
                at=list(shape.intersection(corridor).representative_point().coords[0]),
                layer=req.signal_layer,
                uid=uid,
            )
    return sections, slices, envelope, corridor, centers, []


def channel_geometry(board: Board, req, *, thickness_unit: str, source: str, layout=None):
    """Share the same corridor, reference and slice checks for sweep and eye models."""
    outline = screen_board(board) if layout is None else layout.outline
    physical = stack(board, thickness_unit)
    line = physical.layer(req.signal_layer)
    adjacent = [v for d in (1, -1) if (v := physical.gap(req.signal_layer, d))]
    if not adjacent:
        raise Exclusion("missing_reference", "No adjacent copper in stack")
    selected = None
    trim = None
    if getattr(req, "auto_window", False):
        if layout is None:
            raise ValueError("Automatic windows require a resolved board layout")
        selected = longest_window(layout, req, [p["id"] for p, _ in adjacent])
        trim = selected["trim_from_line_start_mm"], selected["trim_from_line_end_mm"]
        req = req.model_copy(update={"auto_window": False, "line_ids": selected["line_ids"]})
    sections, slices, envelope, corridor, centers, screened = _tracks(board, req, layout, trim)
    radius = max(s["width_mm"] for s in sections) / 2 + req.clearance_mm
    if not outline.covers(corridor) or centers.distance(outline.boundary) + 1e-9 < radius:
        raise Exclusion("board_edge", "Signal clearance extends beyond the board edge")
    refs = []
    for plane, _ in adjacent:
        layer = plane["id"]
        if layout is None:
            copper, ids = planes(board, layer, req.reference_net, outline)
        else:
            copper, ids = _reference(layout, layer, req.reference_net, centers, radius)
        for zone, reason in ((envelope, "reference_gap"), (corridor, "reference_margin")):
            if not copper.covers(zone):
                cut = zone.difference(copper)
                x, y = cut.representative_point().coords[0]
                raise Exclusion(
                    reason,
                    "Saved reference copper is missing under the signal or its clearance",
                    at=[round(x, 9), round(y, 9)],
                    layer=layer,
                )
        if centers.distance(copper.boundary) + 1e-9 < radius:
            raise Exclusion(
                "reference_margin",
                "Reference boundary enters the declared clearance",
                at=list(shortest_line(centers, copper.boundary).coords[-1]),
                layer=layer,
            )
        refs.append({"id": layer, "fill_ids": ids})
    bottom = adjacent[0][1]
    cross = {
        "kind": "microstrip" if len(adjacent) == 1 else "stripline",
        "er": bottom["er"],
        "height_mm": bottom["thickness_mm"],
        "thickness_mm": line["thickness_mm"],
        "source": source,
    }
    if len(adjacent) == 2:
        top = adjacent[1][1]
        if top["er"] != bottom["er"]:
            raise Exclusion("side_er_unknown", "Internal strip needs a known common side permittivity")
        cross["upper_plies"] = [{"er": top["er"], "height_mm": top["thickness_mm"]}]
    route = {
        "type": "jlceda",
        "board_sha256": board.board_sha256,
        "signal_layer": str(req.signal_layer),
        "net_names": req.nets,
        "slices": slices,
        "reference_net": req.reference_net,
        "reference_layers": [str(ref["id"]) for ref in refs],
        "clearance_mm": req.clearance_mm,
        "y_axis": "up",
        "warnings": ["Bare copper. No vias, pads, launch, active I/O, mask, or other receiver model."],
    }
    provenance = {"reference_planes": refs}
    if screened:
        provenance["screened_outside_signal_clearance"] = screened
    if getattr(req, "line_ids", None):
        route["warnings"].append(
            "Local straight LINE window only. No end-to-end response, transitions or bends."
        )
        provenance["scope"] = "local_straight_window"
        provenance.update(
            selected
            or {"selection": "explicit", "line_ids": req.line_ids, "port_inset_mm": req.port_inset_mm}
        )
    return cross, sections, route, provenance


def channel(board: Board, job: JlcTask):
    req = job.analysis
    cross, sections, route, provenance = channel_geometry(
        board, req, thickness_unit=job.thickness_unit, source=job.source
    )
    model = {
        "format": "pcbphys.eye/1",
        "name": job.name,
        "channel": {
            "format": "pcbphys.si/1",
            "name": job.name,
            "stackup": cross,
            "segments": sections,
            "loss": req.loss.model_dump(),
            "reference_ohm": req.reference_ohm,
            "edge": req.edge.model_dump(),
            "settings": req.settings.model_dump(),
            # Only the eye's actual pattern harmonics enter the calculation.
            "sweep": {"stop_hz": req.bitrate_bps / 2, "points": 2},
        },
        "bitrate_bps": req.bitrate_bps,
        "samples_per_ui": req.samples_per_ui,
        "limits": req.limits.model_dump() if req.limits else None,
    }
    return model, route, provenance


def plane_pair(board: Board, job: JlcTask):
    req = job.analysis
    outline = screen_board(board)
    physical = stack(board, job.thickness_unit)
    i, j = physical.index(req.power_layer), physical.index(req.return_layer)
    adjacent = physical.gap(req.power_layer, 1 if j > i else -1)
    if not adjacent or adjacent[0]["id"] != req.return_layer:
        raise Exclusion("nonadjacent_pair", "Power and return must be adjacent copper layers")
    gap = adjacent[1]
    power, pids = planes(board, req.power_layer, req.power_net, outline)
    ground, gids = planes(board, req.return_layer, req.return_net, outline)
    rect = box(*power.bounds)
    if not power.equals(rect) or not ground.equals(rect):
        missing = rect.difference(power.intersection(ground))
        xy = None if missing.is_empty else list(missing.representative_point().coords[0])
        raise Exclusion(
            "nonrectangular_pair", "Require coincident, unperforated rectangular planes", at=xy
        )
    x, y, x2, y2 = power.bounds
    spec = {
        "origin_mm": [x, y],
        "size_mm": [x2 - x, y2 - y],
        "layers": [str(req.power_layer), str(req.return_layer)],
        "power_net": req.power_net,
        "return_net": req.return_net,
        "dielectric_mm": gap["thickness_mm"],
        "er": gap["er"],
        "tan_delta": gap["tan_delta"],
        "copper_um": [physical.layers[k]["thickness_mm"] * 1000 for k in (i, j)],
        "rho_ohm_m": req.rho_ohm_m,
        "source": job.source,
    }
    ports = []
    for anchor in req.ports:
        pad = board.atoms.get("PAD", {}).get(anchor.pad_id)
        if pad is None or pad.get("netName") != req.power_net:
            raise ValueError(f"{anchor.pad_id} must be a PCB-level PAD on {req.power_net}")
        at, size = pad_info(anchor.pad_id, pad)
        ports.append({"id": anchor.id, "at_mm": at, "size_mm": size})
    model = PdnTask(
        format="pcbphys.pdn/1",
        name=job.name,
        plane=spec,
        ports=ports,
        shunts=req.shunts,
        probes=req.probes,
        settings=req.settings,
        sweep=req.sweep,
    )
    provenance = {
        "power_fill_ids": pids,
        "return_fill_ids": gids,
        "port_projection": "virtual_uniform_pair_ports_no_pad_connectivity_inferred",
        "pad_ids": {p.id: p.pad_id for p in req.ports},
    }
    return model, provenance
