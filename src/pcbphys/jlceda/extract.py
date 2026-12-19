"""Convert supported straight channels and solid plane pairs to existing SI/PI contracts."""

from __future__ import annotations

from itertools import pairwise
from math import dist, hypot

from shapely import LineString, box, union_all

from ..pdn import PdnTask
from ..si.board import UnsupportedBoard, _slice
from .geometry import Exclusion, pad_info, planes, screen_board, stack
from .reader import Board, layer_no, line_net, mm
from .schema import JlcTask

TOL = 1e-7


def _tracks(board, req):
    direction = None
    rows = {net: [] for net in req.nets}
    excluded = []
    for uid, line in board.rows("LINE"):
        net = line_net(line)
        layer = layer_no(line.get("layerId"))
        p = [mm(line.get("startX")), mm(line.get("startY"))]
        q = [mm(line.get("endX")), mm(line.get("endY"))]
        w = mm(line.get("width"))
        if w <= 0 or dist(p, q) <= TOL:
            raise ValueError(f"Degenerate LINE {uid}")
        if net not in rows:
            if layer in (req.signal_layer, 12):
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
        if a > b:
            a, b, p, q = b, a, q, p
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
    return sections, slices, envelope, corridor


def channel_geometry(board: Board, req, *, thickness_unit: str, source: str):
    """Share the same corridor, reference and slice checks for sweep and eye models."""
    outline = screen_board(board)
    physical = stack(board, thickness_unit)
    line = physical.layer(req.signal_layer)
    adjacent = [v for d in (1, -1) if (v := physical.gap(req.signal_layer, d))]
    if not adjacent:
        raise Exclusion("missing_reference", "No adjacent copper in stack")
    sections, slices, envelope, corridor = _tracks(board, req)
    if not outline.covers(corridor):
        raise Exclusion("board_edge", "Signal clearance extends beyond the board edge")
    refs = []
    for plane, _ in adjacent:
        layer = plane["id"]
        copper, ids = planes(board, layer, req.reference_net, outline)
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
    return cross, sections, route, {"reference_planes": refs}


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
