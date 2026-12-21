"""Strict single/pair straight-channel and eye selection over the board inventory."""

from __future__ import annotations

from types import SimpleNamespace

import shapely as sh

from .. import kicad as k
from ..jlceda.geometry import Exclusion
from ..si.analysis import Geometry
from ..si.board import UnsupportedBoard, _check_pads, _parse_tracks, _slice
from ..si.multilayer import _build_stack, _crop, _resolve_layer
from ..si.schema import Segment, check_segments
from .kicad_curves import JOIN_MM, SAG_MM
from .kicad_lands import net_of


def _reference(routing, ref, net, lines, corridor):
    shape = routing.planes.get((ref, net))
    if shape is None:
        raise Exclusion("no_reference", f"No saved {net} copper on {ref}", layer=ref)
    if not shape.covers(corridor):
        gaps = lines.difference(shape)
        missing = corridor.difference(shape) if gaps.is_empty else gaps
        raise Exclusion(
            "reference_margin" if gaps.is_empty else "reference_gap",
            f"{net} does not cover the whole trace corridor on {ref}",
            layer=ref,
            at=list(missing.representative_point().coords[0]),
        )
    for part in sh.get_parts(shape):
        if part.covers(corridor):
            return part
    raise Exclusion("fragmented_reference", "No single reference island covers this channel", layer=ref)


def _select(board, job):
    kicad = job.kicad
    nets = kicad.nets
    routing = board.routing
    layout = routing.layout
    layout.require({*nets, kicad.reference_net})
    for net in nets:
        for lid, f in routing.by_net.get(net, ()):
            if f.kind == "ARC" and (lid == kicad.signal_layer or not kicad.port_inset_mm):
                raise Exclusion(
                    "arc",
                    "Selected conductor has a bend",
                    uid=f.uid,
                    layer=lid,
                    at=list(f.support.coords[0]),
                )
            if f.kind == "FILL" and lid == kicad.signal_layer:
                raise Exclusion(
                    "signal_zone",
                    "Signal polygon changes the cross section",
                    uid=f.uid,
                    layer=lid,
                    at=list(f.geom.representative_point().coords[0]),
                )
            if f.uid in layout.holes and not kicad.port_inset_mm:
                raise Exclusion(
                    "via_near_trace",
                    "Signal via or pin requires explicit inset ports",
                    uid=f.uid,
                    layer=lid,
                    at=layout.holes[f.uid].xy,
                )

    # Only the centreline slicer sees this subset. All obstruction and return
    # checks below use the complete unfiltered physical inventory.
    # require() above already rejected every unconfirmed degenerate on these nets.
    lines = [
        board[0],
        *(
            s
            for s in k._children(board, "segment")
            if net_of(layout.table, s) in nets and k._xy(s, "start") != k._xy(s, "end")
        ),
    ]
    model = SimpleNamespace(nets=layout.table, layers=layout.order)
    layer = _resolve_layer(lines, model, kicad)
    field = _build_stack(job, routing.stack, routing.order.index(layer))
    refs = routing.adjacent(layer)
    tracks, direction = _parse_tracks(lines, model, nets, layer=layer)
    selected = _crop(tracks, direction, kicad.port_inset_mm)
    segments, slices = _slice(selected, direction)
    axes = sh.union_all([sh.LineString([s[0]["p"], s[-1]["q"]]) for s in selected])
    margin = max(a["w"] for s in selected for a in s) / 2 + kicad.clearance_mm
    corridor = axes.convex_hull.buffer(margin * 1.00031, quad_segs=32)
    if not layout.outline.covers(corridor) or (
        layout.curved and layout.outline.boundary.distance(corridor) <= SAG_MM + JOIN_MM
    ):
        raise Exclusion(
            "board_edge",
            "Edge or cutout in channel corridor",
            layer=layer,
            at=list(sh.shortest_line(layout.outline.boundary, corridor).coords[0]),
        )
    if not kicad.port_inset_mm:
        model.pads = {
            uid: k.shapes.copper(layout.faces[uid], p.net, p.geom)
            for uid, p in layout.pads.items()
            if p.net in nets
        }
        model.vias = []
        _check_pads(model, nets, tracks, corridor, layer=layer)
    for lid in [layer, *refs]:
        for f in layout.nearby(lid, corridor):
            if (
                lid == layer
                and f.net in nets
                and (f.kind == "LINE" or (f.kind == "PAD" and not kicad.port_inset_mm))
            ):
                continue
            if lid in refs and f.net == kicad.reference_net and f.kind == "FILL":
                continue
            reason = "neighbour_copper" if lid == layer else "reference_net_mismatch"
            if f.kind == "VOID":
                reason = "mechanical_hole"
            elif f.uid in layout.holes:
                reason = "via_near_trace"
            elif f.kind == "PAD" and f.net in nets:
                reason = "pad_inside_window"
            elif f.kind == "UNRESOLVED":
                reason = layout.blockers[f.uid]["reason"]
            raise Exclusion(
                reason,
                f"{f.uid} in channel corridor on {lid}",
                uid=f.uid,
                layer=lid,
                at=list(sh.shortest_line(f.geom, corridor).coords[0]),
            )
    regions = [_reference(routing, lid, kicad.reference_net, axes, corridor) for lid in refs]
    direct = routing.returns(kicad.reference_net, regions)
    if len(refs) == 2 and not direct:
        raise Exclusion("unlinked_references", "No direct via linking both saved plane regions")
    resolved = [Segment.model_validate(s) for s in segments]
    check_segments(resolved, field, job.lines)
    return Geometry(
        resolved,
        {
            "type": "kicad",
            "board_sha256": board.board_sha256,
            "net_names": nets,
            "y_axis": "down",
            "signal_layer": layer,
            "reference_net": kicad.reference_net,
            "reference_layers": refs,
            "clearance_mm": kicad.clearance_mm,
            "port_inset_mm": kicad.port_inset_mm,
            "slices": slices,
            "stackup": routing.stack,
            "resolved_stackup": field.model_dump(),
            "reference_vias_mm": [h.xy for h in direct],
            "warnings": [
                *routing.stack["warnings"],
                "Only saved copper between ideal ports. No pads, vias or local fringe-field model.",
            ],
        },
    )


def select_channel(board, job):
    try:
        return _select(board, job)
    except UnsupportedBoard as exc:
        raise Exclusion(exc.code, str(exc), layer=job.kicad.signal_layer, at=exc.coordinates_mm) from exc
