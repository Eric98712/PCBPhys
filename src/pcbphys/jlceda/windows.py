"""Choose a local straight span without editing the board or inventing launches."""

from __future__ import annotations

import math

import shapely as sh

from .geometry import Exclusion


def _clearance(radius):
    # Conservative circular offset. GEOS buffers use inscribed polygonal arcs.
    # The selected span is checked again with the original, exact distances.
    return (radius + 1e-6) / math.cos(math.pi / (4 * 32))


def longest_window(layout, req, references):
    """Longest clear interval on a single saved LINE, in the file's drawing direction."""
    lid = req.signal_layer
    signal = req.nets[0]
    candidates = [f for f in layout.layers[lid] if f.kind == "LINE" and f.net == signal]
    if not candidates:
        raise Exclusion("missing_line", f"No LINE on {signal} on layer {lid}", layer=lid)
    minimum = req.min_window_mm if req.min_window_mm is not None else req.clearance_mm
    planes = []
    for layer in references:
        copper = [
            f.geom for f in layout.layers[layer] if f.kind == "FILL" and f.net == req.reference_net
        ]
        if not copper:
            raise Exclusion("missing_fill", f"No saved {req.reference_net} FILL on {layer}", layer=layer)
        planes.append(sh.union_all(copper))
    safe_by_width = {}
    best = None
    common = layout.outline
    for plane in planes:
        common = common.intersection(plane)
    for f in sorted(candidates, key=lambda f: (-f.support.length, f.uid)):
        axis = f.support
        if best and axis.length <= best[0]:
            break
        radius = f.radius + req.clearance_mm
        if radius not in safe_by_width:
            safe_by_width[radius] = common.buffer(-_clearance(radius), quad_segs=32)
        clear = axis.intersection(safe_by_width[radius])
        if clear.is_empty:
            continue
        masks = []
        for layer in (lid, *references):
            for other in layout.nearby(layer, axis, radius):
                if other.uid == f.uid:
                    continue
                if layer != lid and other.kind == "FILL" and other.net == req.reference_net:
                    continue
                masks.append(other.support.buffer(_clearance(radius + other.radius), quad_segs=32))
        if masks:
            clear = clear.difference(sh.union_all(masks))
        for part in sh.get_parts(clear):
            if not isinstance(part, sh.LineString) or part.length < 1e-5:
                continue
            a, b = sorted(axis.project(sh.Point(part.coords[i])) for i in (0, -1))
            if best is None or b - a > best[0]:
                best = b - a, f.uid, a, axis.length - b, axis.length
    if best is None or best[0] < minimum:
        first = candidates[0]
        available = best[0] if best else 0.0
        raise Exclusion(
            "no_clear_window",
            f"{signal}: longest isolated span {available:.6g} mm, need {minimum:g} mm with the requested reference and clearance",
            uid=best[1] if best else first.uid,
            layer=lid,
        )
    length, uid, start, end, original = best
    return {
        "line_ids": [uid],
        "selection": "longest_clear",
        "min_window_mm": minimum,
        "trim_from_line_start_mm": start,
        "trim_from_line_end_mm": end,
        "source_line_length_mm": original,
        "analyzed_length_mm": length,
    }
