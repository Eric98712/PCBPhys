"""Geometric evidence about saved reference copper. No path, field or SI is inferred."""

from __future__ import annotations

from math import fsum

import shapely as sh

from ..jlceda.windows import _clearance


def _range(axis, a, b):
    return {
        "start_mm": list(axis.interpolate(a).coords[0]),
        "end_mm": list(axis.interpolate(b).coords[0]),
        "length_mm": b - a,
        "offset_mm": [a, b],
    }


def _ranges(axis, shape):
    spans = []
    for part in sh.get_parts(shape):
        if part.geom_type in ("MultiLineString", "GeometryCollection"):
            spans.extend(_ranges(axis, part))
        if part.geom_type == "LineString" and part.length > 0:
            start, end = sorted(axis.project(sh.Point(part.coords[i])) for i in (0, -1))
            spans.append([start, end])
    return sorted(spans)


def _projection(s, req, run, axis):
    """Measure saved reference fills only. Do not infer return current or a valid cross-section."""
    # Union excluded offsets in one dimension. Re-differencing a clipped
    # diagonal against its parent line loses collinearity after rounding.
    gaps = []
    rows = []
    for layer in run["reference_layers"]:
        fill = s.planes.get((layer, req.reference_net))
        missing = axis if fill is None else axis.difference(fill)
        offsets = _ranges(axis, missing)
        gaps.extend(offsets)
        rows.append(
            {
                "layer": layer,
                "fill_present": fill is not None,
                "covered_mm": max(0.0, axis.length - fsum(b - a for a, b in offsets)),
                "gaps": [_range(axis, a, b) for a, b in offsets],
            }
        )
    merged = []
    for start, end in sorted(gaps):
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return {
        "layers": rows,
        "common_mm": max(0.0, axis.length - fsum(b - a for a, b in merged)),
        "gaps": [_range(axis, a, b) for a, b in merged],
    }


def corridor_obstacles(s, req, run, axis, refs, radius, between=()):
    """Same boundary and metal conventions for adjacent and nonadjacent projections."""
    lid = run["layer"]
    for marker, region in s.local_reference(req.reference_net):
        if region.distance(axis) <= radius + 1e-5:
            offsets = _ranges(axis, axis.intersection(region.buffer(_clearance(radius), quad_segs=32)))
            if offsets:
                yield {**marker, "offsets_mm": offsets}
    key = lid, tuple(refs), req.reference_net, radius
    if key not in s.inset_cache:
        shapes = [(lid, s.layout.outline), *((r, s.planes[r, req.reference_net]) for r in refs)]
        inset = [(k, geom.buffer(-_clearance(radius), quad_segs=32)) for k, geom in shapes]
        if len(s.inset_cache) < 256:
            s.inset_cache[key] = inset
    else:
        inset = s.inset_cache[key]
    for layer, inner in inset:
        if not inner.covers(axis):
            yield {
                "reason": "board_edge" if layer == lid else "reference_margin",
                "layer": layer,
                "offsets_mm": _ranges(axis, axis.difference(inner)),
            }
    for layer in [lid, *refs, *between]:
        for g in s.layout.nearby(layer, axis, radius + 1e-5):
            if layer == lid and g.uid in run["line_ids"]:
                continue
            if layer in refs and g.kind == "FILL" and g.net == req.reference_net:
                continue
            # A large saved pour often borders hundreds of consecutive runs.
            # The offset is invariant within this snapshot and exact radius.
            cache_key = layer, g.uid, radius, g.radius
            mask = s.fill_cache.get(cache_key)
            if mask is None:
                mask = g.support.buffer(_clearance(radius + g.radius), quad_segs=32)
                if g.kind == "FILL" and len(s.fill_cache) < 128:
                    s.fill_cache[cache_key] = mask
            offsets = _ranges(axis, axis.intersection(mask))
            if offsets:
                yield {
                    "reason": "nearby_copper" if layer == lid else "reference_obstructed",
                    "object_id": g.uid,
                    "layer": layer,
                    "net": g.net,
                    "kind": g.kind,
                    "offsets_mm": offsets,
                }


def _subtract(spans, cuts):
    """Difference of sorted non-overlapping spans and sorted (possibly overlapping) cuts."""
    result = []
    i = 0
    for start, stop in spans:
        while i < len(cuts) and cuts[i][1] <= start:
            i += 1
        while i < len(cuts) and cuts[i][0] < stop:
            a, b = cuts[i]
            if a > start:
                result.append([start, a])
            start = max(start, b)
            if start >= stop:
                break
            i += 1
        if start < stop:
            result.append([start, stop])
    return result


def _measure(intervals):
    return fsum(b - a for a, b in intervals)


def _between_copper(s, axis, between, projected):
    blocked = []
    for layer in between:
        for f in s.layout.nearby(layer, axis):
            # Round caps and lands are enclosed by a conservative offset. A
            # polygonal pad uses its saved footprint, not the bounding box.
            mask = f.support.buffer(_clearance(f.radius), quad_segs=32) if f.radius else f.geom
            cuts = _ranges(axis, axis.intersection(mask))
            if not cuts:
                continue
            hits = _subtract(projected, _subtract(projected, cuts))
            if hits:
                blocked.append(
                    {
                        "layer": layer,
                        "object_id": f.uid,
                        "net": f.net,
                        "kind": f.kind,
                        "offsets_mm": hits,
                    }
                )
    return blocked


def _observe(s, req, run, axis, index, target, between, projected):
    layers = s.stack["layers"]
    h = (
        abs(layers[index]["z_mm"] - layers[target]["z_mm"])
        - (layers[index]["thickness_um"] + layers[target]["thickness_um"]) / 2000
    )
    if h <= 0:
        raise ArithmeticError("Nonpositive separation of copper faces")
    clearance = max(5 * h, req.clearance_mm)
    radius = run["width_mm"] / 2 + clearance
    level = s.order[target]
    blocked = _between_copper(s, axis, between, projected)
    raw = sorted(pair for ob in blocked for pair in ob["offsets_mm"])
    visible = _subtract(projected, raw)
    corridor = visible
    if corridor:
        for obstacle in corridor_obstacles(s, req, run, axis, [level], radius, between):
            corridor = _subtract(corridor, obstacle["offsets_mm"])
            if not corridor:
                break
    return {
        "reference_layer": level,
        "intermediate_layers": between,
        "face_gap_mm": h,
        "clearance_mm": clearance,
        "projected_mm": _measure(projected),
        "unobstructed_mm": _measure(visible),
        "corridor_mm": _measure(corridor),
        "projected": [_range(axis, a, b) for a, b in projected],
        "intervening_copper": blocked,
        "unobstructed": [_range(axis, a, b) for a, b in visible],
        "corridor": [_range(axis, a, b) for a, b in corridor],
    }


def distant_reference(s, req, run, axis):
    """First farther matching fill at each missing offset, independently on each side.

    Even a fully unobstructed projection must never enter the ordinary window
    list or qualify a circuit. This says nothing about the intervening resin,
    image currents in other conductors, return connections, or fringing.
    """
    index = s.order.index(run["layer"])
    results = []
    for row in run["reference_projection"]["layers"]:
        remaining = [g["offset_mm"] for g in row["gaps"]]
        step = s.order.index(row["layer"]) - index
        for j in range(index + 2 * step, len(s.order) if step > 0 else -1, step):
            if not remaining:
                break
            fill = s.planes.get((s.order[j], req.reference_net))
            if fill is None:
                continue
            projected = _subtract(remaining, _ranges(axis, axis.difference(fill)))
            if not projected:
                continue
            between = s.order[index + step : j : step]
            results.append(_observe(s, req, run, axis, index, j, between, projected))
            remaining = _subtract(remaining, projected)
    return results
