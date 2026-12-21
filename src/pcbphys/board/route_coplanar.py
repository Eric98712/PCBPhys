"""Prove constant mirrored rail clearances over intervals of a saved fill.

Only same-reference FILL polygons are candidates. No signal, pads, vias, tracks
or other obstacles are removed. Ground potential is an explicit local boundary
condition, not a claim about stitching impedance or the end-to-end return.
"""

from collections import defaultdict
from itertools import pairwise

import numpy as np
import shapely as sh

from .route_reference import _subtract

# One nanometre covers coordinate quantization, not a routing tolerance.
_EPS = 1e-6


def _local(plane, axis, radius, guard):
    origin = np.array(axis.coords[0])
    u = (np.array(axis.coords[-1]) - origin) / axis.length
    axes = np.array([u, [-u[1], u[0]]])
    box = sh.box(-guard, -radius, axis.length + guard, radius)
    cut = sh.intersection(plane, sh.transform(box, lambda xy: origin + xy @ axes))
    return sh.transform(cut, lambda xy: (xy - origin) @ axes.T)


def _rails(fill, half, clearance, minimum):
    sides = [defaultdict(list), defaultdict(list)]
    for poly in sh.get_parts(fill):
        if poly.geom_type != "Polygon":
            continue
        for ring in sh.get_rings(poly):
            xy = sh.get_coordinates(ring)
            for i in np.flatnonzero(
                (abs(np.diff(xy[:, 1])) <= _EPS) & (abs(np.diff(xy[:, 0])) >= minimum)
            ):
                x, y = xy[i]
                u, v = xy[i + 1]
                gap = abs((y + v) / 2) - half
                if _EPS < gap < clearance:
                    sides[int(y > 0)][round(float(gap), 6)].append(tuple(sorted((float(x), float(u)))))
    for gap in sorted(sides[0].keys() & sides[1].keys()):
        for a, b in sides[0][gap]:
            for c, d in sides[1][gap]:
                lo, hi = max(a, c), min(b, d)
                if hi - lo >= minimum:
                    yield lo, hi, gap


def _intervals(fill, axis, half, clearance, height, minimum):
    guard = max(clearance, 3 * height)
    local = _local(fill, axis, half + clearance + 4 * height, guard + _EPS * 4)
    # Require continuous metal through the clearance corridor and at least
    # three dielectric heights of ground beyond both inner edges. Project
    # all holes / intrusions, not just samples at the ends and midpoint.
    for a, b, gap in _rails(local, half, clearance, minimum + 2 * guard):
        edge = half + gap
        outer = max(half + clearance, edge + 3 * height)
        cuts = []
        for shape in (
            sh.intersection(sh.box(a, -edge + _EPS, b, edge - _EPS), local),
            sh.difference(sh.box(a, edge + _EPS, b, outer), local),
            sh.difference(sh.box(a, -outer, b, -edge - _EPS), local),
        ):
            for piece in sh.get_parts(shape):
                if not piece.is_empty:
                    lo, _, hi, _ = piece.bounds
                    cuts.append((lo, hi))
        for x, y in _subtract([(a, b)], sorted(cuts)):
            lo, hi = max(0.0, x + guard), min(axis.length, y - guard)
            if hi - lo >= minimum:
                yield lo, hi, gap


def screen(s, req, run, axis, field, obstacles):
    """Subtract only certified CPWG intervals from same-layer reference masks."""
    masks = [
        o
        for o in obstacles
        if o.get("kind") == "FILL" and o["layer"] == run["layer"] and o.get("net") == req.reference_net
    ]
    minimum = req.min_window_mm or req.clearance_mm
    if not masks or axis.length < minimum:
        return
    fill = s.planes.get((run["layer"], req.reference_net))
    if fill is None:
        return
    intervals = sorted(
        _intervals(fill, axis, run["width_mm"] / 2, req.clearance_mm, field.max_height, minimum)
    )
    if not intervals or any(a[1] > b[0] for a, b in pairwise(intervals)):
        return
    run["coplanar_intervals"] = intervals
    cuts = [(a, b) for a, b, _ in intervals]
    for o in masks:
        o["offsets_mm"] = _subtract(o["offsets_mm"], cuts)


def section(run, lo, hi):
    for a, b, g in run.get("coplanar_intervals", ()):
        if a - 1e-9 <= lo and hi <= b + 1e-9:
            return {
                "basis": "grounded_coplanar",
                "geometry": {
                    "type": "cpwg",
                    "coplanar_gap_mm": [g, g],
                    "grounding": "ideal_reference_net",
                    "signoff_eligible": False,
                },
            }
    return {}
