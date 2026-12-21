"""Controlled tessellation of KiCad circular arcs and board profiles (mm)."""

from __future__ import annotations

import itertools
import math
from collections import Counter

import shapely as sh

from .. import kicad as k
from ..jlceda.geometry import Exclusion

# The import error is geometric. A numerical mesh check cannot bound it.
SAG_MM = 0.0001
JOIN_MM = 0.0001
_MAX_STEPS = 16384


def _samples(origin, radius, first, last, sweep):
    if not math.isfinite(radius) or radius <= 1e-9 or not 0 < abs(sweep) <= math.tau:
        raise ValueError("Invalid circular arc")
    # 2 R sin²(step / 4) is the sagitta. Limit large steps even for tiny arcs.
    step = min(math.pi / 16, 4 * math.asin(math.sqrt(min(1, SAG_MM / (2 * radius)))))
    if not step or abs(sweep) / step > _MAX_STEPS:
        raise Exclusion("curve_budget", "Too many chords for the requested arc", at=list(first))
    n = math.ceil(abs(sweep) / step)
    x, y = origin
    angle = math.atan2(first[1] - y, first[0] - x)
    points = [first]
    for i in range(1, n):
        a = angle + sweep * i / n
        points.append((x + radius * math.cos(a), y + radius * math.sin(a)))
    points.append(last)
    return points


def _arc_points(item):
    start, end = k._xy(item, "start"), k._xy(item, "end")
    if not k._children(item, "angle"):
        return start, k._xy(item, "mid"), end
    if str(item[0]) not in ("gr_arc", "fp_arc") or k._children(item, "mid"):
        raise ValueError("Conflicting or unsupported KiCad arc encoding")
    # Legacy drawing arcs store the centre in start and the first point in end.
    # Board +Y is down, so a positive sweep is clockwise on the drawing.
    angle = k._number(k._one(item, "angle"))
    if not 0 < abs(angle) < 360:
        raise ValueError("Invalid legacy drawing arc sweep")
    x, y = start
    dx, dy = end[0] - x, end[1] - y

    def point(degrees):
        t = math.radians(degrees)
        return x + dx * math.cos(t) - dy * math.sin(t), y + dx * math.sin(t) + dy * math.cos(t)

    return end, point(angle / 2), point(angle)


def arc(item):
    """Return chords through all three points and the exact centreline length."""
    a, b, c = _arc_points(item)
    u, v = b[0] - a[0], b[1] - a[1]
    x, y = c[0] - a[0], c[1] - a[1]
    det = 2 * (u * y - x * v)
    if not math.isfinite(det) or abs(det) <= max(u * u + v * v, x * x + y * y) * 1e-13:
        raise ValueError("Degenerate three-point arc")
    h = ((u * u + v * v) * y - (x * x + y * y) * v) / det
    j = ((x * x + y * y) * u - (u * u + v * v) * x) / det
    center = a[0] + h, a[1] + j
    radius = math.hypot(h, j)
    if not math.isfinite(radius) or math.ulp(radius) > SAG_MM / 100:
        raise ValueError("Poorly conditioned arc radius")
    angles = [math.atan2(p[1] - center[1], p[0] - center[0]) for p in (a, b, c)]
    sign = 1 if det > 0 else -1
    ab, bc = [sign * ((sign * (q - p)) % math.tau) for p, q in itertools.pairwise(angles)]
    if abs(ab + bc) >= math.tau:
        raise ValueError("Ambiguous arc sweep")
    points = _samples(center, radius, a, b, ab)[:-1] + _samples(center, radius, b, c, bc)
    return sh.LineString(points), radius * abs(ab + bc)


def edge(item):
    kind = str(item[0]).split("_", 1)[-1]
    if kind == "arc":
        return list(arc(item)[0].coords)
    if kind == "circle":
        origin, p = k._xy(item, "center"), k._xy(item, "end")
        return _samples(origin, math.dist(p, origin), p, p, math.tau)
    if kind == "poly":
        pts = k._points(item)
        return pts if pts[0] == pts[-1] else [*pts, pts[0]]
    if kind == "rect":
        a, b = k._xy(item, "start"), k._xy(item, "end")
        x, u = sorted((a[0], b[0]))
        y, v = sorted((a[1], b[1]))
        r = k._number(k._one(item, "radius")) if k._children(item, "radius") else 0
        if x == u or y == v or not 0 <= 2 * r <= min(u - x, v - y):
            raise ValueError("Invalid Edge.Cuts rectangle or corner radius")
        if not r:
            return list(sh.box(*a, *b).exterior.coords)
        points = []
        for origin, start, end in (
            ((u - r, y + r), (u - r, y), (u, y + r)),
            ((u - r, v - r), (u, v - r), (u - r, v)),
            ((x + r, v - r), (x + r, v), (x, v - r)),
            ((x + r, y + r), (x, y + r), (x + r, y)),
        ):
            points.extend(_samples(origin, r, start, end, math.pi / 2))
        return list(sh.remove_repeated_points(sh.LineString([*points, points[0]])).coords)
    if kind == "line" and not k._children(item, "radius"):
        a, b = k._xy(item, "start"), k._xy(item, "end")
        if a != b:
            return [a, b]
    raise ValueError(f"Unsupported or degenerate Edge.Cuts {kind}")


def contours(lines):
    """Require one outer ring and disjoint interior cutouts. No polygon repair."""
    if not lines:
        raise Exclusion("missing_outline", "A closed Edge.Cuts is required")
    ends = Counter(p for line in lines for p in (line[0], line[-1]))
    if max(ends.values()) > 2:
        raise Exclusion("invalid_outline", "Branched Edge.Cuts")
    loose = [p for p, degree in ends.items() if degree == 1]
    tree = sh.STRtree([sh.Point(p) for p in loose])
    joins = []
    for i, p in enumerate(loose):
        near = [j for j in tree.query(sh.Point(p), predicate="dwithin", distance=JOIN_MM) if j != i]
        if len(near) != 1:
            err = Exclusion(
                "invalid_outline", "Open or ambiguous Edge.Cuts", at=list(p), layer="Edge.Cuts"
            )
            err.marker["join_limit_mm"] = JOIN_MM
            err.marker["candidates_in_tolerance"] = len(near)
            other = min((q for q in loose if q != p), key=lambda q: math.dist(p, q), default=None)
            if other is not None:
                err.marker.update(nearest_endpoint_mm=list(other), gap_mm=math.dist(p, other))
            raise err
        if near[0] > i:
            joins.append([p, loose[near[0]]])
    merged = sh.line_merge(sh.MultiLineString([*lines, *joins]))
    rings = sorted(sh.get_parts(merged), key=lambda r: sh.Polygon(r).area, reverse=True)
    if not rings or any(not r.is_ring for r in rings):
        raise Exclusion("invalid_outline", "Edge.Cuts rings must be closed and simple")
    poly = sh.Polygon(rings[0], rings[1:])
    if not poly.is_valid or not poly.boundary.is_simple or not poly.area:
        raise Exclusion("invalid_outline", "Expected one outline with separate internal cutouts")
    return poly, [{"start_mm": list(a), "end_mm": list(b), "gap_mm": math.dist(a, b)} for a, b in joins]
