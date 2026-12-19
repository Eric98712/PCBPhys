"""Geometry used only by the read-only KiCad adapter. Coordinates stay in mm."""

from collections import Counter
from math import cos, radians, sin

from shapely import LineString, MultiLineString, Point, Polygon, box, line_merge
from shapely.affinity import rotate, translate

from .core import current

# Inscribed regular 128-gon for a circle. Radial error < 0.000302 * radius.
_QUADRANT = 32


def copper(layer: str, net: str, polygon: Polygon) -> dict:
    if not polygon.is_valid or polygon.area <= 0:
        raise ValueError(f"Invalid or empty KiCad polygon on {layer} for {net!r}")

    def ring(path):
        return [list(xy) for xy in path.coords[:-1]]

    return {
        "layer": layer,
        "net": net,
        "outline_mm": ring(polygon.exterior),
        "holes_mm": [ring(path) for path in polygon.interiors],
    }


def track(start, end, width: float) -> Polygon:
    if width <= 0 or start == end:
        raise ValueError("KiCad segment must have positive length and width")
    return LineString((start, end)).buffer(width / 2, quad_segs=_QUADRANT, cap_style="round")


def pad_position(origin, local) -> tuple[float, float]:
    # KiCad board y points down. Back-side coordinates are already flipped in the file.
    x, y, angle = origin
    dx, dy, _ = local
    a = radians(-angle)
    return x + dx * cos(a) - dy * sin(a), y + dx * sin(a) + dy * cos(a)


def pad_shape(shape: str, size, center, angle: float, ratio: float | None = None) -> Polygon:
    w, h = size
    if min(size) <= 0:
        raise ValueError("KiCad pad dimensions must be positive")
    if shape == "circle" and w == h:
        return Point(center).buffer(w / 2, quad_segs=_QUADRANT)
    if shape == "oval":
        ratio = 0.5
    elif shape == "rect":
        ratio = 0.0
    elif shape != "roundrect" or ratio is None or not 0 <= ratio <= 0.5:
        raise ValueError(f"Unsupported KiCad pad shape or dimensions for {shape!r}")

    # A disk swept over the inset rectangle, segment, or point.
    radius = min(size) * ratio
    a, b = w / 2 - radius, h / 2 - radius
    if radius == 0:
        land = box(-a, -b, a, b)
    elif a == b == 0:
        land = Point(0, 0).buffer(radius, quad_segs=_QUADRANT)
    elif a == 0 or b == 0:
        land = track((-a, -b), (a, b), 2 * radius)
    else:
        land = box(-a, -b, a, b).buffer(radius, quad_segs=_QUADRANT)
    # Pad orientation in a board file is already absolute.
    return translate(rotate(land, -angle, origin=(0, 0)), *center)


def board_outline(edges: list) -> Polygon:
    outline = line_merge(MultiLineString(edges))
    if not isinstance(outline, LineString) or not outline.is_ring:
        raise ValueError("KiCad Edge.Cuts must be one closed simple contour without cutouts")
    return Polygon(outline)


def filled_polygon(points: list) -> Polygon:
    """Read a simple fill or a KiCad fractured fill with exact out-and-back bridges."""
    if (core := current()) is not None:
        return core.geometry.fill(points, _filled)
    return _filled(points)


def _filled(points):
    polygon = Polygon(points)
    if polygon.is_valid:
        return polygon
    # A hole can be stored by walking to it and returning along the same line.
    # Never approximate a repair of self-intersections (e.g. via buffer(0)).
    if points[0] == points[-1]:
        points = points[:-1]
    counts = Counter(zip(points, points[1:] + points[:1]))
    error = "Ambiguous or self-intersecting KiCad filled_polygon"
    if any(count != 1 or a == b for (a, b), count in counts.items()):
        raise ValueError(error)
    bridges = [(a, b) for a, b in counts if (b, a) in counts]
    boundary = [(a, b) for a, b in counts if (b, a) not in counts]
    if not bridges or not boundary:
        raise ValueError(error)
    lines = line_merge(MultiLineString(boundary))
    if not isinstance(lines, MultiLineString) or not all(line.is_ring for line in lines.geoms):
        raise ValueError(error)
    shell, *holes = sorted(lines.geoms, key=lambda line: Polygon(line).area, reverse=True)
    result = Polygon(shell, holes)
    if not result.is_valid or not result.covers(MultiLineString(bridges)):
        raise ValueError(error)
    return result
