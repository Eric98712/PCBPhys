"""Project two saved copper footprints onto a common, perforated FEM domain."""

from __future__ import annotations

import shapely as sh

from ..pdn.cavity import Unsupported
from ..pdn.schema import Port
from .schema import patch


def overlap_regions(power, reference) -> list[sh.Polygon]:
    """Keep positive-area components only. A shared point or line cannot carry sheet current."""
    common = power.intersection(reference)
    # A geometry collection can contain a multipolygon alongside contact lines.
    regions = [
        sh.normalize(sh.remove_repeated_points(part))
        for part in sh.get_parts(sh.get_parts(common))
        if isinstance(part, sh.Polygon) and part.area > 0
    ]
    return sorted(regions, key=lambda p: (p.bounds, p.area, p.wkb))


def port_region(regions: list[sh.Polygon], port: Port) -> int:
    """Return a zero-based component index. Match FEM's strict inner-edge rule."""
    contact = patch(port)
    hole = False
    for i, area in enumerate(regions):
        if area.covers(contact) and not any(r.intersects(contact) for r in area.interiors):
            return i
        if sh.Polygon(area.exterior).covers(contact):
            hole = True
    if hole:
        raise Unsupported("port_hole_overlap", f"Port {port.id} touches or overlaps a void")
    raise Unsupported("port_outside_overlap", f"Port {port.id} is not inside one common copper region")


def polygon_rings(area: sh.Polygon) -> dict:
    """Serialize open coordinate lists without repairing, filling or simplifying boundaries."""
    if not area.is_valid or not area.boundary.is_simple:
        raise Unsupported("invalid_holes", "Expected a simple outline and strictly separate holes")
    outer, *holes = [sh.get_coordinates(ring)[:-1].tolist() for ring in sh.get_rings(area)]
    return {"outline_mm": outer, "holes_mm": holes}
