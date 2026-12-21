"""One per-snapshot copper inventory for the EasyEDA board analyses.

Retain even unconnected metal and foreign lands until interference checks are done.
Drilling is deferred to the sheet solver, which cuts the *outer* barrel once.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property

import shapely as sh

from .geometry import Exclusion, screen_board, solid_fill
from .reader import COPPER, DRAWING_LAYERS, Board, layer_no, mm, number


@dataclass(frozen=True)
class Feature:
    uid: str
    kind: str
    net: str
    geom: sh.Polygon
    support: sh.Geometry  # polygon, true center or trace centerline
    radius: float = 0.0

    def intersects(self, geometry, distance=0.0):
        return self.support.distance(geometry) <= self.radius + distance + 1e-9


@dataclass(frozen=True)
class Hole:
    uid: str
    net: str
    xy: list[float]
    drill_mm: float
    land_mm: float


@dataclass(frozen=True)
class Layout:
    outline: sh.Polygon
    layers: dict[int, list[Feature]]
    pads: dict[str, Feature]
    holes: dict[str, Hole]

    @staticmethod
    def _bounds(geometry, radius):
        a, b, c, d = geometry.bounds
        return sh.box(a - radius, b - radius, c + radius, d + radius)

    @cached_property
    def trees(self):
        return {
            lid: sh.STRtree([self._bounds(f.support, f.radius) for f in items])
            for lid, items in self.layers.items()
        }

    def nearby(self, lid, area, distance=0.0):
        # Inscribed circles and rounded trace caps are used only for meshing.
        # Test exact centerline distances before excluding unselected copper.
        for i in self.trees[lid].query(self._bounds(area, distance + 1e-9)):
            feature = self.layers[lid][i]
            if feature.intersects(area, distance):
                yield feature


def _center(row):
    return [mm(row.get(k)) for k in ("centerX", "centerY")]


def _disk(xy, diameter):
    return sh.Point(xy).buffer(diameter / 2, quad_segs=24)


def _pad(uid, item):
    lid = layer_no(item.get("layerId"))
    xy = _center(item)
    data = item.get("defaultPad")
    angle = number(item.get("padAngle"), "pad rotation")
    if (
        lid not in (1, 2, 12)
        or not isinstance(data, dict)
        or data.get("radius")
        or data.get("cornerRadius")
        or any(
            item.get(k)
            for k in ("holeOffsetX", "holeOffsetY", "holeOffset", "holeRotation", "customPad", "mirror")
        )
        or item.get("padType", "NORMAL") != "NORMAL"
        or any(
            item.get(k)
            for k in (
                "specialPad",
                "padOffsetX",
                "padOffsetY",
                "relativeAngle",
                "unusedInnerLayers",
                "partitionId",
                "refs",
            )
        )
        or angle % 90
    ):
        raise Exclusion(
            "unsupported_pad",
            "Require an orthogonal rectangular or circular pad with no overrides",
            uid=uid,
            layer=lid,
            at=xy,
        )
    w, h = (mm(data.get(k)) for k in ("width", "height"))
    if angle % 180:
        w, h = h, w
    if min(w, h) <= 0:
        raise Exclusion("unsupported_pad", "Nonpositive pad size", uid=uid, at=xy, layer=lid)
    if data.get("padType") == "RECT":
        x, y = xy
        shape = sh.box(
            round(x - w / 2, 12), round(y - h / 2, 12), round(x + w / 2, 12), round(y + h / 2, 12)
        )
    elif data.get("padType") == "ELLIPSE" and w == h:
        shape = _disk(xy, w)
    else:
        raise Exclusion("unsupported_pad", "Unknown or noncircular pad shape", uid=uid, at=xy, layer=lid)
    hole = item.get("hole")
    if hole is None and lid != 12:
        return shape, None
    if (
        lid != 12
        or item.get("plated") is not True
        or not isinstance(hole, dict)
        or hole.get("holeType") != "ROUND"
        or set(hole)
        - {"holeType", "width", "height", "cornerRadius", "offsetX", "offsetY", "centerX", "centerY"}
        or hole.get("cornerRadius")
        or hole.get("width") != hole.get("height")
        or any(hole.get(k) for k in ("offsetX", "offsetY", "centerX", "centerY"))
        or not 0 < mm(hole.get("width")) < min(w, h)
    ):
        raise Exclusion(
            "unsupported_pad",
            "Need a concentric round plated through hole with all lands",
            uid=uid,
            layer=lid,
            at=xy,
        )
    return shape, Hole(uid, item.get("netName"), xy, mm(hole["width"]), min(w, h))


def _via(uid, item):
    at = _center(item)
    if (
        item.get("viaType") != "NORMAL"
        or item.get("ruleName") != ""
        or item.get("unusedInnerLayers")
        or item.get("partitionId")
        or any(
            k in item
            for k in (
                "layerId",
                "startLayer",
                "endLayer",
                "startLayerId",
                "endLayerId",
                "fromLayer",
                "toLayer",
                "blind",
                "buried",
            )
        )
        or not isinstance(item.get("netName"), str)
    ):
        raise Exclusion(
            "unsupported_via",
            "Need ordinary through vias, no layer rule or hidden lands",
            uid=uid,
            at=at,
        )
    drill, land = (mm(item.get(k)) for k in ("holeDiameter", "viaDiameter"))
    if not 0 < drill < land:
        raise Exclusion(
            "invalid_via", "Expected a positive finished hole and annular land", uid=uid, at=at
        )
    return _disk(at, land), Hole(uid, item["netName"], at, drill, land)


def _planar(kind, uid, row):
    lid = layer_no(row.get("layerId"))
    if row.get("partitionId") or lid in (11, 12):
        raise Exclusion("unsupported_layer", f"Ambiguous {kind} layer or partition", uid=uid, layer=lid)
    if lid not in COPPER:
        if lid not in DRAWING_LAYERS:
            raise Exclusion(
                "unsupported_layer",
                f"Unknown physical effect of {kind} on layer {lid}",
                uid=uid,
                layer=lid,
            )
        return None
    if kind == "LINE":
        p = [mm(row.get(k)) for k in ("startX", "startY")]
        q = [mm(row.get(k)) for k in ("endX", "endY")]
        width = mm(row.get("width"))
        if p == q or width <= 0:
            raise Exclusion(
                "invalid_line", "Nonpositive trace length or width", at=p, uid=uid, layer=lid
            )
        return sh.LineString([p, q]).buffer(width / 2, quad_segs=16)
    if kind == "FILL":
        return solid_fill(uid, row)
    raise Exclusion("unresolved_copper", "A POUR boundary is not saved copper", layer=lid, uid=uid)


def extract(board: Board, *, plane_projection=False) -> Layout:
    outline = screen_board(board, placed=True, plane_projection=plane_projection)
    # Only the plane extractor intersects saved fills with the full drilled profile.
    fill_extent = sh.Polygon(outline.exterior) if plane_projection else outline
    physical = [row["id"] for row in board.stack() if row["copper"]]
    layers = {lid: [] for lid in physical}
    pads, holes = {}, {}
    ids = set()

    def add(kind, uid, row, shape, hole=None):
        net = row.get("netName")
        if not isinstance(net, str):
            raise Exclusion(
                "invalid_net", "Expected a copper net name", uid=uid, layer=row.get("layerId")
            )
        if uid in ids:
            raise Exclusion("duplicate_copper_id", "Conflicting physical object IDs", uid=uid)
        ids.add(uid)
        support, radius = shape, 0.0
        if kind == "VIA" or (kind == "PAD" and row["defaultPad"]["padType"] == "ELLIPSE"):
            support = sh.Point(_center(row))
            diameter = hole.land_mm if hole else mm(row["defaultPad"]["width"])
            radius = diameter / 2
        elif kind == "LINE":
            support = sh.LineString(
                [[mm(row[f"{end}{axis}"]) for axis in ("X", "Y")] for end in ("start", "end")]
            )
            radius = mm(row["width"]) / 2
        feature = Feature(uid, kind, net, shape, support, radius)
        if kind == "PAD":
            pads[uid] = feature
        if hole:
            holes[uid] = hole
        for lid in physical if hole else (row["layerId"],):
            if (
                lid not in layers
                or not (fill_extent if kind == "FILL" else outline).covers(shape)
                or (radius and support.distance(outline.boundary) + 1e-9 < radius)
            ):
                raise Exclusion(
                    "invalid_extent",
                    "Copper outside stack or board outline",
                    uid=uid,
                    layer=lid,
                    at=list(shape.centroid.coords[0]),
                )
            layers[lid].append(feature)

    for uid, row in board.placement.pads.items():
        add("PAD", uid, row, *_pad(uid, row))
    for kind in ("LINE", "FILL", "POUR"):
        for uid, row in board.rows(kind):
            geom = _planar(kind, uid, row)
            if geom is not None:
                add(kind, uid, row, geom)
    for uid, row in board.rows("VIA"):
        add("VIA", uid, row, *_via(uid, row))
    return Layout(outline, layers, pads, holes)
