"""Resolve physical layer order, verify saved solid copper, and retain original object IDs."""

from __future__ import annotations

from dataclasses import dataclass

from shapely import Polygon, box, union_all

from .reader import COPPER, DRAWING_LAYERS, MIL_MM, Board, keyed, layer_no, mm, number


class Exclusion(ValueError):
    def __init__(self, reason, message, *, at=None, layer=None, uid=None):
        super().__init__(message)
        self.reason = reason
        self.marker = {
            "kind": "model_exclusion",
            "reason": reason,
            "at_mm": at,
            "layer": layer,
            "object_id": uid,
            "root_cause": None,
        }


@dataclass(frozen=True)
class Stack:
    layers: list[dict]

    def index(self, lid):
        for i, row in enumerate(self.layers):
            if row["id"] == lid:
                return i
        raise Exclusion("missing_layer", f"Layer {lid} is missing from LAYER_PHYS", layer=lid)

    def layer(self, lid):
        return self.layers[self.index(lid)]

    def gap(self, lid, direction):
        """Return the next copper plane with one homogeneous substrate in between."""
        i = self.index(lid)
        step = i + direction
        if not 0 <= step < len(self.layers):
            return None
        j = i + 2 * direction
        if not 0 <= j < len(self.layers) or self.layers[step]["copper"] or not self.layers[j]["copper"]:
            raise Exclusion(
                "unsupported_stack", "Need exactly one dielectric between adjacent copper layers"
            )
        gap = self.layers[step]
        if gap["thickness_mm"] <= 0 or not 1 <= number(gap["er"], "permittivity") <= 30:
            raise ValueError("Invalid dielectric thickness or permittivity")
        return self.layers[j], gap


def stack(board: Board, unit: str) -> Stack:
    rows = board.stack()
    copper = [i for i, row in enumerate(rows) if row["copper"]]
    active = {
        keyed("LAYER", key)
        for key, row in board.rows("LAYER")
        if keyed("LAYER", key) in COPPER and row.get("use") in (1, True)
    }
    if (
        len(copper) < 2
        or rows[copper[0]]["id"] != 1
        or rows[copper[-1]]["id"] != 2
        or {rows[i]["id"] for i in copper} != active
    ):
        raise Exclusion(
            "unsupported_stack", "Require a complete physical stack and matching enabled copper layers"
        )
    rows = rows[copper[0] : copper[-1] + 1]
    scale = 0.1 if unit == "0.1mm" else MIL_MM
    if len({r["order"] for r in rows}) != len(rows):
        raise Exclusion("unsupported_stack", "Ambiguous LAYER_PHYS order")
    for row in rows:
        row["thickness_mm"] = round(row["raw_thickness"] * scale, 12)
        if row["thickness_mm"] <= 0:
            raise Exclusion("unsupported_stack", "Positive physical layer thickness required")
    return Stack(rows)


def polygon(path):
    """Strict linear R/closed polygon subset. Unsupported curves never become chords."""
    if not isinstance(path, list) or len(path) < 7:
        raise Exclusion("unsupported_path", "Expected a closed linear path or a sharp rectangle")
    if path[0] == "R" and len(path) == 7 and path[-2:] == [0, 0]:
        x, y, w, h = map(mm, path[1:5])
        if min(w, h) <= 0:
            raise ValueError("Invalid rectangle")
        return box(x, y - h, x + w, y)
    if path[2] != "L" or isinstance(path[0], str):
        raise Exclusion("unsupported_path", "Need a straight-edged known copper or board polygon")
    points = [(mm(path[0]), mm(path[1]))]
    i = 3
    while i < len(path):
        if path[i] == "L":
            i += 1
        if i + 1 >= len(path) or isinstance(path[i], str) or isinstance(path[i + 1], str):
            raise Exclusion("unsupported_path", "Curved or incomplete polygon path")
        points.append((mm(path[i]), mm(path[i + 1])))
        i += 2
    shape = Polygon(points)
    if not shape.is_valid or shape.area <= 0:
        raise ValueError("Invalid PCB contour")
    return shape


def solid_fill(uid, item):
    """Accept simple fills or one explicit shell with oppositely wound linear cutouts."""
    layer = item.get("layerId")
    paths = item.get("path")
    if (
        item.get("fillStyle") != "SOLID"
        or number(item.get("width"), "fill stroke") != 0
        or item.get("isBridgingCopper")
        or item.get("partitionId")
        or item.get("networkList")
        or item.get("refs")
        or any(item.get(k) for k in ("negative", "isNegative", "keepout", "cutout"))
        or not isinstance(paths, list)
        or not paths
    ):
        raise Exclusion(
            "unresolved_copper",
            "Require explicit single-net zero-stroke solid copper",
            layer=layer,
            uid=uid,
        )
    try:
        outer, *holes = [polygon(p) for p in paths]
    except ValueError as exc:
        raise Exclusion(getattr(exc, "reason", "invalid_path"), str(exc), layer=layer, uid=uid) from exc
    if not holes:
        return outer
    # R commands have no explicit winding. Do not guess parity, nested islands or
    # the union of multiple disjoint outer contours.
    invalid = any(p[0] == "R" or p[:2] != p[-2:] for p in paths)
    invalid |= any(
        h.exterior.is_ccw == outer.exterior.is_ccw or not outer.contains_properly(h) for h in holes
    )
    shape = Polygon(outer.exterior, [p.exterior for p in holes])
    if invalid or not shape.is_valid or not shape.boundary.is_simple or shape.area <= 0:
        raise Exclusion(
            "unresolved_copper",
            "Ambiguous fill. Need one shell and disjoint, opposite-winding closed holes",
            layer=layer,
            uid=uid,
        )
    return shape


def screen_board(board: Board, *, placed=False, plane_projection=False):
    """Fail closed on modifiers whose physical effect cannot be recovered here."""
    # Only records examined here or by the selected extractor can alter the
    # geometry. A newer format's copper cuts must not silently become solid.
    known = {
        "META",
        "CANVAS",
        "LAYER",
        "LAYER_PHYS",
        "NET",
        "PANELIZE",
        "POLY",
        "ARC",
        "OBJ",
        "IMAGE",
        "STRING",
        "LINE",
        "PAD",
        "FILL",
        "POUR",
        "ACTIVE_LAYER",
        "PREFERENCE",
        "RULE_TEMPLATE",
        "RULE",
        "SILK_OPTS",
        "PRIMITIVE",
    }
    # Only an extractor that actually resolves these records may take this path.
    if placed:
        known.update({"COMPONENT", "PAD_NET", "ATTR", "VIA"})
    for uid, item in board.rows("PRIMITIVE"):
        if set(item) - {"color", "transparency", "display", "pick"}:
            raise Exclusion("unsupported_object", "Unknown primitive override", uid=uid)
    for uid, item in board.rows("ACTIVE_LAYER"):
        if set(item) != {"layerId"}:
            raise Exclusion("unsupported_object", "Unexpected active-layer fields", uid=uid)
        layer_no(item["layerId"])
    for k in sorted(set(board.atoms) - known):
        if board.atoms.get(k):
            uid, item = next(iter(board.rows(k)))
            at = None
            for x, y in (("centerX", "centerY"), ("x", "y")):
                if x in item and y in item:
                    at = [mm(item[x]), mm(item[y])]
                    break
            raise Exclusion(
                "unsupported_object",
                f"{k} is not supported by this geometry model",
                at=at,
                layer=item.get("layerId"),
                uid=uid,
            )
    if any(row.get("on") for _, row in board.rows("PANELIZE")):
        raise Exclusion("panelization", "Select an individual unpanelized board")
    outlines, cuts = [], []
    for uid, item in board.rows("POLY"):
        lid = layer_no(item.get("layerId"))
        if lid == 11 and item.get("polyType") == "BOARD_OUTLINE":
            outlines.append(polygon(item.get("path")))
        elif plane_projection and lid == 11 and item.get("polyType") == "BOARD_CUTOUT":
            path = item.get("path")
            if (
                item.get("partitionId")
                or not isinstance(path, list)
                or not path
                or (path[0] != "R" and path[:2] != path[-2:])
            ):
                raise Exclusion("invalid_cutout", "Need a closed board-level cutout", uid=uid)
            cuts.append(polygon(path))
        elif lid not in DRAWING_LAYERS or item.get("polyType") in ("BOARD_OUTLINE", "BOARD_CUTOUT"):
            raise Exclusion(
                "unsupported_object", "Review copper polygons or board cutouts", layer=lid, uid=uid
            )
    for kind in ("ARC", "OBJ", "IMAGE", "STRING"):
        for uid, item in board.rows(kind):
            lid = item.get("layerId")
            if lid is None or layer_no(lid) not in DRAWING_LAYERS:
                raise Exclusion(
                    "unsupported_object", f"Unresolved {kind} on copper or board outline", uid=uid
                )
    for uid, row in () if placed else board.rows("PAD"):
        if row.get("hole") is not None or layer_no(row.get("layerId")) not in (1, 2):
            raise Exclusion(
                "unsupported_pad", "Through holes or multilayer pads can perforate the plane", uid=uid
            )
    if len(outlines) != 1:
        raise Exclusion("missing_outline", "Require one closed POLY board outline")
    if cuts:
        profile = Polygon(outlines[0].exterior, [p.exterior for p in cuts])
        if not profile.is_valid or not profile.boundary.is_simple:
            raise Exclusion("invalid_cutout", "Require separate cutouts strictly inside the board")
        return profile
    return outlines[0]


def planes(board: Board, layer: int, net: str, outline):
    """Read explicit solid copper, never infer copper from a pour boundary."""
    shapes, ids = [], []
    for kind in ("LINE", "PAD", "FILL", "POUR"):
        for uid, item in board.rows(kind):
            lid = layer_no(item.get("layerId"))
            if lid not in (layer, 12):
                continue
            if (
                lid != layer
                or item.get("netName") != net
                or item.get("partitionId")
                or kind != "FILL"
                or item.get("fillStyle") != "SOLID"
                or number(item.get("width"), "fill stroke") != 0
                or item.get("isBridgingCopper")
                or item.get("networkList")
                or item.get("refs")
            ):
                raise Exclusion(
                    "ambiguous_plane",
                    "Require explicit single-net solid FILL with zero border. A POUR outline is not copper",
                    layer=layer,
                    uid=uid,
                )
            shapes.append(solid_fill(uid, item))
            ids.append(uid)
    if not shapes:
        raise Exclusion("missing_fill", f"No explicit solid {net} copper on {layer}", layer=layer)
    merged = union_all(shapes)
    if not outline.covers(merged):
        raise Exclusion("outside_outline", "Copper extends beyond the board outline", layer=layer)
    return merged, ids


def pad_info(uid, pad):
    definition = pad.get("defaultPad")
    if (
        not isinstance(definition, dict)
        or definition.get("padType") != "RECT"
        or definition.get("radius", 0)
        or pad.get("hole") is not None
        or pad.get("specialPad")
        or pad.get("padOffsetX")
        or pad.get("padOffsetY")
        or pad.get("partitionId")
        or number(pad.get("padAngle")) % 90
        or number(pad.get("relativeAngle")) != 0
    ):
        raise Exclusion("unsupported_pad", "Expected axis-aligned rectangular surface pad", uid=uid)
    size = [mm(definition.get(k)) for k in ("width", "height")]
    if number(pad.get("padAngle")) % 180:
        size.reverse()
    if min(size) <= 0:
        raise ValueError("Invalid rectangular pad dimensions")
    return [mm(pad.get(k)) for k in ("centerX", "centerY")], size
