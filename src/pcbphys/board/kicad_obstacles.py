"""Conservative support of graphics and shorting jumpers without a sheet model."""

from __future__ import annotations

from math import dist

import shapely as sh

from .. import kicad as k
from ..jlceda.geometry import Exclusion
from .kicad_curves import SAG_MM, arc
from .kicad_lands import identifier, net_of


def layers(item):
    # A text knockout is a display polarity flag, never a second layer.
    value = k._field(item, "layer", optional=True)
    if len(value) == 2 and str(value[1]) == "knockout" and not k._children(item, "layers"):
        return [str(value[0])]
    return k._layers(item)


def _width(item):
    strokes = k._children(item, "stroke")
    if strokes:
        (stroke,) = strokes
        if k._children(item, "width"):
            raise ValueError("Conflicting stroke widths")
        item = stroke
    w = k._number(k._one(item, "width"))
    if w < 0:
        raise ValueError("Negative copper stroke width")
    return w


def _envelope(item, origin):
    """Use a box enclosing all extrema, fill and stroke. Text may span its entire layer."""
    kind = str(item[0]).split("_", 1)[-1]
    if kind == "text":
        return None
    grow = _width(item) / 2
    if kind == "poly":
        points = k._points(item)
    elif kind in ("line", "rect"):
        a, b = k._xy(item, "start"), k._xy(item, "end")
        points = [a, b, (a[0], b[1]), (b[0], a[1])]
    elif kind == "circle":
        p = k._xy(item, "center")
        points = [p]
        grow += dist(p, k._xy(item, "end"))
    elif kind == "arc":
        points = list(arc(item)[0].coords)
        grow += SAG_MM
    else:
        return None
    if origin is not None:
        points = [k.shapes.pad_position(origin, (*p, 0)) for p in points]
    x, y, u, v = sh.MultiPoint(points).bounds
    margin = grow + 1e-9
    return sh.box(x - margin, y - margin, u + margin, v + margin)


def graphics(layout, items):
    for i, (item, origin) in enumerate(items, 1):
        levels = layers(item)
        if "*.Cu" in levels or ("*.Cu" in map(str, k._field(item, "layers", optional=True))):
            levels = layout.order
        if not levels or not set(levels) <= set(layout.order):
            raise Exclusion("unknown_graphic_layer", "Unresolved copper graphic layers")
        uid = identifier(item, f"drawing:{i}")
        net = net_of(layout.table, item)
        box = _envelope(item, origin)
        if box is None:
            # Glyphs, variable text, knockout and font substitution have no
            # reliable size in a board file. Only other layers can be isolated.
            box = layout.outline.envelope
            if k._children(item, "at"):
                xy = list(k._at(item)[:2])
                if origin is not None:
                    xy = list(k.shapes.pad_position(origin, (*xy, 0)))
            else:
                xy = list(box.centroid.coords[0])
            reason = "unresolved_graphic_layer"
        else:
            xy = list(box.centroid.coords[0])
            reason = "copper_graphic"
        layout.block(uid, levels, net, box, reason, xy)


def net_ties(layout, root):
    """Never guess conductivity between named nets. Keep all lands and bridging artwork."""
    for i, fp in enumerate(k._children(root, "footprint")):
        if not k._children(fp, "net_tie_pad_groups"):
            continue
        ref = k._reference(fp)
        for group in k._field(fp, "net_tie_pad_groups"):
            numbers = [n.strip() for n in str(group).split(",")]
            keys = [(i, n) for n in numbers]
            if (
                len(set(numbers)) < 2
                or not all(numbers)
                or any(key not in layout.fp_pads for key in keys)
            ):
                raise Exclusion(
                    "unknown_net_tie", "Cannot identify net tie members", uid=ref, at=list(k._at(fp)[:2])
                )
            pins = [uid for key in keys for uid in layout.fp_pads[key]]
            nets = set()
            for uid in pins:
                if uid not in layout.pads:
                    raise Exclusion(
                        "unknown_net_tie",
                        "Net tie contains an unresolved pad",
                        uid=uid,
                        at=layout.anchors[uid]["at_mm"],
                    )
                f = layout.pads[uid]
                nets.add(f.net)
                layout.problems[f.net].append(
                    ("unsupported_net_tie", uid, layout.faces[uid], layout.anchors[uid]["at_mm"])
                )
            layout.ties.append({"reference": ref, "members": pins, "nets": sorted(nets)})
