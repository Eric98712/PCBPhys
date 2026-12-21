"""Address logical pins, physical flashes and drills separately in a saved KiCad PCB."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from math import cos, radians, sin

import shapely as sh
from shapely.affinity import rotate, translate

from .. import kicad as k
from ..contract import digest
from ..jlceda.geometry import Exclusion
from ..jlceda.layout import Feature, Hole


@dataclass(frozen=True)
class Bore(Hole):
    vector: tuple | None = None

    @property
    def axis(self):
        if self.vector is None:
            return sh.Point(self.xy)
        x, y = self.xy
        u, v = self.vector
        return sh.LineString([(x - u / 2, y - v / 2), (x + u / 2, y + v / 2)])


def identifier(item, default):
    for key in ("uuid", "tstamp"):
        if k._children(item, key):
            value = str(k._one(item, key))
            if not value.strip():
                raise ValueError(f"Empty KiCad {key}")
            return value
    return default


def net_of(table, item):
    net = k._field(item, "net", optional=True)
    if not net or net[0] in ("", 0):
        if (net[1:] and net[1:] != [""]) or k._field(item, "net_name", optional=True) not in ([], [""]):
            raise ValueError("Conflicting name on unassigned copper")
        return ""
    return table.resolve(item)


def pad_ids(root):
    """Repeated pin numbers never merge, even when net names happen to agree."""
    rows = []
    refs = Counter()
    for i, fp in enumerate(k._children(root, "footprint")):
        pads = k._children(fp, "pad")
        if not pads:
            continue
        ref = k._reference(fp)
        refs[ref] += 1
        for pad in pads:
            label = f"{ref}.{pad[1]}"
            rows.append((i, fp, pad, ref, label, identifier(pad, "")))
    counts = Counter(r[4] for r in rows)
    keys = Counter((r[4], r[5]) for r in rows)
    for i, fp, pad, ref, label, ident in rows:
        origin, at = k._at(fp), k._at(pad)
        suffix = ident
        if not ident or keys[label, ident] > 1:
            local = [*at, *k._xy(pad, "size"), str(pad[2]), str(pad[3]), *sorted(k._layers(pad))]
            if refs[ref] > 1:
                local.extend([identifier(fp, ""), *origin])
            suffix = (ident + "-" if ident else "") + digest(local)[:16]
        direct = str(pad[1]).strip() and counts[label] == refs[ref] == 1
        uid = label if direct else f"{label}#{suffix}"
        yield i, label, uid, ident, pad, list(k.shapes.pad_position(origin, at)), at[2]


def _drill(pad, angle):
    values = k._field(pad, "drill")
    offset = (0, 0)
    if values and isinstance(values[-1], list) and str(values[-1][0]) == "offset":
        offset = k._xy(k._children(pad, "drill")[0], "offset")
        values = values[:-1]
    if len(values) == 1:
        return k._number(values[0]), None, offset
    if len(values) != 3 or str(values[0]) != "oval":
        raise ValueError("Expected a circular or oval drill and optional land offset")
    w, h = map(k._number, values[1:])
    if w == h:
        return w, None, offset
    u, v = max(0, w - h), max(0, h - w)
    theta = radians(-angle)
    return min(w, h), (u * cos(theta) - v * sin(theta), u * sin(theta) + v * cos(theta)), offset


def _transform(shape, xy, angle):
    return translate(rotate(shape, -angle, origin=(0, 0)), *xy)


def _custom(pad, size, xy, angle):
    """Accept explicit filled local polygons, disks and straight strokes on a simple anchor."""
    (options,) = k._children(pad, "options")
    base = str(k._one(options, "anchor"))
    if base not in ("rect", "circle"):
        raise ValueError("Unsupported custom pad anchor")
    parts = [k.shapes.pad_shape(base, size, (0, 0), 0)]
    largest_radius = max(size) / 2 if base == "circle" else 0
    for item in k._field(pad, "primitives"):
        tag = str(item[0])
        w = k._number(k._one(item, "width"))
        if w < 0:
            raise ValueError("Negative primitive width")
        largest_radius = max(largest_radius, w / 2)
        if tag == "gr_line":
            parts.append(k.shapes.track(k._xy(item, "start"), k._xy(item, "end"), w))
            continue
        if str(k._one(item, "fill")) not in ("yes", "solid"):
            raise ValueError("Unfilled custom areas are unsupported")
        if tag == "gr_poly":
            shape = sh.Polygon(k._points(item))
            if not shape.is_valid or not shape.area:
                raise ValueError("Invalid custom pad polygon")
            parts.append(shape.buffer(w / 2, quad_segs=32) if w else shape)
        elif tag == "gr_circle":
            center = sh.Point(k._xy(item, "center"))
            r = center.distance(sh.Point(k._xy(item, "end")))
            if r <= 0:
                raise ValueError("Invalid custom pad disk")
            largest_radius = max(largest_radius, r + w / 2)
            parts.append(center.buffer(r + w / 2, quad_segs=32))
        else:
            raise ValueError(f"Unsupported custom primitive {tag}")
    land = _transform(sh.union_all(parts), xy, angle)
    # Account for the deficit of inscribed disks and round caps after rotation.
    if land.is_empty or not land.is_valid or not land.boundary.is_simple:
        raise ValueError("Ambiguous custom pad")
    x, y, u, v = land.bounds
    d = largest_radius * (1 - cos(radians(180 / 128))) + 1e-9
    return land, sh.box(x - d, y - d, u + d, v + d)


def _land(pad, shape, size, xy, angle):
    if shape == "custom":
        k._reject_nonstandard_land(
            [x for x in pad if not (isinstance(x, list) and x and str(x[0]) == "primitives")]
        )
        land, bounds = _custom(pad, size, xy, angle)
        # Conservative envelope for screening, actual polygon for sheet current.
        return land, bounds, 0
    k._reject_nonstandard_land(pad)
    ratio = k._number(k._one(pad, "roundrect_rratio")) if shape == "roundrect" else None
    land = k.shapes.pad_shape(shape, size, xy, angle, ratio)
    radius = min(size) * (0.5 if shape in ("circle", "oval") else ratio or 0)
    a, b = size[0] / 2 - radius, size[1] / 2 - radius
    if not radius:
        return land, land, 0
    if not a and not b:
        return land, sh.Point(xy), radius
    body = sh.box(-a, -b, a, b) if a and b else sh.LineString([(-a, -b), (a, b)])
    return land, _transform(body, xy, angle), radius


def _unpruned(item):
    """A pruned land is a subset of the nominal land, never positive metal evidence."""
    if not k._children(item, "remove_unused_layers"):
        return item, False
    value = str(k._one(item, "remove_unused_layers"))
    if value == "no":
        return item, False
    if value != "yes":
        raise ValueError("Unknown KiCad remove_unused_layers flag")
    return [
        node
        for node in item
        if not (isinstance(node, list) and node and str(node[0]) == "remove_unused_layers")
    ], True


def _bore_box(bore):
    x, y, u, v = bore.axis.bounds
    r = bore.drill_mm / 2
    return sh.box(x - r, y - r, u + r, v + r)


def _pad(layout, pad, uid, xy, angle):
    kind, shape = map(str, pad[2:4])
    layers = k._layers(pad, layout.order)
    has_copper = any(l.endswith(".Cu") for l in layers)
    net = net_of(layout.table, pad)
    if (
        not has_copper
        and kind == "smd"
        and not k._children(pad, "drill")
        and not net
        and layers
        and all(l.endswith((".Paste", ".Mask", ".Adhes", ".Adhesive")) for l in layers)
    ):
        layout.apertures.append(uid)
        return
    size = k._xy(pad, "size")
    if min(size) <= 0:
        raise ValueError("Nonpositive pad size")
    levels = k._copper_layers(pad, layout.order) if has_copper else []
    pin = kind in ("thru_hole", "np_thru_hole")
    if pin:
        drill, vector, offset = _drill(pad, angle)
        if drill <= 0:
            raise ValueError("Nonpositive drill width")
        bore = Bore(uid, net, xy, drill, max(size), vector)
        # KiCad stores the drill at "at". The offset moves the copper, in
        # local pad axes. The pad angle in the PCB is already absolute.
        if any(offset):
            xy = list(k.shapes.pad_position((*xy, angle), (*offset, 0)))
            layout.anchors[uid]["land_at_mm"] = xy
        if kind == "np_thru_hole":
            k._reject_nonstandard_land(pad)
            if net:
                raise ValueError("A non-plated mechanical hole cannot define a net")
            axis = bore.axis
            layout.mechanical[uid] = bore
            layout.add(
                Feature(uid, "VOID", "", axis.buffer(drill / 2, quad_segs=32), axis, drill / 2),
                layout.order,
            )
            # A larger non-plated pad can also carry isolated surface metal.
            if has_copper:
                land, support, radius = _land(pad, shape, size, xy, angle)
                if shape == "custom" or not axis.buffer(drill / 2 + 1e-9, quad_segs=32).covers(land):
                    layout.add(Feature(uid + ":metal", "PAD", "", land, support, radius), levels)
            return
        if set(levels) != set(layout.order):
            raise ValueError("Through pads require lands on every layer")
    elif kind not in ("smd", "connect") or k._children(pad, "drill") or len(levels) != 1:
        raise ValueError("Expected a single-face SMD, connector, or through pad")
    pad, pruned = _unpruned(pad)
    if pruned and not pin:
        raise ValueError("Layer removal requires a through pad")
    if k._children(pad, "chamfer") and shape == "roundrect":
        # Chamfer removal is bounded by the uncut rectangle. Other overrides are not.
        k._reject_nonstandard_land(
            [x for x in pad if not (isinstance(x, list) and x and str(x[0]) == "chamfer")]
        )
        bound = k.shapes.pad_shape("rect", size, xy, angle)
        if pin:
            bound = sh.union_all([bound, _bore_box(bore)]).envelope
        layout.block(uid, levels, net, bound, "unsupported_chamfer", xy)
        return
    land, support, radius = _land(pad, shape, size, xy, angle)
    if pruned:
        bound = support if shape == "custom" else k.shapes.pad_shape("rect", size, xy, angle)
        layout.block(
            uid, levels, net, sh.union_all([bound, _bore_box(bore)]).envelope, "pruned_lands", bore.xy
        )
        return
    if not isinstance(land, sh.Polygon):
        bound = sh.union_all([support, _bore_box(bore)]).envelope if pin else support
        layout.block(uid, levels, net, bound, "disconnected_custom_pad", xy)
        return
    if pin:
        if not land.contains(bore.axis) or land.boundary.distance(bore.axis) <= drill / 2:
            # A through hole without a guaranteed annulus is neither a valid
            # terminal nor a non-plated cut. Keep its full footprint on every layer.
            if shape == "custom":
                raise ValueError("Bore exceeds custom land")
            bound = k.shapes.pad_shape("rect", size, xy, angle)
            layout.block(
                uid,
                levels,
                net,
                sh.union_all([bound, _bore_box(bore)]).envelope,
                "unresolved_plated_hole",
                bore.xy,
            )
            return
        layout.holes[uid] = bore
    f = layout.pads[uid] = Feature(uid, "PAD", net, land, support, radius)
    layout.faces[uid] = layout.order[0] if pin else levels[0]
    if not set(layers).intersection(("*.Mask", "F&B.Mask", layout.faces[uid][0] + ".Mask")):
        layout.maskless.add(uid)
    layout.add(f, levels)


def lands(layout, root):
    for index, label, uid, ident, pad, xy, angle in pad_ids(root):
        if uid in layout.anchors:
            raise Exclusion(
                "ambiguous_pad_id", "Physically indistinguishable KiCad pads", uid=uid, at=xy
            )
        layout.aliases[label].append(uid)
        layout.fp_pads[index, str(pad[1])].append(uid)
        layout.anchors[uid] = {"at_mm": xy, "source_id": ident, "pin": label}
        try:
            _pad(layout, pad, uid, xy, angle)
        except Exclusion:
            raise
        except (ValueError, TypeError, IndexError) as exc:
            raise Exclusion("unsupported_pad", f"{uid}: {exc}", uid=uid, at=xy) from exc
    if set(layout.aliases).intersection(
        u for label, ids in layout.aliases.items() for u in ids if label != u
    ):
        raise Exclusion("ambiguous_pad_id", "Pin label collides with a physical selector")


def via(layout, item, i):
    uid = identifier(item, f"V{i}")
    xy = list(k._xy(item, "at"))
    standard, pruned = _unpruned(item)
    k._reject_nonstandard_land(standard)
    flags = {str(x) for x in item[1:] if not isinstance(x, list)}
    if k._children(item, "type"):
        flags.add(str(k._one(item, "type")))
    levels = k._copper_layers(item, layout.order)
    if flags - {"through", "locked", "blind", "micro", "buried"} or len(levels) != 2:
        raise Exclusion("via_span", "Unresolved via type or layers", at=xy, uid=uid)
    net = net_of(layout.table, item)
    size = k._number(k._one(item, "size"))
    drill = k._number(k._one(item, "drill"))
    if not 0 < drill < size:
        raise Exclusion("invalid_drill", "Drill must fit inside the land", uid=uid, at=xy)
    if pruned or flags - {"through", "locked"} or set(levels) != {"F.Cu", "B.Cu"}:
        # The layer span has no barrel model. Bound the entire drill and all
        # possible lands, including any intermediate layers.
        x, y = xy
        r = size / 2
        reason = "pruned_lands" if pruned else "via_span"
        layout.block(uid, layout.order, net, sh.box(x - r, y - r, x + r, y + r), reason, xy)
        return
    center = sh.Point(xy)
    f = Feature(uid, "VIA", net, center.buffer(size / 2, quad_segs=32), center, size / 2)
    layout.add(f, layout.order)
    layout.holes[uid] = Bore(uid, net, xy, drill, size)
