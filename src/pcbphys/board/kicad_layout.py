"""Snapshot-local physical inventory shared by KiCad board DC, magnetic and route requests."""

from __future__ import annotations

from collections import defaultdict
from functools import cached_property
from math import acos, ceil, cos, pi

import shapely as sh

from .. import kicad as k
from ..jlceda.geometry import Exclusion
from ..jlceda.layout import Feature, Layout
from ..stackup import parse_stackup
from . import kicad_obstacles as obstacles
from .kicad_curves import JOIN_MM, SAG_MM, arc, contours, edge
from .kicad_lands import identifier, lands, net_of, via

# Saved pour contours can graze a rule edge after integer grid conversion.
# This allowance never moves copper or changes track, pad or via clearances.
_POUR_EDGE_MM = 0.001


def _user_layer(row):
    if (
        isinstance(row, list)
        and len(row) >= 3
        and type(row[0]) is int
        and 39 <= row[0] <= 127
        and row[0] % 2 == 1
        and row[1] == f"User.{(row[0] - 37) // 2}"
        and str(row[2]) == "signal"
    ):
        return [row[0], row[1], "user", *row[3:]]
    return row


class Snapshot(list):
    """A parsed root with no global cache and a fingerprint of the exact input bytes."""

    def __init__(self, root, fingerprint):
        # A development version of KiCad wrote User.N layers as "signal".
        # Only normalize the reserved non-copper user IDs in the new layer table.
        super().__init__(root)
        for i, row in enumerate(self):
            if not (isinstance(row, list) and row and str(row[0]) == "layers"):
                continue
            if any(isinstance(x, list) and len(x) > 2 and x[:2] == [2, "B.Cu"] for x in row[1:]):
                self[i] = [row[0], *[_user_layer(x) for x in row[1:]]]
        self.board_sha256 = fingerprint

    @cached_property
    def physical(self):
        return parse_stackup(self)

    @cached_property
    def route_stack(self):
        return parse_stackup(self, conditional_route=True)

    def inspect(self, *, include_terminals=False):
        layout = self.layout
        data = layout.inventory()
        if include_terminals:
            terminals = defaultdict(list)
            for uid, f in sorted(layout.pads.items()):
                if f.net:
                    terminals[f.net].append(layout.describe(uid))
            data["terminals_by_net"] = dict(sorted(terminals.items()))
            try:
                data["stackup"] = self.route_stack
            except ValueError as exc:
                data["stackup"] = {
                    "unavailable": str(exc)[:512],
                    "reason": getattr(exc, "code", "invalid_stackup"),
                }
        return data

    @cached_property
    def routing(self):
        from .route_layout import Routing

        return Routing(self.layout, self.route_stack, self.board_sha256, True)

    @cached_property
    def layout(self):
        # Many independent tasks can target a malformed board. Cache a plain
        # diagnostic, never the exception traceback or a partially built layout.
        if "_layout_error" not in vars(self):
            try:
                return KiLayout(self)
            except (IndexError, TypeError, OverflowError, ValueError, sh.errors.GEOSException) as exc:
                if isinstance(exc, Exclusion):
                    self._layout_error = exc.reason, str(exc), dict(exc.marker)
                elif isinstance(exc, ValueError):
                    self._layout_error = "model_or_input_error", str(exc), {}
                else:
                    self._layout_error = "unsupported_conductor", "Malformed KiCad routing geometry", {}
        reason, detail, marker = self._layout_error
        error = Exclusion(reason, detail)
        error.marker.update(marker)
        raise error


def _graphic(item, lines, drawings, origin=None):
    levels = obstacles.layers(item)
    if any(l.endswith(".Cu") for l in levels):
        drawings.append((item, origin))
    if "Edge.Cuts" in levels:
        points = edge(item)
        if origin is not None:
            points = [k.shapes.pad_position(origin, (*p, 0)) for p in points]
        lines.append(points)


def _profile(root):
    lines, drawings, zones = [], [], []
    for item in root[1:]:
        if not isinstance(item, list) or not item:
            raise ValueError("Malformed KiCad board item")
        tag = str(item[0])
        if tag == "footprint":
            for child in item[1:]:
                if isinstance(child, list) and child and str(child[0]) != "pad":
                    if str(child[0]) == "zone":
                        if not k._children(child, "keepout"):
                            raise Exclusion(
                                "footprint_zone",
                                "Unsupported footprint copper zone",
                                uid=identifier(child, "zone"),
                            )
                        zones.append(child)
                    else:
                        _graphic(child, lines, drawings, k._at(item))
        elif tag in ("module", "track"):
            raise Exclusion("unsupported_conductor", f"Legacy {tag} extent is unknown")
        elif tag not in ("via", "arc", "segment", "zone", "generated"):
            _graphic(item, lines, drawings)
    return (*contours(lines), drawings, zones)


def _zone_boundary(zone):
    polygons = k._children(zone, "polygon")
    if not polygons:
        raise ValueError("Missing zone design")
    rings = []
    curved = False
    for p in polygons:
        pts = []
        for point in k._field(p, "pts"):
            if not isinstance(point, list) or not point:
                raise ValueError("Malformed KiCad polygon")
            if str(point[0]) == "arc":
                pts.extend(arc(point)[0].coords)
                curved = True
            elif str(point[0]) == "xy" and len(point) == 3:
                pts.append(tuple(map(k._number, point[1:])))
            else:
                raise ValueError("Unknown zone vertex")
        if len(pts) < 3:
            raise ValueError("Incomplete zone contour")
        rings.append(pts)
    shape = sh.Polygon(rings[0], rings[1:])
    if not shape.is_valid or not shape.area or not shape.boundary.is_simple:
        return None, sh.MultiPoint([p for r in rings for p in r]).envelope.buffer(SAG_MM).envelope
    # The rule boundary is only negative evidence. Enclose the true arc for
    # keepouts, missing fills and saved-fill validation. Never expand metal.
    if curved:
        shape = shape.buffer(SAG_MM * 1.0004, quad_segs=32)
    return shape, None


def _zone(layout, item, i):
    uid = identifier(item, f"Z{i}")
    names = k._layers(item, layout.order)
    if not names:
        raise ValueError("KiCad zone without layers")
    if not any(n.endswith(".Cu") for n in names):
        return
    levels = k._copper_layers(item, layout.order)
    design, ambiguous = _zone_boundary(item)
    saved = k._children(item, "filled_polygon")
    valid = design is not None
    if k._children(item, "keepout"):
        if not valid:
            raise Exclusion("unknown_keepout", "Ambiguous keepout boundary", uid=uid)
        if saved:
            raise Exclusion("conflicting_keepout", "Keepout also carries saved copper", uid=uid)
        options = k._field(item, "keepout")
        ban = {
            str(p[0])
            for p in options
            if isinstance(p, list) and len(p) == 2 and str(p[1]) == "not_allowed"
        }
        if any(
            not isinstance(p, list) or len(p) != 2 or str(p[1]) not in ("allowed", "not_allowed")
            for p in options
        ):
            raise Exclusion("unknown_keepout", "Unsupported keepout rules", uid=uid)
        layout.keepouts.append((uid, levels, design, ban))
        return
    net = net_of(layout.table, item)
    if (
        k._children(item, "filled_areas_thickness")
        and str(k._one(item, "filled_areas_thickness")) != "no"
    ):
        raise Exclusion("legacy_zone", "Legacy boundary thickness cannot be recovered", uid=uid)
    fill = k._field(item, "fill", optional=True)
    if saved and fill and str(fill[0]) != "yes":
        raise Exclusion("conflicting_fill", "Disabled zone contains saved copper", uid=uid)
    if not valid:
        # Self-intersecting teardrop rules occur in real boards. Include *all*
        # outlines and saved copper in the bound, never heal them into a plane.
        pts = [*ambiguous.exterior.coords, *(q for p in saved for q in k._points(p))]
        if any(not set(k._copper_layers(poly, layout.order)) <= set(levels) for poly in saved):
            raise Exclusion("conflicting_fill", "Saved polygon on wrong zone layer", uid=uid)
        box = sh.MultiPoint(pts).envelope
        layout.block(uid, levels, net, box, "ambiguous_zone", list(box.centroid.coords[0]))
        return
    seen = set()
    # Integer coordinates in KiCad fills can differ by ~1 nm from diagonal design edges.
    # Never clip away a saved obstacle. Never use the design as positive plane evidence.
    permitted = design.buffer(2e-6, join_style="mitre")
    sh.prepare(permitted)
    for j, poly in enumerate(saved, 1):
        (lid,) = k._copper_layers(poly, layout.order)
        if lid not in levels:
            raise Exclusion("conflicting_fill", "Saved polygon on wrong zone layer", layer=lid, uid=uid)
        shape = k.shapes.filled_polygon(k._points(poly))
        if (
            shape.is_empty
            or not shape.is_valid
            or not shape.boundary.is_simple
            or not permitted.covers(shape)
        ):
            # Refuse the owning net and preserve both sides of a disagreeing
            # design/fill pair for local clearance checks on any other net.
            box = sh.union_all([design.envelope, shape.envelope]).envelope
            layout.block(
                f"{uid}:{j}", [lid], net, box, "unresolved_copper", list(box.centroid.coords[0])
            )
            seen.add(lid)
            continue
        seen.add(lid)
        try:
            shape = layout.punch(shape, lid, uid)
        except Exclusion as exc:
            if exc.reason != "mechanical_hole_boundary":
                raise
            layout.block(f"{uid}:{j}", [lid], net, shape.envelope, exc.reason, exc.marker["at_mm"])
            continue
        layout.add(Feature(f"{uid}:{j}", "FILL", net, shape, shape), [lid])
    for lid in levels:
        if lid not in seen:
            layout.block(
                f"{uid}:{lid}",
                [lid],
                net,
                design,
                "missing_saved_fill",
                list(design.representative_point().coords[0]),
            )


class KiLayout(Layout):
    """Only a known conservative support may stand in for unsupported foreign geometry."""

    def __init__(self, root):
        self.order = k._layer_names(root)
        k._check_layers(root, self.order)
        outline, self.joins, drawings, zones = _profile(root)
        super().__init__(outline, {lid: [] for lid in self.order}, {}, {})
        self.table = k._Nets(root)
        self.arcs, self.faces, self.anchors, self.mechanical = {}, {}, {}, {}
        self.aliases, self.blockers = defaultdict(list), {}
        self.fp_pads = defaultdict(list)
        self.keepouts, self.apertures = [], []
        self.geometry_notes = []
        self.tracks = set()
        self.maskless, self.ids = set(), set()
        self.arc_widths = {}
        self.drill_cuts = []
        self.concentric_npth = []
        self.curved = bool(
            self.joins
            or any(
                (
                    str(item[0]) in ("gr_arc", "gr_circle", "fp_arc", "fp_circle")
                    or (str(item[0]) in ("gr_rect", "fp_rect") and k._children(item, "radius"))
                )
                and "Edge.Cuts" in obstacles.layers(item)
                for parent in (root, *k._children(root, "footprint"))
                for item in parent[1:]
                if isinstance(item, list) and item
            )
        )
        self.edge_guard = SAG_MM + JOIN_MM if self.curved else 0.0
        lands(self, root)
        for i, item in enumerate(k._children(root, "via"), 1):
            via(self, item, i)
        for tag in ("segment", "arc"):
            for i, item in enumerate(k._children(root, tag), 1):
                self.trace(item, i, tag == "arc")
        # Generated tuning records refer to the already saved track primitives.
        for item in k._children(root, "generated"):
            if str(k._one(item, "type")) != "tuning_pattern" or any(
                str(uid) not in self.tracks for uid in k._field(item, "members")
            ):
                raise Exclusion(
                    "unresolved_generator",
                    "Missing or unknown generated copper",
                    uid=identifier(item, "generated"),
                )
        obstacles.graphics(self, drawings)
        for i, item in enumerate([*k._children(root, "zone"), *zones], 1):
            _zone(self, item, i)
        self.validate()
        self.ties = []
        obstacles.net_ties(self, root)

    def add(self, f, levels):
        if not f.uid or f.uid in self.ids:
            raise Exclusion("duplicate_copper_id", "Nonunique conductor ID", uid=f.uid)
        if f.geom.is_empty or not f.geom.is_valid or not f.geom.area:
            raise Exclusion("invalid_copper", "Invalid copper geometry", uid=f.uid)
        self.ids.add(f.uid)
        for lid in levels:
            self.layers[lid].append(f)

    def block(self, uid, levels, net, shape, reason, at):
        self.add(Feature(uid, "UNRESOLVED", net, shape, shape), levels)
        self.blockers[uid] = {
            "reason": reason,
            "object_id": uid,
            "at_mm": at,
            "layers": levels,
            "net": net,
            "bounds_mm": list(shape.bounds),
        }

    def _degenerate(self, uid, lid, net, start, end, radius):
        # Check the entire round cap, not just its centre. Use the saved land
        # before drilling: a coincident drill removes the same metal in both.
        p = sh.Point(start)
        if net and radius > 0 and start == end:
            for f in self.layers[lid]:
                if f.kind not in ("PAD", "VIA") or f.net != net:
                    continue
                if (f.radius >= radius and f.support.distance(p) <= f.radius - radius) or (
                    f.geom.covers(p) and f.geom.boundary.distance(p) >= radius
                ):
                    if uid in self.ids:
                        raise Exclusion("duplicate_copper_id", "Nonunique conductor ID", uid=uid)
                    self.ids.add(uid)
                    self.geometry_notes.append(
                        {
                            "reason": "redundant_track",
                            "object_id": uid,
                            "layer": lid,
                            "at_mm": list(start),
                            "net": net,
                            "land_id": f.uid,
                        }
                    )
                    return
        # No positive connectivity evidence. Keep a conservative local support
        # for other nets and require review on the owning net.
        x, y, u, v = sh.MultiPoint([start, end]).bounds
        margin = max(abs(radius), 1e-6)
        box = sh.box(x - margin, y - margin, u + margin, v + margin)
        self.block(uid, [lid], net, box, "invalid_track", list(start))

    def trace(self, item, i, curved):
        (lid,) = k._copper_layers(item, self.order)
        uid = identifier(item, f"A{i}" if curved else f"L{i}")
        self.tracks.add(uid)
        net = net_of(self.table, item)
        radius = k._number(k._one(item, "width")) / 2
        try:
            if curved:
                line, self.arcs[uid] = arc(item)
                self.arc_widths[uid] = 2 * radius
            else:
                start, end = (k._xy(item, tag) for tag in ("start", "end"))
                if start == end or radius <= 0:
                    self._degenerate(uid, lid, net, start, end, radius)
                    return
                line = sh.LineString([start, end])
            if not line.length or not line.is_simple or radius <= 0:
                raise ValueError("Nonpositive or ambiguous track")
        except Exclusion:
            raise
        except ValueError as exc:
            raise Exclusion(
                "invalid_track", str(exc), uid=uid, layer=lid, at=list(k._xy(item, "start"))
            ) from exc
        geom = line.buffer(radius, quad_segs=32)
        # Inflate only obstacle screens. CAD widths and FEM copper are unchanged.
        self.add(
            Feature(
                uid, "ARC" if curved else "LINE", net, geom, line, radius + (SAG_MM if curved else 0)
            ),
            [lid],
        )

    @cached_property
    def drills(self):
        bores = list(self.mechanical.values())
        # A circumscribed cut cannot manufacture copper in a bore. Verify that
        # the entire uncertain rim lies in the same fill before punching it.
        cuts = []
        for h in bores:
            r = h.drill_mm / 2
            step = acos(r / (r + SAG_MM))
            if not step or pi / (4 * step) > 4096:
                raise Exclusion(
                    "curve_budget", "Mechanical hole exceeds the tessellation budget", uid=h.uid, at=h.xy
                )
            n = max(8, ceil(pi / (4 * step)))
            cuts.append(h.axis.buffer(r / cos(pi / (4 * n)), quad_segs=n))
        tree = sh.STRtree(cuts)
        for i, h in enumerate(bores):
            for j in tree.query(cuts[i], predicate="intersects"):
                if j >= i:
                    continue
                other = bores[j]
                if h.xy != other.xy or h.vector != other.vector:
                    raise Exclusion(
                        "ambiguous_drills", "Overlapping mechanical drill extents", uid=h.uid, at=h.xy
                    )
                self.concentric_npth.append(
                    {
                        "ids": [other.uid, h.uid],
                        "at_mm": h.xy,
                        "union_width_mm": max(other.drill_mm, h.drill_mm),
                    }
                )
        return bores, tree, cuts

    def punch(self, shape, lid, uid):
        bores, tree, cuts = self.drills
        remove = []
        cut_log = []
        for i in tree.query(shape, predicate="intersects"):
            h = bores[i]
            if not shape.contains_properly(cuts[i]):
                raise Exclusion(
                    "mechanical_hole_boundary",
                    f"{h.uid} crosses a saved fill edge",
                    uid=h.uid,
                    layer=lid,
                    at=h.xy,
                )
            remove.append(cuts[i])
            cut_log.append({"hole": h.uid, "layer": lid, "zone": uid, "at_mm": h.xy})
        if not remove:
            return shape
        combined = sh.union_all(remove)
        drilled = shape.difference(combined)
        if (
            not isinstance(drilled, sh.Polygon)
            or not drilled.is_valid
            or len(drilled.interiors) != len(shape.interiors) + len(sh.get_parts(combined))
        ):
            raise Exclusion(
                "ambiguous_drills", "Overlapping drills or unstable fill", layer=lid, uid=uid
            )
        self.drill_cuts.extend(cut_log)
        return drilled

    def _arc_contacts(self, lid, f):
        # The extra sag on a curved feature is an exclusion radius, never
        # evidence of conductivity. Require overlap beyond the chord error.
        radius = self.arc_widths[f.uid] / 2
        for g in self.nearby(lid, f.support, f.radius):
            if g.net != f.net or g.uid == f.uid or g.kind in ("UNRESOLVED", "VOID"):
                continue
            if g.kind == "ARC" and f.uid > g.uid:
                continue
            allowance = SAG_MM * (2 if g.kind == "ARC" else 1)
            # Inscribed round caps are a subset of the physical stroke.
            if f.support.distance(g.geom) >= radius * cos(pi / 128) - allowance:
                spot = sh.shortest_line(f.support, g.geom).coords[-1]
                self.problems[f.net].append(("uncertain_arc_contact", f.uid, lid, list(spot)))

    def validate(self):
        _ = self.drills
        rules = {"LINE": "tracks", "ARC": "tracks", "PAD": "pads", "VIA": "vias", "FILL": "copperpour"}
        self.problems = defaultdict(list)
        sh.prepare(self.outline)
        for lid, items in self.layers.items():
            for f in items:
                if f.kind == "UNRESOLVED":
                    self.problems[f.net].append(
                        (self.blockers[f.uid]["reason"], f.uid, lid, self.blockers[f.uid]["at_mm"])
                    )
                    continue
                if f.kind == "ARC":
                    self._arc_contacts(lid, f)
                if (
                    not self.outline.covers(f.support)
                    or self.outline.boundary.distance(f.support) < f.radius + self.edge_guard
                ):
                    spot = sh.shortest_line(self.outline.boundary, f.support).coords[0]
                    self.problems[f.net].append(("board_edge", f.uid, lid, list(spot)))
        for uid, levels, design, ban in self.keepouts:
            interior = design.buffer(-_POUR_EDGE_MM) if "copperpour" in ban else None
            for lid in levels:
                for f in self.nearby(lid, design):
                    if rules.get(f.kind) not in ban:
                        continue
                    overlap = f.geom.intersection(design)
                    if not overlap.area and not (f.radius and f.support.distance(design) < f.radius):
                        continue
                    spot = list(
                        overlap.representative_point().coords[0]
                        if overlap.area
                        else sh.shortest_line(design, f.support).coords[0]
                    )
                    if (
                        f.kind == "FILL"
                        and not interior.is_empty
                        and not design.covers(f.geom)
                        and not f.geom.intersection(interior).area
                    ):
                        self.geometry_notes.append(
                            {
                                "reason": "keepout_boundary",
                                "object_id": uid,
                                "layer": lid,
                                "at_mm": spot,
                                "net": f.net,
                                "fill_id": f.uid,
                                "tolerance_mm": _POUR_EDGE_MM,
                                "overlap_mm2": overlap.area,
                            }
                        )
                        continue
                    self.problems[f.net].append(("keepout_conflict", uid, lid, spot))

    def require(self, nets):
        for net in sorted(nets):
            for reason, uid, lid, xy in self.problems.get(net, []):
                raise Exclusion(
                    reason,
                    f"{net}: {uid} on {lid} cannot be certified ({reason})",
                    uid=uid,
                    at=xy,
                    layer=lid,
                )

    def pad(self, uid):
        if uid in self.aliases and self.aliases[uid] != [uid]:
            ids = self.aliases[uid]
            err = Exclusion("ambiguous_pad", f"Choose a physical pad: {', '.join(ids)}", uid=uid)
            err.marker["choices"] = [self.describe(i) for i in ids]
            raise err
        if uid in self.blockers:
            b = self.blockers[uid]
            raise Exclusion(
                b["reason"],
                f"{uid} is not a resolved terminal",
                uid=uid,
                at=b["at_mm"],
                layer=b["layers"][0],
            )
        if uid not in self.pads or not self.pads[uid].net:
            raise Exclusion(
                "unassigned_pad" if uid in self.anchors else "unknown_pad",
                f"{uid} is not a named electrical terminal",
                uid=uid,
                at=self.anchors.get(uid, {}).get("at_mm"),
            )
        return self.pads[uid]

    def describe(self, uid):
        f = self.pads.get(uid)
        return {
            **self.anchors[uid],
            "pad_id": uid,
            "net": f.net if f else None,
            "layer": self.faces.get(uid),
            "plated": uid in self.holes,
            "mechanical": uid in self.mechanical,
        }

    def inventory(self):
        return {
            "copper_pads": len(self.pads),
            "apertures_without_copper": len(self.apertures),
            "mechanical_holes": len(self.mechanical),
            "mechanical_fill_cuts": self.drill_cuts,
            "concentric_npth": self.concentric_npth,
            "plated_holes": len(self.holes),
            "plated_slots": sum(b.vector is not None for b in self.holes.values()),
            "arc_tracks": len(self.arcs),
            "arc_sag_limit_mm": SAG_MM,
            "profile_joins": self.joins,
            "cutouts": len(self.outline.interiors),
            "keepouts": len(self.keepouts),
            "geometry_notes": self.geometry_notes,
            "saved_fills": sum(f.kind == "FILL" for items in self.layers.values() for f in items),
            "bounded_obstacles": list(self.blockers.values()),
            "net_ties": self.ties,
            "net_exclusions": {
                net: [
                    {"reason": cause, "object_id": uid, "layer": lid, "at_mm": xy}
                    for cause, uid, lid, xy in rows
                ]
                for net, rows in sorted(self.problems.items())
                if net and rows
            },
            "physical_pads": {
                n: [self.describe(i) for i in ids] for n, ids in self.aliases.items() if ids != [n]
            },
        }
