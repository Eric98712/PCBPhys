"""Screen every plated signal transition and optional local, low-frequency barrel intervals."""

from __future__ import annotations

from math import dist, pi, sqrt

import shapely as sh

from .. import loops
from ..jlceda.geometry import Exclusion
from ..transition import _stubs
from .route_graph import TOL, runs


def _stubs_for(s, layers):
    # The established transition contract uses KiCad layer name strings.
    names = ["F.Cu", *(str(i) for i in s.order[1:-1]), "B.Cu"]
    translated = dict(zip(names, s.order, strict=True))
    table = {
        **s.stack,
        "layers": [{**layer, "id": name} for layer, name in zip(s.stack["layers"], names, strict=True)],
    }
    out = []
    for stub in _stubs(table, s.order.index(layers[0]), s.order.index(layers[-1])):
        out.append({**stub.model_dump(), "face": translated[stub.face], "tap": translated[stub.tap]})
    return out


def _sample(s, req, lid, land, end, width):
    lower, upper = land.land_mm / 2 + width / 2, dist(land.xy, end) - width / 2
    offset = req.probe_offset_mm
    if offset is None:
        offset = min(lower + max(2 * width, land.land_mm / 2), (lower + upper) / 2)
    if not lower < offset < upper:
        return []
    centre = sh.LineString([land.xy, end]).interpolate(offset)
    probes = []
    for level in s.adjacent(lid):
        found = []
        for (layer, name), shape in s.planes.items():
            if level == layer:
                found.extend(
                    (name, p)
                    for p in sh.get_parts(shape)
                    if p.contains(centre) and p.boundary.distance(centre) > width / 2
                )
        names = sorted({a for a, _ in found})
        row = {
            "signal_layer": lid,
            "reference_layer": level,
            "width_mm": width,
            "at_mm": list(centre.coords[0]),
            "offset_mm": offset,
            "nets": names,
        }
        if not found:
            row["reason"] = "reference_unresolved"
        elif len(found) != 1 or names != [req.reference_net]:
            row["reason"] = "reference_net_change"
        elif any(
            f.net != req.reference_net or f.uid in s.layout.holes
            for f in s.layout.nearby(level, centre, width / 2)
        ):
            row["reason"] = "reference_obstructed"
        probes.append((row, None if "reason" in row else found[0][1]))
    return probes


def transitions(s, req, graph):
    rows = []
    # Reuse split graph boundaries. A probe may cross a same-width splice,
    # never a tap, branch, width step, bend or the end of a real arm.
    straight = {}
    for run in runs(graph):
        for near, far in (("start_mm", "end_mm"), ("end_mm", "start_mm")):
            ids = run["line_ids"] if near == "start_mm" else run["line_ids"][::-1]
            straight[run["layer"], tuple(run[near]), ids[0]] = run[far], ids
    off_centre = {
        (m["object_id"], m["layer"], m["other_id"])
        for m in graph["issues"]
        if m["reason"] == "off_centre_contact"
    }
    lines = {f.uid: f.support for _, f in s.by_net[req.net] if f.kind == "LINE"}
    ground = [
        h for h in s.layout.holes.values() if h.net == req.reference_net and h.uid not in s.layout.pads
    ]
    tree = sh.STRtree([sh.Point(h.xy) for h in ground])
    for uid, hole in sorted(s.layout.holes.items()):
        if hole.net != req.net:
            continue
        point = sh.Point(hole.xy)
        nearest = min((ground[i] for i in tree.query_nearest(point)), key=lambda h: h.uid, default=None)
        issues = []
        if s.local_reference(req.reference_net):
            issues.append("reference_unresolved")
        arms = []
        if uid in s.layout.pads:
            issues.append("signal_pad_hole")
        for layer in s.order:
            for f in s.layout.nearby(layer, point, hole.land_mm / 2):
                if f.uid == uid:
                    continue
                if f.net != req.net:
                    issues.append("foreign_copper_on_land")
                if f.kind == "PAD":
                    issues.append("pad_on_land")
                elif f.kind == "VIA":
                    issues.append("overlapping_lands")
                elif f.kind == "FILL" and f.net == req.net:
                    issues.append("signal_zone")
                elif f.kind == "ARC" and f.net == req.net:
                    issues.append("curved_trace")
                elif f.kind == "LINE" and f.net == req.net:
                    a, b = f.support.coords
                    if min(dist(hole.xy, a), dist(hole.xy, b)) > TOL:
                        if (uid, layer, f.uid) in off_centre or f.support.distance(point) <= TOL:
                            issues.append("off_centre_contact")
                        continue
                    start = a if dist(a, hole.xy) <= TOL else b
                    end, ids = straight.get((layer, start, f.uid), (start, [f.uid]))
                    arms.append((layer, end, 2 * f.radius, ids))
        layers = sorted({a[0] for a in arms}, key=s.order.index)
        if len(arms) != 2 or len(layers) != 2:
            issues.append("ambiguous_arms")
        probes = []
        regions = []
        failed_probes = []
        for level, end, width, ids in arms:
            items = _sample(s, req, level, hole, end, width)
            if not items:
                issues.append("probe_outside_arm")
                failed_probes.append(
                    {
                        "layer": level,
                        "line_ids": ids,
                        "straight_mm": dist(hole.xy, end),
                        "requested_offset_mm": req.probe_offset_mm,
                        "open_interval_mm": [
                            hole.land_mm / 2 + width / 2,
                            dist(hole.xy, end) - width / 2,
                        ],
                    }
                )
            for probe, region in items:
                at = sh.Point(probe["at_mm"])
                trace_id = min(ids, key=lambda key: lines[key].distance(at))
                probes.append({**probe, "line_id": trace_id})
                if region is None:
                    issues.append(probe["reason"])
                else:
                    regions.append(region)
        direct = []
        if not issues:
            for v in s.returns(req.reference_net, regions):
                direct.append({"id": v.uid, "at_mm": v.xy, "distance_mm": dist(hole.xy, v.xy)})
            direct.sort(key=lambda v: (v["distance_mm"], v["id"]))
            if not direct:
                issues.append("no_direct_return")
        rows.append(
            {
                "id": uid,
                "at_mm": hole.xy,
                "layers": layers,
                "land_mm": hole.land_mm,
                "drill_mm": hole.drill_mm,
                "nearest_reference_via": {
                    "id": nearest.uid,
                    "at_mm": nearest.xy,
                    "distance_mm": dist(hole.xy, nearest.xy),
                }
                if nearest
                else None,
                "reference_probes": probes,
                "failed_probes": failed_probes,
                "stubs": _stubs_for(s, layers)
                if len(layers) == len(arms) == 2 and uid not in s.layout.pads
                else [],
                "direct_returns": direct,
                "reasons": list(dict.fromkeys(issues)),
                "status": "abstain" if issues else "ok",
            }
        )
    return rows


def _barrel(s, req, probe, via):
    inner = s.order[1:-1]
    first, second = probe.reference_layers
    if first not in inner or inner[inner.index(first) : inner.index(first) + 2] != [first, second]:
        raise Exclusion("reference_span", "Select adjacent internal layers in physical order")
    if via["status"] != "ok" or via["layers"] != [s.order[0], s.order[-1]]:
        raise Exclusion("via_arms", "A screened surface-to-surface transition is required")
    if any(
        h.net not in (req.net, req.reference_net) or h.uid in s.layout.pads
        for h in s.layout.holes.values()
    ):
        raise Exclusion("barrel_environment", "Unsupported nearby conductors or plated pins")
    if sum(h.net == req.net for h in s.layout.holes.values()) != 1:
        raise Exclusion("signal_transition_count", "Only a single-transition fixture is supported")
    signal = s.layout.holes[via["id"]]
    centre = sh.Point(signal.xy)
    gap = s.stack["gaps"][s.order.index(first)]
    er = [p["er"] for p in gap["plies"]]
    if None in er:
        raise Exclusion("missing_permittivity", "Missing dielectric permittivity")
    aperture = None
    planes = []
    for level in (first, second):
        metal = s.planes.get((level, req.reference_net))
        if (
            metal is None
            or metal.geom_type != "Polygon"
            or len(metal.interiors) != 1
            or any(
                f.kind not in ("FILL", "VIA") or (f.kind == "FILL" and f.net != req.reference_net)
                for f in s.layout.layers[level]
            )
        ):
            raise Exclusion("plane_topology", "Need one solid reference with one signal hole")
        hole = sh.Polygon(metal.interiors[0])
        if (
            not hole.contains(centre)
            or hole.boundary.distance(centre) <= signal.land_mm / 2
            or hole.centroid.distance(centre) > 1e-5
            or max(dist(signal.xy, v) for v in hole.exterior.coords)
            > 1.05 * hole.boundary.distance(centre)
            or (
                planes
                and sh.Polygon(metal.exterior).symmetric_difference(sh.Polygon(planes[0].exterior)).area
                > 1e-7
            )
            or (aperture is not None and hole.symmetric_difference(aperture).area > 1e-7)
        ):
            raise Exclusion(
                "antipad_geometry", "Require matching outlines and centred, nearly circular clearances"
            )
        aperture = hole
        planes.append(metal)
    returns = s.returns(req.reference_net, planes)
    if not 1 <= len(returns) <= 12 or len(returns) + 1 != len(s.layout.holes):
        raise Exclusion("unbonded_return", "Need one to twelve conductors bonded to both references")
    for i, h in enumerate([signal, *returns]):
        if any(
            dist(h.xy, other.xy) <= (h.land_mm + other.land_mm) / 2 for other in [signal, *returns][:i]
        ):
            raise Exclusion("overlapping_lands", "Overlapping barrel lands")
        if any(p.exterior.distance(sh.Point(h.xy)) - h.land_mm / 2 < gap["height_mm"] for p in planes):
            raise Exclusion("near_plane_edge", "A land is within one gap of a plane edge")

    def barrel(h):
        radius = h.drill_mm / 2 + (probe.plating_um or 0) / 1000
        if 2 * radius >= h.land_mm:
            raise Exclusion("barrel_radius", "The conducting barrel must fit inside its land")
        return {"id": h.uid, "x_mm": h.xy[0], "y_mm": h.xy[1], "radius_mm": radius}

    geometry = {
        "kind": "via",
        "height_mm": gap["height_mm"],
        "signal": barrel(signal),
        "returns": [barrel(h) for h in returns],
        "antipad_radius_mm": sqrt(aperture.area / pi),
    }
    return loops.solve(
        {
            "format": "pcbphys.loop/1",
            "name": "Local uniform barrel interval",
            "geometry": geometry,
            "source": "Saved holes and two bonded reference surfaces. External L only.",
            "er": max(er),
            "test_frequency_hz": req.sweep.stop_hz,
            "reference_ohm": req.reference_ohm,
        }
    )


def barrel_checks(s, req, vias):
    by_id = {v["id"]: v for v in vias}
    out = []
    for probe in req.barrels:
        info = probe.model_dump()
        via = by_id.get(probe.via_id)
        try:
            if not via:
                raise Exclusion("missing_via", "No such signal via on this net")
            r = _barrel(s, req, probe, via)
            out.append(
                {
                    **info,
                    "status": r["status"],
                    "reasons": r["quality"]["reasons"],
                    "at_mm": via["at_mm"],
                    "result": r,
                }
            )
        except (ArithmeticError, ValueError) as exc:
            out.append(
                {
                    **info,
                    "status": "abstain",
                    "reasons": [getattr(exc, "reason", "invalid_barrel")],
                    "detail": str(exc)[:512],
                    "at_mm": via["at_mm"] if via else None,
                    "result": None,
                }
            )
    return out
