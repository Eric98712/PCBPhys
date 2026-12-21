"""Eligibility checks for a reduced, explicit circuit on a single passive routing tree."""

from __future__ import annotations

from collections import defaultdict
from math import dist, fsum, sqrt

import shapely as sh
from scipy.constants import c

from ..jlceda.geometry import Exclusion
from ..jlceda.windows import _clearance
from ..si.analysis import _basic_checks, geometry, prepare
from .route_auto_via import antipad_geometry, estimate
from .route_graph import TOL
from .route_windows import line_job


def _endpoints(graph, run):
    """Identify junctions and the two launches of a selected lumped resistor."""
    contacts = defaultdict(list)
    for end in run["nodes"]:
        n = graph["nodes"][end]
        for pad in n["pads"]:
            contacts[pad].append(n)
        for key in n["edges"]:
            if key in run["edges"]:
                continue
            edge = graph["edges"][key]
            if edge["kind"] == "series_resistor":
                # A small chip's opposite pad and outgoing lead may lie inside
                # the launch clearance. Still test that lead for foldback.
                other = graph["nodes"][edge["b"] if edge["a"] == end else edge["a"]]
                for pad in other["pads"]:
                    contacts[pad].append(other)
                for arm in other["edges"]:
                    if arm != key:
                        contacts[graph["edges"][arm]["object_id"]].append(other)
            else:
                contacts[edge["object_id"]].append(n)
    return contacts


def _restore(plane, lands, small_mm):
    """Apply the same aperture screen at the launch and in the automatic pi estimate."""
    if not lands:
        return plane
    patches = []
    for piece in sh.get_parts(plane):
        for ring in piece.interiors:
            aperture = sh.Polygon(ring)
            for hole in lands:
                pt = sh.Point(hole.xy)
                if not aperture.contains(pt):
                    continue
                shape = antipad_geometry(aperture, hole)
                if shape is None:
                    raise Exclusion(
                        "unresolved_launch",
                        "The via model requires a separate near-round antipad with land clearance",
                        uid=hole.uid,
                        at=list(hole.xy),
                    )
                if 2 * shape["outer_radius_mm"] > small_mm:
                    raise Exclusion(
                        "electrically_large_launch",
                        "Antipad exceeds the lumped size screen",
                        uid=hole.uid,
                        at=list(hole.xy),
                    )
                patches.append(aperture)
    if len(patches) != len(lands):
        raise Exclusion(
            "unresolved_launch",
            "Missing separate antipad at a via launch",
            at=list(lands[0].xy),
            uid=lands[0].uid,
        )
    return sh.union_all([plane, *patches])


def _corridor(s, req, graph, run, small_mm, *, paired_launches=None):
    """Check the whole path again, allowing local junctions but never bridging a skipped span."""
    lid = run["layer"]
    width = run["width_mm"]
    radius = width / 2 + req.clearance_mm
    axis = sh.LineString([run["start_mm"], run["end_mm"]])
    corridor = axis.buffer(_clearance(radius), quad_segs=32)
    connected = _endpoints(graph, run)
    lands = [s.layout.holes[k] for k in connected if k in s.layout.holes]
    launch_ids = set()
    if paired_launches:
        # Both screened antipads belong to this launch. Keep all other gaps intact.
        for hole in list(lands):
            partner, returns = paired_launches[hole.uid]
            lands.append(s.layout.holes[partner])
            launch_ids.update((partner, *returns))
    if not s.layout.outline.covers(corridor):
        raise Exclusion(
            "board_edge", "Circuit corridor leaves the outline", layer=lid, at=run["start_mm"]
        )
    regions = []
    for ref in s.adjacent(lid):
        plane = s.planes.get((ref, req.reference_net))
        if plane is None:
            raise Exclusion(
                "missing_reference", "No adjacent reference plane", layer=ref, at=run["start_mm"]
            )
        projected = _restore(plane, lands, small_mm)
        matches = [p for p in sh.get_parts(projected) if p.covers(corridor)]
        if len(matches) != 1:
            gap = corridor.difference(projected)
            spot = gap.representative_point().coords[0] if not gap.is_empty else run["start_mm"]
            raise Exclusion(
                "reference_gap", "Unmodelled reference cutout on this route", layer=ref, at=list(spot)
            )
        # Use actual plane metal, without the fictitious hole closure, for return connectivity.
        real = [p for p in sh.get_parts(plane) if p.contains(axis.interpolate(0.5, normalized=True))]
        if len(real) != 1:
            raise Exclusion(
                "reference_gap", "No intact reference at run centre", layer=ref, at=run["start_mm"]
            )
        regions.append(real[0])
    if len(regions) == 2 and not s.returns(req.reference_net, regions):
        raise Exclusion(
            "unlinked_references",
            "No through return joins these two regions",
            layer=lid,
            at=run["start_mm"],
        )
    for layer in [lid, *s.adjacent(lid)]:
        for f in s.layout.nearby(layer, axis, radius):
            if f.uid in run.get("disturbances", {}):
                continue
            if layer != lid and f.net == req.reference_net and f.kind == "FILL":
                continue
            if layer == lid and f.uid in run["line_ids"]:
                continue
            if f.uid in launch_ids or (
                paired_launches is not None
                and layer == lid
                and f.net in req.nets
                and f.net != run["net"]
                and f.kind in ("LINE", "PAD")
            ):
                continue
            spot = sh.shortest_line(f.support, axis).coords[-1]
            if f.uid not in connected or (layer != lid and f.uid not in s.layout.holes):
                raise Exclusion(
                    "nearby_copper", "Unmodelled nearby conductor", uid=f.uid, layer=layer, at=list(spot)
                )
            if f.kind == "LINE":
                # Adjacent leads may meet in an ideal right or obtuse junction, never fold back.
                for node in connected[f.uid]:
                    origin = node["at_mm"]
                    far = max(axis.coords, key=lambda p: dist(p, origin))
                    for x in f.support.coords:
                        u, v = (x[0] - origin[0], x[1] - origin[1])
                        w, t = (far[0] - origin[0], far[1] - origin[1])
                        if u * w + v * t > TOL * max(dist(origin, far), dist(x, origin)):
                            raise Exclusion(
                                "folded_neighbour",
                                "A junction folds back beside its own trace",
                                uid=f.uid,
                                layer=layer,
                                at=origin,
                            )
    return axis


def _size_limit(s, req):
    er = [p["er"] for gap in s.stack["gaps"] for p in gap["plies"]]
    if None in er:
        raise Exclusion("missing_permittivity", "The circuit size screen needs the dielectric stack")
    return 0.05 * c * 1e3 / (req.sweep.stop_hz * sqrt(max(er)))


def _pad_nodes(s, graph, pads, small_mm):
    nodes = graph["nodes"]
    for p in pads.values():
        if len(p["nodes"]) != 1 or dist(p["at_mm"], nodes[p["nodes"][0]]["at_mm"]) > TOL:
            raise Exclusion(
                "off_centre_pad",
                "An ideal pad requires a single centred tap",
                uid=p["id"],
                at=p["at_mm"],
            )
        box = s.layout.pads[p["id"]].geom.bounds
        size = max(box[2] - box[0], box[3] - box[1])
        if size > small_mm:
            raise Exclusion(
                "electrically_large_pad", "Point-pad size screen failed", uid=p["id"], at=p["at_mm"]
            )
    at = {k: p["nodes"][0] for k, p in pads.items()}
    if len(set(at.values())) != len(at):
        raise Exclusion("ambiguous_ports", "Two pads select the same network node")
    return at


def build(s, req, graph, traces, vias):
    circuit = req.circuit
    pad_ids = set(circuit.ports) | set(circuit.loads)
    series = graph.get("series_resistor")
    if series:
        pad_ids.update(series["pad_ids"])
    pads = {p["id"]: p for p in graph["pads"]}
    if not set(circuit.ports) <= pads.keys():
        raise Exclusion("missing_port", "Use two physical pads on this net")
    if pad_ids != pads.keys():
        raise Exclusion("load_coverage", "Declare a shunt or open for every other pad on the net")
    signal_vias = {v["id"] for v in vias}
    if set(circuit.vias) - signal_vias or (
        not circuit.auto_via_model and set(circuit.vias) != signal_vias
    ):
        raise Exclusion("via_model_coverage", "Supply one incremental pi model per signal hole")
    if graph["issues"]:
        m = graph["issues"][0]
        raise Exclusion(
            m["reason"], "Unresolved trace graph", uid=m["object_id"], layer=m["layer"], at=m["at_mm"]
        )
    edge_count = len(traces) + len(vias) + int(bool(series))
    if edge_count > 128 or edge_count * req.sweep.points > 262144:
        raise Exclusion("circuit_budget", "Reduce the number of edges or frequency points")
    small_mm = _size_limit(s, req)
    via_models = {}
    for v in vias:
        if v["reasons"]:
            raise Exclusion(
                v["reasons"][0], "The reference transfer is unresolved", uid=v["id"], at=v["at_mm"]
            )
        explicit = circuit.vias.get(v["id"])
        model = explicit.model_dump() if explicit is not None else estimate(s, req, v)
        via_models[v["id"]] = model
        if model["valid_to_hz"] < req.sweep.stop_hz:
            raise Exclusion(
                "outside_via_band", "Sweep exceeds the via model band", uid=v["id"], at=v["at_mm"]
            )
        if v["stubs"]:
            raise Exclusion(
                "via_stub",
                "A lumped transition without explicit stub branches cannot represent this via",
                uid=v["id"],
                at=v["at_mm"],
            )
        if max(s.stack["layers"][-1]["z_mm"], v["direct_returns"][0]["distance_mm"]) > small_mm:
            raise Exclusion(
                "electrically_long_via",
                "The barrel or nearest direct return exceeds the lumped size screen",
                uid=v["id"],
                at=v["at_mm"],
            )
    nodes = graph["nodes"]
    for n in nodes.values():
        if n["kind"] == "open_end":
            raise Exclusion(
                "unknown_termination", "Unlabelled open end", layer=n["layer"], at=n["at_mm"]
            )
    at = _pad_nodes(s, graph, pads, small_mm)
    models = {}
    links = {}
    for run in traces:
        uid = run["line_ids"][0]
        _corridor(s, req, graph, run, small_mm)
        field = s.section(run["layer"], req)
        if req.clearance_mm < 5 * field.max_height:
            raise Exclusion(
                "insufficient_reference_clearance",
                "Circuit needs 5h clearance",
                uid=uid,
                layer=run["layer"],
                at=run["start_mm"],
            )
        if run["length_mm"] < 3 * field.max_height:
            raise Exclusion(
                "short_discontinuity_region",
                "Adjacent junctions closer than 3h",
                uid=uid,
                layer=run["layer"],
                at=run["start_mm"],
            )
        job = line_job(req, field, run["width_mm"], run["length_mm"])
        model = prepare(job, geometry(job, "."))
        quality, reasons = _basic_checks(model, None)
        if reasons:
            raise Exclusion(
                reasons[0],
                "Run failed field or band checks",
                uid=uid,
                layer=run["layer"],
                at=run["start_mm"],
            )
        models[run["id"]] = model
        links[run["id"]] = {
            "kind": "line",
            "nodes": run["nodes"],
            **({"net": run["net"]} if "net" in run else {}),
            "run": run["id"],
            "z0_ohm": float(model.lines[0].z_ohm[0]),
            "flight_ps": float(model.delays[0]),
            "length_mm": run["length_mm"],
            "quality": quality,
        }
    delay = fsum(float(m.delays[0]) for m in models.values())
    if (req.sweep.stop_hz - req.sweep.start_hz) / (req.sweep.points - 1) * delay * 1e-12 > 1 / 16:
        raise Exclusion("coarse_frequency_grid", "Frequency spacing is too coarse for the tree")
    for e in graph["edges"].values():
        if e["kind"] == "series_resistor":
            ends = [e["a"], e["b"]]
            a, b = (nodes[k]["at_mm"] for k in ends)
            if dist(a, b) > small_mm:
                raise Exclusion(
                    "electrically_large_resistor",
                    "Series span exceeds the lumped size screen",
                    uid=e["reference"],
                    at=e["at_mm"],
                )
            # An ideal series element may not jump an unmodelled plane cut.
            span = {
                "layer": e["layer"],
                "nodes": ends,
                "edges": [e["id"]],
                "line_ids": [],
                "start_mm": a,
                "end_mm": b,
                "width_mm": max(
                    graph["edges"][arm]["width_mm"]
                    for end in ends
                    for arm in nodes[end]["edges"]
                    if arm != e["id"]
                ),
            }
            _corridor(s, req, graph, span, small_mm)
            links[e["id"]] = {"kind": e["kind"], "nodes": ends, **series}
        if e["kind"] == "via":
            key = e["object_id"]
            links[e["id"]] = {
                "kind": "via",
                "nodes": [e["a"], e["b"]],
                "via_id": key,
                "model": via_models[key],
            }
    return at, links, models
