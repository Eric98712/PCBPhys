"""Join two independently screened signal nets only at a unique series termination."""

from __future__ import annotations

from math import dist

from ..jlceda.geometry import Exclusion
from .route_graph import TOL, _components, topology


def select_series(s, req, components):
    """The two requested physical ports select the nets, never a name similarity."""
    if not req.circuit or not all(uid in s.layout.pads for uid in req.circuit.ports):
        return None
    nets = {s.layout.pads[uid].net for uid in req.circuit.ports}
    if len(nets) != 2 or req.net not in nets or req.reference_net in nets:
        return None
    other = next(n for n in nets if n != req.net)
    candidates = [
        c
        for c in components
        if c["reference"].upper().startswith("R") and nets <= {p["net"] for p in c["pads"]}
    ]
    if not candidates:
        uid = next(uid for uid in req.circuit.ports if s.layout.pads[uid].net == other)
        raise Exclusion(
            "missing_series_resistor",
            "No resistor joins the selected port nets",
            uid=uid,
            at=list(s.layout.pads[uid].geom.centroid.coords[0]),
        )
    part = candidates[0]
    ref = part["reference"]
    at = part.get("at_mm", part["pads"][0]["at_mm"])
    if len(candidates) != 1:
        error = Exclusion(
            "ambiguous_series_resistor", "Multiple parts join the selected nets", uid=ref, at=at
        )
        error.marker["candidates"] = [
            {"reference": c["reference"], "at_mm": c.get("at_mm", c["pads"][0]["at_mm"])}
            for c in candidates
        ]
        raise error
    if part["status"] != "resolved" or part.get("role") != "series_termination_candidate":
        error = Exclusion(
            "unresolved_series_resistor", "Need a resolved two-pad series termination", uid=ref, at=at
        )
        error.marker["component_reasons"] = part["reasons"] or ["not_series_termination"]
        raise error
    by_net = {p["net"]: p["pad_id"] for p in part["pads"]}
    pads = [by_net[req.net], by_net[other]]
    if set(pads) & (set(req.circuit.ports) | req.circuit.loads.keys()):
        raise Exclusion(
            "series_pad_conflict", "Series terminals cannot also be ports or loads", uid=ref, at=at
        )
    return {
        "reference": ref,
        "at_mm": at,
        "nets": [req.net, other],
        "pad_ids": pads,
        "series_ohm": part["r_ohm"],
        "value": part["value"],
    }


def joined_topology(s, series):
    """Keep physical copper components separate and add exactly one lumped electrical edge."""
    nets = series["nets"]
    legs = []
    ends = []
    for net, uid, prefix in zip(nets, series["pad_ids"], ("A", "B"), strict=True):
        try:
            leg = topology(s, net, prefix=prefix)
        except Exclusion as exc:
            if exc.marker.get("at_mm") is None:
                exc.marker.update(at_mm=series["at_mm"], object_id=series["reference"])
            raise
        legs.append(leg)
        for row in [*leg["nodes"].values(), *leg["edges"].values(), *leg["pads"]]:
            row["net"] = net
        pad = next((p for p in leg["pads"] if p["id"] == uid), None)
        node = leg["nodes"][pad["nodes"][0]] if pad and len(pad["nodes"]) == 1 else None
        if (
            not node
            or node["kind"] != "terminal"
            or node["pads"] != [uid]
            or len(pad["layers"]) != 1
            or dist(pad["at_mm"], node["at_mm"]) > TOL
            or (ends and ends[0]["layer"] != node["layer"])
        ):
            raise Exclusion(
                "ambiguous_series_pad",
                "Need two centred SMD terminals on one layer",
                uid=uid,
                at=pad["at_mm"] if pad else series["at_mm"],
            )
        ends.append(node)
    a, b = legs
    if sum(leg["line_count"] + leg.get("arc_count", 0) for leg in legs) > 4096:
        raise Exclusion(
            "route_complexity",
            "Select at most 4096 traces across both nets",
            uid=series["reference"],
            at=series["at_mm"],
        )
    nodes = a["nodes"] | b["nodes"]
    edges = a["edges"] | b["edges"]
    key = "S1"
    edges[key] = {
        "id": key,
        "kind": "series_resistor",
        "object_id": series["reference"],
        "a": ends[0]["id"],
        "b": ends[1]["id"],
        "layer": ends[0]["layer"],
        "length_mm": 0.0,
        **series,
    }
    for node in ends:
        node["kind"] = "series_pad"
        node["edges"].append(key)
    for node in nodes.values():
        del node["component"]
    graph = {
        "series_resistor": series,
        "nodes": nodes,
        "edges": edges,
        "centreline_component_count": _components(nodes, edges),
        "tap_layers": a["tap_layers"] | b["tap_layers"],
        **{
            key: a[key] + b[key]
            for key in (
                "pads",
                "issues",
                "copper_components",
                "component_count",
                "trace_length_mm",
                "line_count",
            )
        },
    }
    if a.get("arc_count") or b.get("arc_count"):
        graph.update(
            arc_count=a.get("arc_count", 0) + b.get("arc_count", 0),
            arc_length_mm=a.get("arc_length_mm", 0) + b.get("arc_length_mm", 0),
            arc_paths_mm=a.get("arc_paths_mm", {}) | b.get("arc_paths_mm", {}),
        )
    return graph
