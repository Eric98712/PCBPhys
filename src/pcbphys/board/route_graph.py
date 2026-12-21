"""Trace centreline graph in saved coordinates. Vertical edges require physical plated holes."""

from __future__ import annotations

from collections import defaultdict
from itertools import pairwise
from math import dist, floor, fsum, hypot

import shapely as sh

from ..jlceda.geometry import Exclusion

# Account for sub-nanometre conversion roundoff, never bridge a design clearance.
TOL = 5e-7


def _vertices(prefix):
    buckets = defaultdict(list)
    nodes = {}

    def node(level, xy):
        x, y = (floor(v / TOL) for v in xy)
        for i in range(x - 1, x + 2):
            for j in range(y - 1, y + 2):
                for key in buckets.get((level, i, j), ()):
                    if dist(nodes[key]["at_mm"], xy) <= TOL:
                        return key
        key = f"{prefix}N{len(nodes) + 1}"
        nodes[key] = {"id": key, "layer": level, "at_mm": list(xy), "edges": [], "pads": []}
        buckets[level, x, y].append(key)
        return key

    return nodes, node


def _components(nodes, edges):
    parts = 0
    for start in nodes:
        if "component" in nodes[start]:
            continue
        parts += 1
        todo = [start]
        while todo:
            u = todo.pop()
            if "component" in nodes[u]:
                continue
            nodes[u]["component"] = parts
            for key in nodes[u]["edges"]:
                e = edges[key]
                todo.append(e["b"] if e["a"] == u else e["a"])
    return parts


def _junction(n, nodes, edges):
    arms = [edges[key] for key in n["edges"]]
    if len(arms) > 2:
        return "branch"
    if any(a["kind"] == "via" for a in arms):
        return "via"
    if any(a["kind"] == "arc" for a in arms):
        return "curve"
    if len(arms) < 2:
        return "terminal" if n["pads"] else "open_end"
    if n["pads"]:
        return "tap"
    dirs = []
    x, y = n["at_mm"]
    for line in arms:
        other = line["b"] if line["a"] == n["id"] else line["a"]
        u, v = nodes[other]["at_mm"]
        norm = hypot(u - x, v - y)
        dirs.append(((u - x) / norm, (v - y) / norm))
    if hypot(dirs[0][0] + dirs[1][0], dirs[0][1] + dirs[1][1]) > 1e-8:
        return "bend"
    return "splice" if arms[0]["width_mm"] == arms[1]["width_mm"] else "step"


def _copper_groups(routing, objects):
    """A wide land may connect tracks even when their centrelines never meet."""
    parents = {}

    def root(u):
        parents.setdefault(u, u)
        while parents[u] != u:
            parents[u] = parents[parents[u]]
            u = parents[u]
        return u

    count = 0
    for level, f in objects:
        for i, part in enumerate(sh.get_parts(f.geom)):
            a = (f.uid, i)
            root(a)
            support = part if f.kind in ("FILL", "PAD") and not f.radius else f.support
            for g in routing.layout.nearby(level, support, f.radius):
                if f.uid >= g.uid or g.net != f.net:
                    continue
                for j, other in enumerate(sh.get_parts(g.geom)):
                    count += 1
                    if count > 100000:
                        raise Exclusion("route_complexity", "Too many in-net copper contacts", uid=f.uid)
                    source = other if g.kind in ("FILL", "PAD") and not g.radius else g.support
                    if source.distance(support) <= f.radius + g.radius + 1e-9:
                        parents[root(a)] = root((g.uid, j))
    groups = defaultdict(list)
    for obj in parents:
        groups[root(obj)].append({"object_id": obj[0], "part": obj[1]})
    return [sorted(group, key=lambda x: (x["object_id"], x["part"])) for group in groups.values()]


def _forward(a, b, c, d):
    """No backtracking: a hairpin can touch along its sides, beyond the end caps."""
    dot = (b[0] - a[0]) * (d[0] - c[0]) + (b[1] - a[1]) * (d[1] - c[1])
    return dot >= -1e-10 * dist(a, b) * dist(c, d)


def _terminal_tap(pad, ids, nodes, edges, records):
    """A single trace ending inside an SMD land may have several vertices there."""
    tips = [u for u in ids if len(nodes[u]["edges"]) == 1]
    if len(ids) < 2 or len(tips) != 1:
        return ids
    u = tips[0]
    remaining = set(ids)
    incoming = None
    while u in remaining:
        remaining.remove(u)
        onward = [k for k in nodes[u]["edges"] if k != incoming]
        if len(onward) != 1:
            return ids
        incoming = onward[0]
        e = edges[incoming]
        if e["kind"] != "trace":
            return ids
        v = e["b"] if e["a"] == u else e["a"]
        a, b = (tuple(nodes[n]["at_mm"]) for n in (u, v))
        if a not in records[e["object_id"]]:
            return ids
        if not remaining:
            return tips if not pad.geom.covers(sh.Point(b)) else ids
        if b not in records[e["object_id"]] or not pad.geom.covers(sh.LineString([a, b])):
            return ids
        u = v
    return ids


def _local_contacts(records, radii, nodes, edges, events, holes, taps):
    """Resolve only redundant contacts along a short, unbranched centreline.

    Walk exact CAD endpoints, after all intersections and land taps have split
    the graph. No new connectivity, length or trace area is introduced.
    """
    index = {(n["layer"], tuple(n["at_mm"])): n for n in nodes.values()}
    land_nodes = {u for levels in taps.values() for u in levels.values()}

    def follows(lid, start, first, target, reach):
        # First edge points towards the contact for a line, away for a via.
        here = start
        previous = first
        prior = None
        initial = None
        if first is not None:
            a, b = records[first]
            if start not in (a, b):
                return False
            prior = initial = (b if a == start else a, start)
        seen = set()
        while reach >= 0 and here not in seen:
            seen.add(here)
            n = index.get((lid, here))
            if not n or (previous is not None and n["id"] in land_nodes):
                return False
            arms = [edges[key] for key in n["edges"] if edges[key]["kind"] != "via"]
            if len(arms) != (1 if previous is None else 2) or any(e["kind"] != "trace" for e in arms):
                return False
            choices = [e for e in arms if e["object_id"] != previous]
            if len(choices) != 1:
                return False
            edge = choices[0]
            uid = edge["object_id"]
            a, b = records[uid]
            if here not in (a, b) or radii[uid] != radii[target]:
                return False
            end = b if here == a else a
            if prior and (not _forward(*prior, here, end) or not _forward(*initial, here, end)):
                return False
            if uid == target:
                # Require the nearest contact at the two actual endpoints.
                # In particular a folded chain can also approach mid-record.
                source = sh.Point(start) if first is None else sh.LineString(records[first])
                return dist(start, here) <= source.distance(sh.LineString(records[target])) + 1e-9
            # A split midway along this record can be an actual T connection.
            other = edge["b"] if edge["a"] == n["id"] else edge["a"]
            if tuple(nodes[other]["at_mm"]) != end or end == here:
                return False
            reach -= dist(here, end)
            prior = (here, end)
            initial = initial or prior
            previous, here = uid, end
        return False

    for key, marker in list(events.items()):
        reason, uid, other, lid = key
        if reason == "side_contact" and radii[uid] == radii[other]:
            start = tuple(marker["at_mm"])
            if follows(lid, start, uid, other, radii[uid] + radii[other] + 1e-9):
                del events[key]
        elif reason == "off_centre_contact" and uid in holes and lid in taps[uid]:
            hole = holes[uid]
            if follows(lid, tuple(hole.xy), None, other, hole.land_mm / 2 + radii[other] + 1e-9):
                del events[key]


def topology(routing, net, *, prefix=""):
    objects = routing.by_net.get(net, [])
    lines = sorted(((lid, f) for lid, f in objects if f.kind == "LINE"), key=lambda pair: pair[1].uid)
    curves = [(lid, f) for lid, f in objects if f.kind == "ARC"]
    first = next(iter(lines or curves), None)
    if first is None:
        raise Exclusion("missing_line", f"No trace on {net}")
    if len(lines) + len(curves) > 4096:
        raise Exclusion("route_complexity", "Select at most 4096 signal LINEs per route")
    groups = _copper_groups(routing, objects)
    nodes, vertex = _vertices(prefix)
    edges, events = {}, {}
    taps = defaultdict(dict)
    pad_nodes = defaultdict(set)
    pad_layers = defaultdict(list)
    splits = {f.uid: [0.0, f.support.length] for _, f in lines}

    def issue(reason, lid, xy, uid, other=None):
        record = {
            "kind": "route_topology",
            "reason": reason,
            "net": net,
            "layer": lid,
            "at_mm": list(xy),
            "object_id": uid,
        }
        if other is not None:
            record["other_id"] = other
        events.setdefault((reason, uid, other, lid), record)

    def edge(kind, a, b, uid, length, width=None):
        if a == b or length <= 0:
            issue("degenerate_edge", nodes[a]["layer"], nodes[a]["at_mm"], uid)
            return
        key = f"{prefix}E{len(edges) + 1}"
        e = edges[key] = {"id": key, "kind": kind, "a": a, "b": b, "object_id": uid, "length_mm": length}
        if kind in ("trace", "arc"):
            e.update(layer=nodes[a]["layer"], width_mm=width)
        for u in (a, b):
            nodes[u]["edges"].append(key)

    # Keep the complete line inventory even for ambiguous contacts. Split only
    # true centreline junctions and pad/via taps. An eyeballed bridge is never added.
    if sum(len(f.support.coords) for _, f in curves) > 200000:
        raise Exclusion("route_complexity", "Too many curved trace vertices")
    for lid, f in curves:
        a, b = f.support.coords[0], f.support.coords[-1]
        issue("curved_trace", lid, a, f.uid)
        edge(
            "arc",
            vertex(lid, a),
            vertex(lid, b),
            f.uid,
            routing.layout.arcs[f.uid],
            routing.layout.arc_widths[f.uid],
        )
        for g in routing.layout.nearby(lid, f.support, f.radius):
            if g.net == net and g.kind in ("PAD", "VIA"):
                for point in (a, b):
                    if g.geom.covers(sh.Point(point)):
                        node_id = vertex(lid, point)
                        if g.uid in routing.layout.holes:
                            taps[g.uid][lid] = node_id
                        if g.kind == "PAD":
                            pad_nodes[g.uid].add(node_id)
            elif g.net != net:
                issue(
                    "foreign_contact",
                    lid,
                    sh.shortest_line(f.support, g.support).coords[0],
                    f.uid,
                    g.uid,
                )
    for lid, f in lines:
        line = f.support
        endpoints = list(line.coords)
        for g in routing.layout.nearby(lid, line, f.radius):
            if g.uid == f.uid:
                continue
            if g.net != net:
                spot = sh.shortest_line(line, g.support).coords[0]
                issue("foreign_contact", lid, spot, f.uid, g.uid)
                continue
            if g.kind == "LINE":
                if f.uid > g.uid:
                    continue
                cross = line.intersection(g.support)
                if cross.is_empty:
                    a, b = sh.shortest_line(line, g.support).coords
                    if dist(a, b) <= TOL:
                        splits[f.uid].append(line.project(sh.Point(a)))
                        splits[g.uid].append(g.support.project(sh.Point(b)))
                    else:
                        issue("side_contact", lid, a, f.uid, g.uid)
                elif cross.geom_type == "Point":
                    splits[f.uid].append(line.project(cross))
                    splits[g.uid].append(g.support.project(cross))
                else:
                    issue("overlap", lid, cross.centroid.coords[0], f.uid, g.uid)
                continue
            if g.kind not in ("PAD", "VIA"):
                continue
            hole = routing.layout.holes.get(g.uid)
            xy = tuple(hole.xy if hole else g.geom.centroid.coords[0])
            p = sh.Point(xy)
            off = line.distance(p)
            if not hole and any(g.geom.covers(sh.Point(v)) for v in endpoints):
                pos = min((0.0, line.length), key=lambda s: p.distance(line.interpolate(s)))
            elif off <= TOL:
                pos = line.project(p)
            else:
                issue("off_centre_contact", lid, xy, g.uid, f.uid)
                continue
            splits[f.uid].append(pos)
            u = vertex(lid, line.interpolate(pos).coords[0])
            if hole:
                taps[g.uid][lid] = u
            if g.kind == "PAD":
                pad_nodes[g.uid].add(u)
    for lid, f in lines:
        distances = []
        for s in sorted(splits[f.uid]):
            if not distances or s - distances[-1] > TOL:
                distances.append(s)
        if len(distances) < 2:
            issue("degenerate_edge", lid, f.support.coords[0], f.uid)
        for start, end in pairwise(distances):
            a, b = [vertex(lid, f.support.interpolate(s).coords[0]) for s in (start, end)]
            edge("trace", a, b, f.uid, end - start, 2 * f.radius)

    z = {v["id"]: v["z_mm"] for v in routing.stack["layers"]}
    for lid, f in objects:
        if f.kind == "FILL":
            issue("signal_zone", lid, f.geom.representative_point().coords[0], f.uid)
        elif f.kind == "PAD":
            pad_layers[f.uid].append(lid)
        if f.kind in ("PAD", "VIA"):
            for g in routing.layout.nearby(lid, f.support, f.radius):
                if f.uid == g.uid:
                    continue
                if g.net != net:
                    issue("foreign_contact", lid, f.geom.centroid.coords[0], f.uid, g.uid)
                elif g.kind in ("PAD", "VIA") and g.uid > f.uid:
                    issue("overlapping_lands", lid, f.geom.centroid.coords[0], f.uid, g.uid)
    for uid, hole in sorted(routing.layout.holes.items()):
        if hole.net != net:
            continue
        layers = sorted(taps[uid], key=routing.order.index)
        if uid in routing.layout.pads:
            issue("signal_pad_hole", None, hole.xy, uid)
        if len(layers) < 2:
            issue("ambiguous_arms", None, hole.xy, uid)
        for la, lb in pairwise(layers):
            edge("via", taps[uid][la], taps[uid][lb], uid, z[lb] - z[la])

    records = {f.uid: tuple(f.support.coords) for _, f in lines}
    radii = {f.uid: f.radius for _, f in lines}
    pads = []
    for uid, layers in sorted(pad_layers.items()):
        f = routing.layout.pads[uid]
        center = list(f.geom.centroid.coords[0])
        ids = sorted(pad_nodes[uid])
        if uid not in routing.layout.holes:
            ids = _terminal_tap(f, ids, nodes, edges, records)
        if len(ids) != 1:
            issue("unconnected_pad" if not ids else "ambiguous_pad_tap", layers[0], center, uid)
        for u in ids:
            nodes[u]["pads"].append(uid)
        pads.append({"id": uid, "layers": layers, "at_mm": center, "nodes": ids})
    _local_contacts(records, radii, nodes, edges, events, routing.layout.holes, taps)
    parts = _components(nodes, edges)
    if len(groups) > 1:
        issue("disconnected_route", first[0], first[1].support.coords[0], first[1].uid)
    if parts > 1 and len(groups) == 1:
        for n in nodes.values():
            if n["component"] > 1:
                issue("centreline_join_unresolved", n["layer"], n["at_mm"], n["id"])
                break
    if len(edges) + parts > len(nodes):
        issue("route_cycle", first[0], first[1].support.coords[0], first[1].uid)
    for n in nodes.values():
        n["kind"] = _junction(n, nodes, edges)
    return {
        "nodes": nodes,
        "edges": edges,
        "pads": pads,
        "centreline_component_count": parts,
        "copper_components": groups,
        "component_count": len(groups),
        "line_count": len(lines),
        "trace_length_mm": fsum(f.support.length for _, f in lines)
        + fsum(routing.layout.arcs[f.uid] for _, f in curves),
        **(
            {
                "arc_count": len(curves),
                "arc_paths_mm": {f.uid: [list(p) for p in f.support.coords] for _, f in curves},
                "arc_length_mm": fsum(routing.layout.arcs[f.uid] for _, f in curves),
            }
            if curves
            else {}
        ),
        "tap_layers": {uid: sorted(items, key=routing.order.index) for uid, items in taps.items()},
        "issues": list(events.values()),
    }


def runs(graph):
    """Join exactly collinear, untapped same-width splices. Preserve CAD IDs and direction."""
    nodes, edges = graph["nodes"], graph["edges"]
    consumed = set()
    for edge in edges.values():
        if edge["kind"] != "trace" or edge["id"] in consumed:
            continue
        chain = [edge]
        consumed.add(edge["id"])
        ends = []
        for first in ("a", "b"):
            p = edge[first]
            tail = []
            while nodes[p]["kind"] == "splice":
                key = next((k for k in nodes[p]["edges"] if k not in consumed), None)
                if key is None:
                    break
                other = edges[key]
                consumed.add(key)
                tail.append(other)
                p = other["a"] if p == other["b"] else other["b"]
            ends.append(p)
            if first == "a":
                chain[:0] = reversed(tail)
            else:
                chain.extend(tail)
        a, b = [nodes[n]["at_mm"] for n in ends]
        if not dist(a, b) > TOL:
            continue
        yield {
            "layer": edge["layer"],
            **({"net": edge["net"]} if "net" in edge else {}),
            "width_mm": edge["width_mm"],
            "start_mm": a,
            "end_mm": b,
            "nodes": ends,
            "edges": [e["id"] for e in chain],
            "line_ids": list(dict.fromkeys(e["object_id"] for e in chain)),
        }
