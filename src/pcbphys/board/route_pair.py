"""Two centreline inventories, local odd-mode fields and nominal flight-time mismatch."""

from __future__ import annotations

from collections import defaultdict
from copy import deepcopy
from math import dist, fsum, sqrt

import shapely as sh
from scipy.constants import c

from .. import si
from .analysis import _limit
from .route_graph import runs, topology
from .route_pair_network import solve_pair_circuit
from .route_parallel import _axis, parallel_windows
from .route_reference import _projection, _range, _subtract
from .route_vias import transitions
from .route_windows import line_job


def _section(req, field, part):
    cp = part.get("geometry", {}).get("coplanar_gap_mm")
    result = si.solve(
        line_job(
            req,
            field,
            part["width_mm"],
            part["length_mm"],
            part["gap_mm"],
            coplanar=cp[0] if cp else None,
        )
    )
    if result["status"] != "ok":
        return {"reasons": result["quality"]["reasons"]}
    section = result["sections"][0]
    return {
        "z_diff_ohm": section["differential_ohm"],
        "odd_flight_ps": section["flight_ps"][1],
        "field_quality": section["field_quality"],
    }


def _via_pairs(vias, settings):
    """Require unique reciprocal matches and a bonded return close to each signal."""
    positive, negative = vias
    tree = sh.STRtree([sh.Point(v["at_mm"]) for v in negative])
    options = defaultdict(list)
    for v in positive:
        for j in tree.query(
            sh.Point(v["at_mm"]), predicate="dwithin", distance=settings.max_via_spacing_mm
        ):
            other = negative[j]
            if len(v["layers"]) == 2 and v["layers"] == other["layers"]:
                options[v["id"]].append(other)
                options[other["id"]].append(v)
    used = set()
    for v in positive + negative:
        if v["id"] in used:
            continue
        matches = options[v["id"]]
        group = [v]
        reasons = []
        if not matches:
            reasons.append("unpaired_via")
        elif len(matches) != 1 or len(options[matches[0]["id"]]) != 1:
            reasons.append("ambiguous_via_pair")
        else:
            group.append(matches[0])
            used.add(matches[0]["id"])
            if any(v[key] != group[1][key] for key in ("land_mm", "drill_mm")):
                reasons.append("asymmetric_via_pair")
        for via in group:
            reasons.extend(via["reasons"])
            direct = via["direct_returns"]
            if direct and direct[0]["distance_mm"] > settings.max_return_mm:
                reasons.append("distant_return_via")
        yield {
            "via_ids": [g["id"] for g in group],
            "nets": [g["net"] for g in group],
            "centres_mm": [g["at_mm"] for g in group],
            "layers": v["layers"],
            "spacing_mm": dist(v["at_mm"], group[1]["at_mm"]) if len(group) == 2 else None,
            "returns": [next(iter(g["direct_returns"]), None) for g in group],
            "reasons": list(dict.fromkeys(reasons)),
            "status": "abstain" if reasons else "ok",
        }


def _via_flight(s, graph, edge):
    # Use each neighbouring dielectric's phase index across its midplane interval.
    a, b = (s.order.index(graph["nodes"][edge[k]]["layer"]) for k in ("a", "b"))
    layers = s.stack["layers"]
    delay = 0.0
    for i in range(a, b):
        gap = s.stack["gaps"][i]
        if any(p["er"] is None for p in gap["plies"]):
            raise ValueError("Missing via dielectric")
        index = fsum(p["height_mm"] * sqrt(p["er"]) for p in gap["plies"]) / gap["height_mm"]
        delay += (layers[i + 1]["z_mm"] - layers[i]["z_mm"]) * index * 1e9 / c
    return delay


def _flight(s, req, graph, windows, cache, *, mate):
    # Subtract accepted lengths once from each leg. The common odd flight
    # cancels in the skew, including when two legs change width together.
    remaining = defaultdict(float)
    ps = 0.0
    for e in graph["edges"].values():
        if e["kind"] == "via":
            ps += _via_flight(s, graph, e)
        else:
            remaining[e["layer"], e["width_mm"]] += e["length_mm"]
    for w in windows:
        width = w["mate"]["width_mm"] if mate else w["width_mm"]
        remaining[w["layer"], width] -= w["length_mm"]
        ps += w["odd_flight_ps"]
    for (layer, width), length in remaining.items():
        if length <= 1e-7:
            continue
        if (layer, width) not in cache:
            if len(cache) >= req.max_windows:
                raise ValueError("Too many isolated cross sections")
            model = si.solve(line_job(req, s.section(layer, req), width, 1.0))
            if model["status"] != "ok":
                raise ValueError("Unresolved isolated cross section")
            cache[layer, width] = model["sections"][0]["flight_ps"][0]
        ps += length * cache[layer, width]
    return ps


def _unpaired(traces, spans, attempted):
    """Complement of all overlaps, including those rejected by corridor/field checks."""
    by_run = defaultdict(list)
    for w in spans:
        for side in (w, w["mate"]):
            by_run[side["run"]].append(side)
    for t in traces:
        axis = _axis(t)
        cuts = sorted(
            sorted(axis.project(sh.Point(part[k])) for k in ("start_mm", "end_mm"))
            for part in by_run[t["id"]]
        )
        for a, b in _subtract([(0.0, axis.length)], cuts):
            if b - a > 1e-7:
                yield {
                    **_range(axis, a, b),
                    "net": t["net"],
                    "run": t["id"],
                    "line_ids": t["line_ids"],
                    "layer": t["layer"],
                    "reasons": ["uncoupled" if attempted else "not_attempted"],
                }


def review_pair(s, req):
    s.require_route(req.nets, req)
    graphs, legs, vias, lengths, markers = {}, {}, {}, {}, []
    for prefix, net in zip(("P", "N"), req.nets, strict=True):
        g = graphs[net] = topology(s, net)
        markers.extend(g["issues"])
        for n in g["nodes"].values():
            if n["kind"] in ("branch", "tap") or (n["pads"] and len(n["edges"]) > 1):
                markers.append(
                    {
                        "kind": "route_topology",
                        "reason": "unpaired_branch",
                        "net": net,
                        "at_mm": n["at_mm"],
                        "layer": n["layer"],
                        "node": n["id"],
                    }
                )
        one = req.model_copy(update={"net": net, "nets": None, "pair": None})
        # Via coordinates belong to the snapshot and may be reused by a RouteSession.
        vias[net] = [{**deepcopy(v), "net": net} for v in transitions(s, one, g)]
        vertical = fsum(e["length_mm"] for e in g["edges"].values() if e["kind"] == "via")
        lengths[net] = {
            "trace_length_mm": g["trace_length_mm"],
            "via_length_mm": vertical,
            "total_length_mm": g["trace_length_mm"] + vertical,
        }
        legs[net] = [
            {
                **r,
                "id": f"{prefix}{i}",
                "net": net,
                "length_mm": _axis(r).length,
                "reference_layers": s.adjacent(r["layer"]),
            }
            for i, r in enumerate(runs(g), 1)
        ]

    path_issues = list(dict.fromkeys(m["reason"] for m in markers if m["reason"] != "curved_trace"))
    # A short invalidates the identity of independent conductors. A branch
    # invalidates path totals but remains a physical obstacle to local fields.
    attempted = bool(all(legs.values())) and "foreign_contact" not in path_issues
    pairs = list(_via_pairs(list(vias.values()), req.pair))
    for pair in pairs:
        if pair["reasons"]:
            for uid, net, xy in zip(pair["via_ids"], pair["nets"], pair["centres_mm"], strict=True):
                markers.append(
                    {
                        "kind": "route_transition",
                        "reason": pair["reasons"][0],
                        "reasons": pair["reasons"],
                        "object_id": uid,
                        "at_mm": xy,
                        "net": net,
                        "layers": pair["layers"],
                    }
                )

    p, n = req.nets
    traces = legs[p] + legs[n]
    gaps = []
    for t in traces:
        t["reference_projection"] = _projection(s, req, t, _axis(t))
        for layer in t["reference_projection"]["layers"]:
            for gap in layer["gaps"]:
                gaps.append(
                    {
                        **gap,
                        "net": t["net"],
                        "layer": t["layer"],
                        "run": t["id"],
                        "reference_layer": layer["layer"],
                    }
                )
    markers.extend({**g, "kind": "route_gap", "reason": "reference_gap"} for g in gaps)
    windows, blocked = parallel_windows(s, req, legs[p], _section, legs[n]) if attempted else ([], [])
    excluded = [{**part, "net": p} for part in blocked] + list(
        _unpaired(traces, windows + blocked, attempted)
    )
    for row in excluded:
        markers.append({**row, "kind": "route_gap", "reason": row["reasons"][0]})

    skew_mm = skew_ps = None
    checks = []
    if not path_issues:
        skew_mm = abs(lengths[p]["total_length_mm"] - lengths[n]["total_length_mm"])
        cache = {}
        try:
            for net in req.nets:
                lengths[net]["flight_ps"] = _flight(s, req, graphs[net], windows, cache, mate=net == n)
            skew_ps = abs(lengths[p]["flight_ps"] - lengths[n]["flight_ps"])
        except (ValueError, ArithmeticError):
            markers.append({"kind": "route_skew", "reason": "flight_unavailable", "net": net})
        for key, value in (("skew_mm", skew_mm), ("skew_ps", skew_ps)):
            limit = getattr(req.pair, "max_" + key)
            if limit is None or value is None:
                continue
            check = _limit(key, value, limit, 0.0)
            checks.append(check)
            if check["verdict"] == "fail":
                markers.append(
                    {"kind": "route_skew", "reason": "skew_exceeded", "nets": req.nets, **check}
                )

    total = fsum(g["trace_length_mm"] for g in graphs.values())
    coupled = fsum(w["length_mm"] for w in windows)
    projected = (
        None
        if any(g.get("arc_count") for g in graphs.values())
        else min(total, fsum(t["reference_projection"]["common_mm"] for t in traces))
    )
    transitions_all = vias[p] + vias[n]
    summary = {
        "nets": req.nets,
        "net": " / ".join(req.nets),
        "whole_route_si_evaluated": False,
        "lengths": lengths,
        "path_issues": path_issues,
        "pairing_status": "attempted" if attempted else "not_attempted",
        "skew_mm": skew_mm,
        "skew_ps": skew_ps,
        "skew_checks": checks,
        "trace_length_mm": total,
        "coupled_length_mm": coupled,
        "covered_mm": 2 * coupled,
        "coverage_fraction": min(1.0, 2 * coupled / total),
        "windows": windows,
        "windows_ok": len(windows),
        "reference_gaps": gaps,
        "line_count": sum(g["line_count"] for g in graphs.values()),
        "arc_count": sum(g.get("arc_count", 0) for g in graphs.values()),
        "pad_count": sum(len(g["pads"]) for g in graphs.values()),
        "via_count": len(transitions_all),
        "via_pairs": pairs,
        "transitions_ok": sum(len(v["via_ids"]) for v in pairs if v["status"] == "ok"),
        "projected_reference_mm": projected,
        "projected_reference_fraction": projected / total if projected is not None else None,
    }
    data = {
        "scope": "differential_route_review",
        "summary": summary,
        "topology": graphs,
        "runs": traces,
        "transitions": transitions_all,
        "excluded": excluded,
        "limitations": [
            "Local symmetric odd-mode windows only. Coverage = twice accepted overlap / both planar lengths.",
            "Nominal skew uses isolated stack sections on uncovered traces, including gaps and bends, and layer-weighted via transit between taps. No launch, stub, dispersion or discontinuity delay.",
            "Lengths on ambiguous paths are copper inventories only. No end-to-end SI or compliance verdict.",
        ],
    }
    if req.circuit:
        circuit = data["circuit"] = solve_pair_circuit(s, req, data)
        summary.update(
            circuit_status=circuit["status"],
            conditional_metrics=circuit["metrics"],
            whole_route_si_evaluated=circuit["status"] == "ok",
        )
        data["limitations"] = [
            "Coverage counts screened parallel windows only. Isolated segments also enter the cascade.",
            data["limitations"][1],
            *circuit["assumptions"],
        ]
        if circuit["status"] != "ok":
            markers.insert(
                0,
                {
                    **(circuit.get("marker") or {}),
                    "kind": "route_circuit",
                    "net": summary["net"],
                    "reason": circuit["quality"]["reasons"][0],
                    "reasons": circuit["quality"]["reasons"],
                },
            )
    return data, markers, checks, not path_issues or bool(windows)
