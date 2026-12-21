"""Independent route coverage, transition evidence and an optional reduced circuit."""

from __future__ import annotations

from collections import Counter
from math import fsum

from ..contract import digest
from ..core import provenance
from ..coupling.local import local_peaks, ranking
from ..jlceda.geometry import Exclusion
from .analysis import verdict
from .route_graph import topology
from .route_network import solve_circuit
from .route_pair import review_pair
from .route_parallel import parallel_windows
from .route_series import joined_topology, select_series
from .route_vias import barrel_checks, transitions
from .route_windows import window_plan, windows
from .schema import BoardTask


def with_routes(task: BoardTask | dict) -> BoardTask:
    """Append independent route reviews, retaining the original SI requests."""
    job = BoardTask.model_validate(task.model_dump() if isinstance(task, BoardTask) else task)
    body = job.model_dump()
    count = 0
    for name, a in job.analyses.items():
        if a.kind != "si" or a.line_ids or a.auto_window or a.port_inset_mm:
            continue
        key = f"{name}.route"
        if key in body["analyses"]:
            raise ValueError("Route review name already exists")
        values = a.model_dump(
            include={"reference_ohm", "loss", "sweep", "reference_net", "clearance_mm", "settings"}
        )
        values["max_windows"] = min(64, 262144 // a.sweep.points)
        if a.side_er is not None:
            values["side_er_by_layer"] = {str(a.signal_layer): a.side_er}
        selection = {"net": a.nets[0]} if len(a.nets) == 1 else {"nets": a.nets}
        body["analyses"][key] = {"kind": "route", **selection, **values}
        count += 1
    if not count:
        raise ValueError("Route review requires a full single-ended or paired SI request")
    return BoardTask.model_validate(body)


def _markers(req, graph, traces, vias, barrels, circuit):
    yield from graph["issues"]
    for via in vias:
        if via["reasons"]:
            yield {
                "kind": "route_transition",
                "reasons": via["reasons"],
                "reason": via["reasons"][0],
                "net": via.get("net", req.net),
                "layers": via["layers"],
                "object_id": via["id"],
                "at_mm": via["at_mm"],
            }
    for barrel in barrels:
        if barrel["reasons"]:
            yield {
                "kind": "route_barrel",
                "net": req.net,
                "layers": barrel["reference_layers"],
                "object_id": barrel["via_id"],
                "at_mm": barrel["at_mm"],
                "reason": barrel["reasons"][0],
                "reasons": barrel["reasons"],
            }
    for tr in traces:
        for gap in tr["excluded"]:
            blocked = [tr["obstacles"][i] for i in gap.get("obstacles", [])]
            yield {
                "kind": "route_gap",
                "net": tr.get("net", req.net),
                "layer": tr["layer"],
                "line_ids": tr["line_ids"],
                "object_id": tr["line_ids"][0],
                "run": tr["id"],
                "start_mm": gap["start_mm"],
                "blocking_ids": list(dict.fromkeys(f["object_id"] for f in blocked if "object_id" in f)),
                "affected_layers": list(dict.fromkeys(f["layer"] for f in blocked)),
                "end_mm": gap["end_mm"],
                "reason": gap["reasons"][0],
                "reasons": gap["reasons"],
            }
    if circuit and circuit["status"] != "ok":
        yield {
            **(circuit.get("marker") or {}),
            "kind": "route_circuit",
            "net": req.net,
            "reasons": circuit["quality"]["reasons"],
            "reason": circuit["quality"]["reasons"][0],
        }


def _summary(req, graph, traces, vias, barrels, circuit):
    local = [
        {
            "id": w["id"],
            "run": tr["id"],
            "layer": tr["layer"],
            **({"net": tr["net"]} if "net" in tr else {}),
            "line_ids": tr["line_ids"],
            **{k: w[k] for k in ("basis", "geometry") if k in w},
            **{k: w[k] for k in ("start_mm", "end_mm", "length_mm", "z0_ohm", "flight_ps")},
            "max_s11_abs": w["result"]["metrics"]["max_s11_abs"],
        }
        for tr in traces
        for w in tr["windows"]
    ]
    total = graph["trace_length_mm"]
    covered = fsum(w["length_mm"] for w in local)
    projections = [tr["reference_projection"] for tr in traces]
    projected = (
        min(total, fsum(p["common_mm"] for p in projections))
        if not graph.get("arc_count") and all(p is not None for p in projections)
        else None
    )
    by_kind = Counter(n["kind"] for n in graph["nodes"].values())
    return {
        "net": req.net,
        **({"series_resistor": graph["series_resistor"]} if "series_resistor" in graph else {}),
        "whole_route_si_evaluated": False,
        "line_count": graph["line_count"],
        **({k: graph[k] for k in ("arc_count", "arc_length_mm")} if graph.get("arc_count") else {}),
        "pad_count": len(graph["pads"]),
        "copper_components": graph["component_count"],
        "centreline_components": graph["centreline_component_count"],
        "bends": by_kind["bend"],
        "branches": by_kind["branch"],
        "pad_taps": by_kind["tap"],
        "via_count": len(vias),
        "transitions_ok": sum(v["status"] == "ok" for v in vias),
        "stub_count": sum(len(v["stubs"]) for v in vias),
        "barrels_ok": sum(v["status"] == "ok" for v in barrels),
        "trace_length_mm": total,
        "projected_reference_mm": projected,
        "projected_reference_fraction": projected / total if projected is not None else None,
        "distant_reference": [
            {
                "run": tr["id"],
                "signal_layer": tr["layer"],
                **{
                    k: observation[k]
                    for k in (
                        "reference_layer",
                        "intermediate_layers",
                        "face_gap_mm",
                        "clearance_mm",
                        "projected_mm",
                        "unobstructed_mm",
                        "corridor_mm",
                    )
                },
                "blocking_ids": list(
                    dict.fromkeys(obj["object_id"] for obj in observation["intervening_copper"])
                ),
            }
            for tr in traces
            for observation in tr["distant_reference"] or []
        ],
        "distant_unavailable_runs": [tr["id"] for tr in traces if tr["distant_reference"] is None],
        "reference_gaps": [
            {
                "run": tr["id"],
                "layer": tr["layer"],
                "reference_layer": layer["layer"],
                "start_mm": gap["start_mm"],
                "end_mm": gap["end_mm"],
                "length_mm": gap["length_mm"],
            }
            for tr in traces
            if tr["reference_projection"]
            for layer in tr["reference_projection"]["layers"]
            for gap in layer["gaps"]
        ],
        "via_checks": [
            {k: v[k] for k in ("id", "at_mm", "layers", "status", "reasons", "nearest_reference_via")}
            for v in vias
        ],
        "covered_mm": covered,
        "uncovered_mm": max(0.0, total - covered),
        "coverage_fraction": min(1.0, covered / total),
        "windows_ok": len(local),
        "windows": local,
        "circuit_status": circuit["status"] if circuit else "not_requested",
        "conditional_metrics": circuit["metrics"] if circuit else None,
    }


def _geometry(s, req, series=None):
    nets = series["nets"] if series else [req.net]
    s.require_route(nets, req)
    graph = joined_topology(s, series) if series else topology(s, req.net)
    vias = transitions(s, req, graph)
    if series:
        vias.extend(transitions(s, req.model_copy(update={"net": nets[1]}), graph))
        for via in vias:
            via["net"] = s.layout.holes[via["id"]].net
    return graph, vias, window_plan(s, req, graph)


def route(s, req, code, session=None, *, components=()):
    # Check strict whole-route dependencies even when the geometry plan
    # was cached by an earlier local-only request.
    if s.is_kicad and (req.circuit or req.barrels):
        s.layout.require({req.reference_net})
    if set(req.side_er_by_layer) - {str(lid) for lid in s.order[1:-1]}:
        raise Exclusion("missing_layer", "Specify side_er_by_layer only for known inner copper layers")
    if req.nets:
        data, markers, checks, usable = review_pair(s, req)
        complete = all(m["kind"] == "route_skew" and m["reason"] == "skew_exceeded" for m in markers)
        if req.circuit:
            # Local coverage markers remain useful even when all lengths are modelled.
            complete = data["circuit"]["status"] == "ok"
            summary = data["summary"]
            local_only = summary["path_issues"] or any(
                w.get("basis") == "grounded_coplanar" for w in summary["windows"]
            )
            usable = complete or (local_only and summary["windows_ok"])
        return _report(s, req, code, data, markers, complete, usable, checks)
    series = select_series(s, req, components)
    graph, vias, plan = (
        _geometry(s, req, series) if session is None else session._geometry(s, req, _geometry, series)
    )
    barrels = barrel_checks(s, req, vias)
    traces = windows(s, req, graph, plan)
    circuit = solve_circuit(s, req, graph, traces, vias)
    summary = _summary(req, graph, traces, vias, barrels, circuit)
    disturbances = [
        {"run": tr["id"], **item} for tr in traces for item in tr.get("disturbances", {}).values()
    ]
    if disturbances:
        summary["disturbances"] = disturbances
    markers = list(_markers(req, graph, traces, vias, barrels, circuit))
    segments, skipped = [], []
    if req.crosstalk:
        segments, skipped = parallel_windows(s, req, traces, local_peaks)
        summary["crosstalk"] = ranking(segments, skipped)
        markers.extend(
            {
                **part,
                "kind": "route_crosstalk",
                "net": part.get("net", req.net),
                "reason": part["reasons"][0],
            }
            for part in skipped
        )
    # End pads and launches are deliberate local exclusions in a qualified circuit.
    # A skipped or failed numerical request must still be visible in the task status.
    failed = any(
        g.get("status") == "abstain"
        or {"window_budget_exceeded", "geometry_overlay"}.intersection(g["reasons"])
        for tr in traces
        for g in tr["excluded"]
    )
    complete = (
        (circuit["status"] == "ok" if circuit else not markers)
        and not skipped
        and not failed
        and all(v["status"] == "ok" for v in barrels)
    )
    usable = (
        summary["windows_ok"]
        or summary["transitions_ok"]
        or summary["barrels_ok"]
        or summary["circuit_status"] == "ok"
        or segments
    )
    data = {
        "scope": "trace_windows_and_transitions",
        "summary": summary,
        "topology": graph,
        "transitions": vias,
        "barrels": barrels,
        "runs": traces,
        "circuit": circuit,
        "limitations": [
            "Copper connectivity and a centreline circuit have different resolution.",
            "Coverage counts accepted straight lengths only, excluding vertical distances. It is not a pass score.",
            "Projection measures saved fills on every adjacent reference, including normal antipad gaps. No clearance or connectivity is implied.",
            "Distant fill projections are geometry only. Each side is independent. Even an empty corridor does not validate a cross-section or prove a return path.",
            "Nearest reference via is a plan-view distance only. Only direct_returns passed the reference connectivity check.",
            "Via probes test local reference metal only. Stub scenarios are not resonances.",
            "No whole-route SI or device verdict. A requested circuit is conditional on its explicit idealizations.",
        ],
    }
    return _report(s, req, code, data, markers, complete, usable, [])


def _report(s, req, code, data, markers, complete, usable, checks):
    from .route_contract import annotate

    if local := s.local_reference(req.reference_net):
        complete = False
        markers.extend(dict(marker) for marker, _ in local)
        data["summary"]["reference_conditions"] = [dict(marker) for marker, _ in local]
        data["limitations"].append(
            "Local saved reference only. Excluded reference conflicts are not resolved. "
            "No net-tie continuity, global return or layout compliance is inferred."
        )
    if "thickness_check" in s.stack:
        complete = False
        markers.append(
            {
                "kind": "route_stackup",
                "reason": "stackup_thickness",
                "net": data["summary"]["net"],
                **s.stack["thickness_check"],
            }
        )
    status = "ok" if complete else "partial" if usable else "abstain"
    annotate(data, s, req, checks)
    excluded = list(
        dict.fromkeys(
            reason
            for m in markers
            if m["reason"] != "skew_exceeded"
            for reason in (m.get("reasons") or [m["reason"]])
        )
    )
    body = {
        "format": "pcbphys.route.result/1",
        "status": status,
        "hardware_validation": "not_established",
        "board_sha256": s.fingerprint,
        "specification": req.model_dump(),
        "provenance": {**provenance(), "code_sha256": code, "input_sha256": digest(req.model_dump())},
        **data,
        "excluded_reasons": excluded,
    }
    body["result_sha256"] = digest(body)
    return {
        "status": status,
        "verdict": verdict(c["verdict"] for c in checks) if complete else "inconclusive",
        "reasons": [] if complete else excluded,
        "detail": None
        if complete
        else "Inspect uncovered intervals, transition probes and circuit conditions.",
        "checks": checks,
        "markers": markers,
        "mapping": {"scope": "route_review", "route_summary": data["summary"]},
        "result": body,
    }
