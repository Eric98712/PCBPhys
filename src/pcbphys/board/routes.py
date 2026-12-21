"""Independent route coverage, transition evidence and an optional reduced circuit."""

from __future__ import annotations

from collections import Counter
from math import fsum

from ..contract import digest
from ..core import provenance
from ..jlceda.geometry import Exclusion
from .route_graph import topology
from .route_network import solve_circuit
from .route_vias import barrel_checks, transitions
from .route_windows import window_plan, windows
from .schema import BoardTask


def with_routes(task: BoardTask | dict) -> BoardTask:
    """Append independent route reviews, retaining the original single-ended SI requests."""
    job = BoardTask.model_validate(task.model_dump() if isinstance(task, BoardTask) else task)
    body = job.model_dump()
    count = 0
    for name, a in job.analyses.items():
        if a.kind != "si" or len(a.nets) != 1 or a.line_ids or a.auto_window or a.port_inset_mm:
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
        body["analyses"][key] = {"kind": "route", "net": a.nets[0], **values}
        count += 1
    if not count:
        raise ValueError("Route review requires a full, single-ended SI request")
    return BoardTask.model_validate(body)


def _markers(req, graph, traces, vias, barrels, circuit):
    yield from graph["issues"]
    for via in vias:
        if via["reasons"]:
            yield {
                "kind": "route_transition",
                "reasons": via["reasons"],
                "reason": via["reasons"][0],
                "net": req.net,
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
                "net": req.net,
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
            "line_ids": tr["line_ids"],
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


def _geometry(s, req):
    if s.is_kicad:
        s.layout.require({req.net, req.reference_net})
    graph = topology(s, req.net)
    return graph, transitions(s, req), window_plan(s, req, graph)


def route(s, req, code, session=None):
    if set(req.side_er_by_layer) - {str(lid) for lid in s.order[1:-1]}:
        raise Exclusion("missing_layer", "Specify side_er_by_layer only for known inner copper layers")
    graph, vias, plan = _geometry(s, req) if session is None else session._geometry(s, req, _geometry)
    barrels = barrel_checks(s, req, vias)
    traces = windows(s, req, graph, plan)
    circuit = solve_circuit(s, req, graph, traces, vias)
    summary = _summary(req, graph, traces, vias, barrels, circuit)
    markers = list(_markers(req, graph, traces, vias, barrels, circuit))
    excluded = list(dict.fromkeys(r for m in markers for r in (m.get("reasons") or [m["reason"]])))
    # End pads and launches are deliberate local exclusions in a qualified circuit.
    # A skipped or failed numerical request must still be visible in the task status.
    failed = any(
        g.get("status") == "abstain"
        or {"window_budget_exceeded", "geometry_overlay"}.intersection(g["reasons"])
        for tr in traces
        for g in tr["excluded"]
    )
    complete = (
        (circuit["status"] == "ok" if circuit else not excluded)
        and not failed
        and all(v["status"] == "ok" for v in barrels)
    )
    usable = (
        summary["windows_ok"]
        or summary["transitions_ok"]
        or summary["barrels_ok"]
        or summary["circuit_status"] == "ok"
    )
    status = "ok" if complete else "partial" if usable else "abstain"
    reasons = [] if complete else excluded
    body = {
        "format": "pcbphys.route.result/1",
        "status": status,
        "scope": "trace_windows_and_transitions",
        "hardware_validation": "not_established",
        "board_sha256": s.fingerprint,
        "specification": req.model_dump(),
        "summary": summary,
        "provenance": {**provenance(), "code_sha256": code, "input_sha256": digest(req.model_dump())},
        "topology": graph,
        "transitions": vias,
        "barrels": barrels,
        "runs": traces,
        "circuit": circuit,
        "excluded_reasons": excluded,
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
    body["result_sha256"] = digest(body)
    return {
        "status": status,
        "verdict": "not_evaluated" if complete else "inconclusive",
        "reasons": reasons,
        "detail": None
        if complete
        else "Inspect uncovered intervals, transition probes and circuit conditions.",
        "checks": [],
        "markers": markers,
        "mapping": {"scope": "route_review", "route_summary": summary},
        "result": body,
    }
