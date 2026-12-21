"""Directed board branches of one commutation loop and independent SW coupling windows."""

from __future__ import annotations

from shapely.errors import GEOSException

from ..contract import digest
from ..coupling.local import local_peaks
from ..coupling.solve import code_hash as coupling_hash
from ..jlceda.geometry import Exclusion
from .magnetic import magnetic
from .route_graph import runs, topology
from .route_layout import snapshot
from .route_parallel import parallel_windows
from .route_schema import RouteRequest


def scope():
    return {
        "scope": "pcb_copper_only",
        "closure": "external_paths_excluded",
        "excluded_parasitics": ["MOSFET", "inductor", "capacitor", "packages", "solder"],
    }


def _pad_locations(board, req):
    """Fall back to real observation pads if an error has no geometric witness."""
    try:
        pads = board.layout.pads
    except (ValueError, GEOSException):
        return []
    return [
        {"object_id": t.pad_id, "net": f.net, "at_mm": list(f.geom.centroid.coords[0])}
        for t in req.contacts
        if (f := pads.get(t.pad_id)) is not None and not f.geom.is_empty
    ]


def locate_exclusion(markers, reasons, board, req):
    """Retain solver witnesses, distinguishing fallback locations from fault sites."""
    if not markers:
        markers.append({"kind": "model_exclusion", "reason": reasons[0]})
    locations = None
    for marker in markers:
        if any(marker.get(k) for k in ("at_mm", "start_mm", "choices", "locations")):
            continue
        if locations is None:
            locations = _pad_locations(board, req)
        if locations:
            marker.update(
                locations=locations, location_role="loop_observation_pads", at_mm=locations[0]["at_mm"]
            )


def _traces(s, net):
    if s.is_kicad:
        s.layout.require({net})
    objects = s.by_net.get(net, [])
    if any(f.kind == "LINE" for _, f in objects):
        graph = topology(s, net)
        for issue in graph["issues"]:
            if issue["reason"] in {"foreign_contact", "overlap", "degenerate_edge"}:
                exc = Exclusion(issue["reason"], f"Unresolved conductor on {net}")
                exc.marker.update(issue)
                raise exc
        return list(runs(graph))
    location = {}
    if objects:
        lid, f = objects[0]
        location = {"layer": lid, "uid": f.uid, "at": list(f.geom.representative_point().coords[0])}
    exc = Exclusion("missing_line", f"No straight copper trace on {net}", **location)
    exc.marker["net"] = net
    raise exc


def _excluded(exc):
    reason = getattr(exc, "reason", getattr(exc, "code", "coupling_unavailable"))
    return {**getattr(exc, "marker", {}), "reasons": [reason], "detail": str(exc)[:512]}


def _coupling(job, req, board):
    s = snapshot(board, job, board.board_sha256)
    if set(req.side_er_by_layer) - {str(lid) for lid in s.order[1:-1]}:
        raise Exclusion("missing_layer", "Select an existing inner layer for side permittivity")
    if s.is_kicad:
        s.layout.require({req.reference_net})
    switch_runs = _traces(s, req.switch_node)
    # The local solver drives the neighbouring strip. Build victim runs, never
    # transpose SW and FB (in particular their widths or their coordinates).
    route = RouteRequest(
        kind="route",
        net=req.sensitive_nets[0],
        reference_net=req.reference_net,
        clearance_mm=req.clearance_mm,
        min_window_mm=req.min_window_mm,
        reference_ohm=req.reference_ohm,
        max_windows=req.max_windows,
        sweep=req.sweep,
        loss={"model": "lossless"},
        side_er_by_layer=req.side_er_by_layer,
        crosstalk=req.crosstalk,
    )
    traces, missing = [], []
    for net in req.sensitive_nets:
        try:
            victim_runs = _traces(s, net)
        except (ValueError, ArithmeticError, GEOSException) as exc:
            missing.append({**_excluded(exc), "net": net})
            continue
        for run in victim_runs:
            traces.append({**run, "id": f"V{len(traces) + 1}", "net": net})
    segments, excluded = parallel_windows(
        s, route, traces, local_peaks, aggressor_net=req.switch_node, aggressor_runs=switch_runs
    )
    excluded.extend(missing)
    # Different victims have no common receiving port. Never sum their peaks.
    segments.sort(key=lambda p: (p["gap_mm"], -p["length_mm"], p["net"]))
    return {
        "scope": "independent_local_matched_four_ports",
        "code_sha256": coupling_hash(),
        "status": ("partial" if segments else "abstain") if excluded else "ok",
        "switch_node": req.switch_node,
        "nearest_by_net": {
            net: next((p["id"] for p in segments if p["net"] == net), None) for net in req.sensitive_nets
        },
        "segments": segments,
        "excluded": excluded,
    }


def power_loop(job, req, board, base_dir, name):
    field, mapping = magnetic(job, req.magnetic_request(), board, base_dir, name)
    # The magnetic solver tests both the complete port matrix and the signed
    # unit-current combination, including the DC mesh and projection changes.
    report = {
        "format": "pcbphys.power_loop.result/1",
        "board_sha256": field["board_sha256"],
        "specification": req.model_dump(),
        "provenance": {**field["provenance"], **scope()},
        "hardware_validation": "not_established",
        "limitations": [
            *field["limitations"],
            "Coupling covers same-layer straight overlaps only. Peaks are sampled matched NEXT/FEXT "
            "magnitudes per incident wave, excluding external loads, other parallel lines and switching waveforms.",
        ],
        "magnetic": field,
        "status": field["status"],
        "verdict": field["verdict"],
        "quality": {"reasons": list(field["quality"]["reasons"])},
        "detail": field["quality"].get("detail"),
        "checks": [],
        "markers": list(field.get("markers", [])),
    }
    if field["status"] == "ok":
        _accepted_field(report, field)
        if req.switch_node is not None:
            _attach_coupling(report, job, req, board)
    report["quality"]["passed"] = report["status"] == "ok"
    if report["status"] == "abstain":
        locate_exclusion(report["markers"], report["quality"]["reasons"], board, req)
    report["result_sha256"] = digest(report)
    return report, mapping


def _accepted_field(report, field):
    mode = field["mode_matrix"]
    report.update(
        loop_nh=mode["partial_nh"][0][0],
        change_nh=mode["change_nh"][0][0],
        dc_resistance_ohm=mode["dc_resistance_ohm"][0][0],
        self_sum_nh=mode["self_sum_nh"][0],
        mutual_sum_nh=mode["mutual_sum_nh"][0],
        port_order=field["port_order"],
        partial_nh=field["partial_nh"],
        checks=[{**c, "metric": "loop_nh"} for c in field["checks"]],
        markers=[
            {
                **m,
                "kind": "power_loop",
                "metric": "loop_nh",
                "reason": "loop_inductance_exceeded",
                "at_mm": m["locations"][0]["at_mm"],
            }
            for m in field["markers"]
        ],
    )


def _attach_coupling(report, job, req, board):
    try:
        screen = _coupling(job, req, board)
    except (ValueError, ArithmeticError, GEOSException) as exc:
        screen = {
            "status": "abstain",
            "switch_node": req.switch_node,
            "segments": [],
            "excluded": [_excluded(exc)],
        }
    report["crosstalk"] = screen
    if screen["excluded"]:
        report["status"] = "abstain"
        if report["verdict"] != "fail":
            report["verdict"] = "inconclusive"
        report["detail"] = "Incomplete SW coupling screen. Only accepted intervals have peaks."
        report["quality"]["reasons"] = list(
            dict.fromkeys(reason for part in screen["excluded"] for reason in part["reasons"])
        )
        report["markers"].extend(
            {**part, "kind": "power_loop_crosstalk", "reason": part["reasons"][0]}
            for part in screen["excluded"]
        )
