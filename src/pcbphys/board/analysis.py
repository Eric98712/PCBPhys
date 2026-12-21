"""Resolve SI channels, then attach limit checks to actual sections or observation ports."""

from __future__ import annotations

import numpy as np

from .. import eye, pdn, si
from ..contract import digest
from ..eye.schema import Route
from ..jlceda import JlcTask
from ..jlceda.extract import channel_geometry, plane_pair
from ..jlceda.geometry import Exclusion
from ..si.schema import SiTask
from .dc import dc


def _channel(job, req, board, base_dir, name):
    route, mapping = None, {}
    if job.kicad:
        source = {
            "stackup": "from_board",
            "kicad": {
                "path": job.project,
                "nets": req.nets,
                "signal_layer": req.signal_layer,
                "reference_net": req.reference_net,
                "clearance_mm": req.clearance_mm,
                "port_inset_mm": req.port_inset_mm,
                "side_er": req.side_er,
            },
        }
    else:
        cross, sections, route, mapping = channel_geometry(
            board, req, thickness_unit=job.thickness_unit, source=job.source, layout=board.layout
        )
        source = {"stackup": cross, "segments": sections}
    sweep = req.sweep if req.kind == "si" else {"stop_hz": req.bitrate_bps / 2, "points": 2}
    model = SiTask(
        format="pcbphys.si/1",
        name=name,
        **source,
        reference_ohm=req.reference_ohm,
        sweep=sweep,
        edge=req.edge,
        victim=getattr(req, "victim", None),
        loss=req.loss,
        settings=req.settings,
    )
    if route:
        Route.model_validate(route).check(model)
        # The explicit SI solver has no KiCad field from which to recover a clearance.
        if req.clearance_mm < 5 * model.stackup.max_height:
            raise Exclusion(
                "insufficient_reference_clearance",
                "Signal margin must span at least 5 h",
                layer=req.signal_layer,
                at=route["slices"][0][0]["start_mm"],
            )
    if job.kicad:
        from .kicad_channel import select_channel

        selected = select_channel(board, model)
    if req.kind == "eye":
        task = eye.EyeTask(
            format="pcbphys.eye/1",
            name=name,
            channel=model,
            bitrate_bps=req.bitrate_bps,
            samples_per_ui=req.samples_per_ui,
            limits=req.limits,
            # EasyEDA direction has already been applied to the physical slices.
            reverse=job.kicad and req.reverse,
        )
        if job.kicad:
            from ..eye.analysis import _solve_channel as solve_eye

            return solve_eye(task, base_dir, selected), mapping
        return eye.solve(task, base_dir=base_dir, route=route), mapping
    if job.kicad:
        from ..si.analysis import _solve_channel as solve_si

        return solve_si(model, base_dir, selected), mapping
    report = si.solve(model, base_dir=base_dir)
    if route:
        report["geometry"] = route
        report.pop("result_sha256")
        report["result_sha256"] = digest(report)
    return report, mapping


def _limit(metric, value, limit, change, **extra):
    margin = limit - value
    verdict = "pass" if margin >= change else "fail" if margin < -change else "inconclusive"
    return {
        "metric": metric,
        "value": value,
        "relation": "<=",
        "limit": limit,
        "margin": margin,
        "change": change,
        "verdict": verdict,
        **extra,
    }


def _locations(geometry, section, end=None, lane=None):
    locations = []
    for i, trace in enumerate(geometry["slices"][section]):
        if lane is not None and lane != i:
            continue
        where = (
            {"at_mm": trace[end]} if end else {"start_mm": trace["start_mm"], "end_mm": trace["end_mm"]}
        )
        locations.append(
            {
                "net": geometry["net_names"][i],
                "layer": geometry["signal_layer"],
                "object_id": trace["uuid"],
                **where,
            }
        )
    return locations


def _peak(req, report, metric):
    n = len(req.nets)
    sweep = report["sweep"]
    if metric in ("max_sdd11_abs", "max_differential_insertion_loss_db"):
        near = metric == "max_sdd11_abs"
        data = sweep["mixed_mode"]["sdd11" if near else "sdd21"]
        magnitude = np.hypot(data["real"], data["imag"])
        lane = None
    else:
        port = {"max_s11_abs": 0, "max_insertion_loss_db": n, "max_next_abs": 1, "max_fext_abs": 3}[
            metric
        ]
        near, lane = port < n, port % n
        magnitude = np.hypot(*[np.asarray(sweep[t])[:, port, 0] for t in ("s_real", "s_imag")])
    index = int(np.argmin(magnitude) if metric.endswith("_db") else np.argmax(magnitude))
    locations = _locations(report["geometry"], 0 if near else -1, "start_mm" if near else "end_mm", lane)
    return sweep["frequency_hz"][index], locations


def _si_checks(req, report):
    checks, markers = [], []
    if req.limits is None:
        return checks, markers
    for metric, limit in req.limits.model_dump(exclude_none=True).items():
        if metric != "max_impedance_error_ohm":
            hz, locations = _peak(req, report, metric)
            check = _limit(
                metric,
                report["metrics"][metric],
                limit,
                report["metric_changes"][metric],
                frequency_hz=hz,
            )
            checks.append(check)
            if check["verdict"] == "fail":
                markers.append({"kind": "s_parameter_observation", "locations": locations, **check})
            continue
        for row in report["sections"]:
            n = len(req.nets)
            nominal = n * row["z_quasistatic_ohm"][n - 1]
            quality = row["field_quality"]
            change = nominal * (quality["mesh_relative_change"] + quality["extent_relative_change"])
            check = _limit(
                "impedance_error_ohm",
                abs(nominal - n * req.reference_ohm),
                limit,
                change,
                section=row["index"],
                nominal_impedance_ohm=nominal,
            )
            checks.append(check)
            if check["verdict"] == "fail":
                locations = _locations(report["geometry"], row["index"])
                markers.append({"kind": "section_impedance", "locations": locations, **check})
    return checks, markers


def _dc_checks(req, report, mapping):
    checks, markers = [], []
    for case in report["cases"]:
        drive = [case["currents_a"][p.id] for p in req.ports]
        for pairs, budgets, key, matrix in (
            (req.ports, req.max_drop_mv, "port_v", "z_ohm"),
            (req.observations, req.max_observation_mv, "observation_v", "h_ohm"),
        ):
            for i, pair in enumerate(pairs):
                if pair.id not in budgets:
                    continue
                # Absolute sum avoids counting cancellation in a mesh change as accuracy.
                delta = report["mesh_delta"][matrix][i]
                change = 1e3 * sum(abs(a * b) for a, b in zip(drive, delta, strict=True))
                signed = 1e3 * case[key][pair.id]
                check = _limit(
                    "abs_drop_mv" if key == "port_v" else "abs_observation_mv",
                    abs(signed),
                    budgets[pair.id],
                    change,
                    signed_mv=signed,
                    case=case["id"],
                    pair=pair.id,
                )
                checks.append(check)
                if check["verdict"] == "fail":
                    locations = [
                        {"polarity": polarity, **mapping["terminals"][getattr(pair, polarity)]}
                        for polarity in ("positive", "negative")
                    ]
                    markers.append({"kind": "dc_observation", "locations": locations, **check})
    return checks, markers


def _dc_mesh_markers(report):
    """Point to unresolved numerical checks, never attribute hardware faults."""
    quality, spec = report["quality"], report["specification"]
    flux = quality["flux_indicator"]
    if not flux["passed"] and (worst := flux.get("worst_edge")):
        start, end = worst["endpoints_mm"]
        yield {
            "kind": "mesh_resolution",
            "reason": "large_interior_flux_jumps",
            "layer": spec["layers"][worst["layer_index"]]["id"],
            "net": worst["net"],
            "start_mm": start,
            "end_mm": end,
            "port": report["ports"][worst["port_index"]]["id"],
        }
    vias = {v["id"]: v for v in spec["vias"]}
    for i, level in enumerate(quality["levels"], 1):
        change = level["changes"].get("link_a_per_a")
        if not change or change["passed"]:
            continue
        link_index, drive = change["worst_margin_index"]
        link = report["links"][link_index]
        if link["kind"] == "via" and link["id"] in vias:
            via = vias[link["id"]]
            yield {
                "kind": "mesh_resolution",
                "reason": "via_current_not_converged",
                "level": i,
                "object_id": via["id"],
                "at_mm": via["at_mm"],
                "net": via["net"],
                "layers": link["layers"],
                "port": report["ports"][drive]["id"],
                "change_a_per_a": change["change_at_index"],
                "limit_a_per_a": change["limit_at_index"],
            }


def verdict(values):
    outcomes = set(values)
    return next((x for x in ("fail", "inconclusive", "pass") if x in outcomes), "not_evaluated")


def analyze(job, req, board, base_dir, name):
    if req.kind in ("si", "eye"):
        report, mapping = _channel(job, req, board, base_dir, name)
    elif req.kind == "dc":
        report, mapping = dc(job, req, board, base_dir, name)
    elif req.kind == "magnetic":
        from .magnetic import magnetic

        report, mapping = magnetic(job, req, board, base_dir, name)
    else:
        task = JlcTask(
            format="pcbphys.jlceda/1",
            name=name,
            project=job.project,
            pcb=job.pcb,
            thickness_unit=job.thickness_unit,
            source=job.source,
            analysis=req,
        )
        plane, mapping = plane_pair(board, task)
        report = pdn.solve(plane)
    quality = report.get("quality", {})
    reasons = quality.get("reasons", [])
    if report.get("reason"):
        reasons = [*reasons, report["reason"]]
    markers = [dict(m) for m in report.get("markers", [])]
    checks = report.get("checks", [])
    result = report.get("verdict", "inconclusive")
    if report["status"] == "ok":
        if req.kind == "si":
            checks, markers = _si_checks(req, report)
        elif req.kind == "dc":
            checks, markers = _dc_checks(req, report, mapping)
        elif req.kind == "pdn":
            for marker in markers:
                marker["kind"] = marker["type"]
                marker["object_id"] = mapping["pad_ids"][marker["port"]]
                marker["drive_pad_id"] = mapping["pad_ids"][marker["drive"]]
        if req.kind in ("si", "dc"):
            result = verdict(c["verdict"] for c in checks)
    elif req.kind == "dc":
        markers.extend(_dc_mesh_markers(report))
    elif not markers and quality.get("coordinates_mm") is not None:
        markers = [
            {
                "kind": "model_exclusion",
                "reason": reasons[0],
                "at_mm": quality["coordinates_mm"],
                "layer": report.get("geometry", {}).get("affected_reference"),
            }
        ]
    return {
        "result": report,
        "mapping": mapping,
        "status": report["status"],
        "verdict": result,
        "checks": checks,
        "markers": markers,
        "reasons": reasons,
        "detail": quality.get("detail") or report.get("detail"),
    }
