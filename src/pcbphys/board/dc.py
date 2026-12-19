"""Read explicit EasyEDA copper, then use the same 2.5D sheet solver as KiCad."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import replace

import shapely as sh

from ..evaluate import solve as solve_dc
from ..jlceda.geometry import Exclusion, pad_info, polygon, screen_board, stack
from ..jlceda.reader import COPPER, layer_no, mm, number
from ..schema import Job


def _shape(kind, uid, row):
    lid = layer_no(row.get("layerId"))
    if row.get("partitionId") or lid in (11, 12):
        raise Exclusion("unsupported_layer", f"Ambiguous {kind} layer or partition", uid=uid, layer=lid)
    if lid not in COPPER:
        return None
    if kind == "PAD":
        if lid not in (1, 2):
            raise Exclusion("unsupported_pad", "Expected top or bottom copper pad", uid=uid, layer=lid)
        (x, y), (w, h) = pad_info(uid, row)
        return sh.box(
            round(x - w / 2, 12), round(y - h / 2, 12), round(x + w / 2, 12), round(y + h / 2, 12)
        )
    if kind == "LINE":
        start = [mm(row.get(k)) for k in ("startX", "startY")]
        end = [mm(row.get(k)) for k in ("endX", "endY")]
        width = mm(row.get("width"))
        if start == end or width <= 0:
            raise Exclusion(
                "invalid_line", "Nonpositive trace length or width", at=start, uid=uid, layer=lid
            )
        return sh.LineString([start, end]).buffer(width / 2, quad_segs=16)
    if (
        kind != "FILL"
        or row.get("fillStyle") != "SOLID"
        or number(row.get("width"), "fill stroke") != 0
        or row.get("isBridgingCopper")
        or row.get("networkList")
        or row.get("refs")
        or not isinstance(row.get("path"), list)
        or len(row["path"]) != 1
    ):
        raise Exclusion(
            "unresolved_copper",
            "Use explicit SOLID zero-stroke FILL. A POUR boundary is not saved copper.",
            layer=lid,
            uid=uid,
        )
    return polygon(row["path"][0])


def _via(uid, row, req, layers, selected):
    at = [mm(row.get(k)) for k in ("centerX", "centerY")]
    if (
        row.get("viaType") != "NORMAL"
        or row.get("ruleName") != ""
        or row.get("unusedInnerLayers")
        or row.get("partitionId")
        or "layerId" in row
        or not isinstance(row.get("netName"), str)
    ):
        raise Exclusion(
            "unsupported_via",
            "Need ordinary through vias, no layer rule or hidden lands",
            uid=uid,
            at=at,
        )
    hole, land = [mm(row.get(k)) for k in ("holeDiameter", "viaDiameter")]
    if not 0 < hole < land:
        raise Exclusion(
            "invalid_via", "Expected a positive finished hole and annular land", uid=uid, at=at
        )
    barrel = None
    if row.get("netName") in selected:
        if req.hole_diameter != "finished_inside":
            raise Exclusion(
                "unknown_hole_diameter",
                "Confirm hole_diameter=finished_inside. Tool diameter cannot substitute for the bore.",
                uid=uid,
                at=at,
            )
        if req.plating_um is None or hole + 2e-3 * req.plating_um >= land:
            raise Exclusion(
                "missing_or_invalid_plating",
                "Supply measured plating_um compatible with the annular land",
                uid=uid,
                at=at,
            )
        barrel = {
            "id": uid,
            "net": row["netName"],
            "at_mm": at,
            "drill_mm": hole,
            "plating_um": req.plating_um,
            "layers": [layers[0]["id"], layers[-1]["id"]],
            "model": req.via_model,
        }
    return sh.Point(at).buffer(land / 2, quad_segs=req.settings.via_sides // 4), barrel


def _ring(shape):
    return [list(p) for p in shape.exterior.coords[:-1]]


def _jlc(board, job, req):
    # Every removed VIA is handled below, including foreign lands in the short check.
    outline = screen_board(replace(board, atoms={k: v for k, v in board.atoms.items() if k != "VIA"}))
    layers, z = [], 0.0
    for row in stack(board, job.thickness_unit).layers:
        t = row["thickness_mm"]
        if row["copper"]:
            layers.append({"id": str(row["id"]), "z_mm": z + t / 2, "thickness_um": t * 1000})
        z += t
    lids = [int(row["id"]) for row in layers]
    selected = set()
    for term in [*req.contacts, *req.probes]:
        pad = board.atoms.get("PAD", {}).get(term.pad_id)
        if not pad or not isinstance(pad.get("netName"), str) or not pad["netName"].strip():
            raise Exclusion("missing_pad", "Select a named PCB-level surface PAD", uid=term.pad_id)
        selected.add(pad["netName"])
    shapes, pads, copper_ids, vias = defaultdict(list), {}, defaultdict(list), []
    copper = []

    def add(uid, lid, net, shape):
        if not isinstance(net, str):
            raise Exclusion("invalid_net", "Expected a copper net name", uid=uid, layer=lid)
        if lid not in lids or not outline.covers(shape):
            raise Exclusion(
                "invalid_extent", "Copper outside stack or board outline", uid=uid, layer=lid
            )
        shapes[lid].append((uid, net, shape))
        if net in selected:
            piece = {"layer": str(lid), "net": net, "outline_mm": _ring(shape)}
            copper.append(piece)
            copper_ids[net].append(uid)
            return piece
        return None

    for kind in ("PAD", "LINE", "FILL", "POUR"):
        for uid, row in board.rows(kind):
            shape = _shape(kind, uid, row)
            if shape is None:
                continue
            piece = add(uid, row["layerId"], row.get("netName"), shape)
            if kind == "PAD" and piece:
                pads[uid] = piece
    for uid, row in board.rows("VIA"):
        land, via = _via(uid, row, req, layers, selected)
        for lid in lids:
            add(uid, lid, row.get("netName"), land)
        if via:
            vias.append(via)
    # Discarding inactive nets before this check could conceal a short to the rail.
    for lid, items in shapes.items():
        tree = sh.STRtree([part for _, _, part in items])
        for uid, net, part in items:
            if net not in selected:
                continue
            for j in tree.query(part, predicate="intersects"):
                foreign_id, other, shape = items[j]
                if net != other:
                    location = part.intersection(shape).representative_point()
                    raise Exclusion(
                        "copper_short",
                        f"{uid} on {net} touches {foreign_id} on {other}",
                        uid=foreign_id,
                        layer=lid,
                        at=list(location.coords[0]),
                    )
    mapping = {
        "copper_ids_by_net": {n: sorted(set(ids)) for n, ids in copper_ids.items()},
        "scope": "Entire selected nets including disconnected islands. Other nets screened for direct shorts.",
        "trace_end_model": "Round caps, 64-sided circle",
        "via_assumption": "NORMAL through vias with finished inside holeDiameter and all annular lands present.",
    }
    return {"layers": layers, "copper": copper, "vias": vias}, pads, mapping


def dc(job, req, board, base_dir, name):
    if job.kicad:
        data = {
            "layers": "from_board",
            "kicad": {
                "path": job.project,
                "plating_um": req.plating_um,
                "via_model": req.via_model,
            },
        }
        mapping = {"scope": "Saved KiCad copper, pad labels use Reference.Pad"}
    else:
        data, pads, mapping = _jlc(board, job, req)

    def terminal(t):
        geometry = {"pad": t.pad_id} if job.kicad else pads[t.pad_id]
        return {**t.model_dump(exclude={"pad_id"}), **geometry}

    model = Job(
        format="pcbphys.dc/1",
        name=name,
        **data,
        contacts=[terminal(t) for t in req.contacts],
        probes=[terminal(t) for t in req.probes],
        resistors=req.resistors,
        ports=req.ports,
        observations=req.observations,
        cases=req.cases,
        settings=req.settings,
        material=req.material,
        temperature_c=req.temperature_c,
    )
    run = solve_dc(model, base_dir=base_dir)
    resolved = run.board.job
    anchors = {a.id: a.pad_id for a in [*req.contacts, *req.probes]}
    mapping["terminals"] = {
        t.id: {
            "object_id": anchors[t.id],
            "net": t.net,
            "layer": t.layer,
            "at_mm": list(sh.Polygon(t.outline_mm).centroid.coords[0]),
        }
        for t in [*resolved.contacts, *resolved.probes]
    }
    return run.report, mapping
