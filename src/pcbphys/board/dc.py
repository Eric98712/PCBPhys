"""Bind physical terminals to selected copper nets on one immutable board snapshot."""

from __future__ import annotations

from collections import defaultdict

import shapely as sh

from ..evaluate import _solve_prepared
from ..geometry import prepare
from ..jlceda.geometry import Exclusion, stack
from ..schema import Job
from .mesh_policy import run_mesh


def _via(hole, req, layers):
    if req.hole_diameter != "finished_inside":
        raise Exclusion(
            "unknown_hole_diameter",
            "Confirm hole_diameter=finished_inside for vias and plated pads, not tool diameter.",
            uid=hole.uid,
            at=hole.xy,
        )
    if req.plating_um is None or hole.drill_mm + 2e-3 * req.plating_um >= hole.land_mm:
        raise Exclusion(
            "missing_or_invalid_plating",
            "Supply plating_um compatible with the annular land",
            uid=hole.uid,
            at=hole.xy,
        )
    return {
        "id": hole.uid,
        "net": hole.net,
        "at_mm": hole.xy,
        "drill_mm": hole.drill_mm,
        "plating_um": req.plating_um,
        "layers": [layers[0]["id"], layers[-1]["id"]],
        "model": req.via_model,
    }


def _clean(part, lid, net):
    """Coalesce sub-nanometre adjacent vertices created by a round cap overlay."""
    tol = 5e-7  # mm, at most 0.5 nm
    clean = sh.remove_repeated_points(part, tolerance=tol)
    if sh.get_num_coordinates(clean) == sh.get_num_coordinates(part):
        return part, 0
    if (
        clean.is_empty
        or not clean.is_valid
        or not clean.boundary.is_simple
        or len(clean.interiors) != len(part.interiors)
        or abs(clean.length - part.length)
        > 2 * tol * (sh.get_num_coordinates(part) - sh.get_num_coordinates(clean))
        or clean.symmetric_difference(part).area > min(part.length * tol, part.area * 1e-6)
    ):
        raise Exclusion(
            "unstable_overlay", f"{net}: coordinate cleanup could change copper topology", layer=lid
        )
    return clean, int(sh.get_num_coordinates(part) - sh.get_num_coordinates(clean))


def _piece(lid, net, shape):
    def ring(r):
        return [list(p) for p in r.coords[:-1]]

    return {
        "layer": str(lid),
        "net": net,
        "outline_mm": ring(shape.exterior),
        "holes_mm": [ring(r) for r in shape.interiors],
    }


def _terminal(t, board):
    uid = t.pad_id
    item = board.placement.resolve(uid)
    pad = board.layout.pads[uid]
    through = uid in board.layout.holes
    lid = (t.layer or 1) if through else item["layerId"]
    if t.layer is not None and t.layer != lid:
        raise Exclusion("wrong_pad_layer", "Select the actual surface pad layer", layer=t.layer, uid=uid)
    shape = pad.geom
    radius = getattr(t, "radius_mm", None)
    if radius is not None:
        disk = shape.centroid.buffer(radius, quad_segs=16)
        if (
            disk.is_empty
            or not shape.covers(disk)
            or (through and radius <= board.layout.holes[uid].drill_mm / 2)
        ):
            raise Exclusion(
                "contact_outside_pad",
                "Requested contact must fit inside the pad and include copper outside the hole",
                layer=lid,
                uid=uid,
            )
        shape = disk
    return _piece(lid, pad.net, shape)


def _jlc(board, job, req):
    layers, z = [], 0.0
    for row in stack(board, job.thickness_unit).layers:
        t = row["thickness_mm"]
        if row["copper"]:
            layers.append({"id": str(row["id"]), "z_mm": z + t / 2, "thickness_um": t * 1000})
        z += t
    layout = board.layout
    pads = {t.id: _terminal(t, board) for t in (*req.contacts, *req.probes)}
    selected = {item["net"] for item in pads.values()}
    copper, copper_ids, removed = _copper(layout, selected)
    vias = [_via(h, req, layers) for h in layout.holes.values() if h.net in selected]
    return _assemble(board, layers, vias, copper, copper_ids, removed, pads, selected)


def _copper(layout, selected):
    shapes, copper_ids = defaultdict(list), defaultdict(list)
    for lid, items in layout.layers.items():
        for f in items:
            if f.net not in selected:
                continue
            # Screen foreign metal and NC pads before selecting any nets.
            for other in layout.nearby(lid, f.support, f.radius):
                if f.net != other.net:
                    if (
                        f.kind == "FILL"
                        and other.kind == "VOID"
                        and f.geom.distance(other.support) >= other.radius - 1e-10
                    ):
                        continue
                    if other.kind in ("UNRESOLVED", "VOID"):
                        reason = (
                            "mechanical_hole"
                            if other.kind == "VOID"
                            else layout.blockers[other.uid]["reason"]
                        )
                        point = sh.shortest_line(f.geom, other.geom).coords[-1]
                        raise Exclusion(
                            reason,
                            f"{f.uid} on {f.net} may overlap {other.uid}",
                            uid=other.uid,
                            layer=lid,
                            at=list(point),
                        )
                    location = sh.get_point(sh.shortest_line(f.geom, other.geom), -1)
                    raise Exclusion(
                        "copper_short",
                        f"{f.uid} on {f.net} touches {other.uid} on {other.net or 'unassigned copper'}",
                        uid=other.uid,
                        layer=lid,
                        at=list(location.coords[0]),
                    )
            shapes[lid, f.net].append(f.geom)
            copper_ids[f.net].append(f.uid)
    copper = []
    removed = 0
    for (lid, net), parts in shapes.items():
        merged = sh.union_all(parts)
        if not merged.is_valid or not merged.boundary.is_simple:
            raise Exclusion(
                "ambiguous_islands", f"{net}: point contact or invalid copper union", layer=lid
            )
        cleaned = []
        for part in sh.get_parts(merged):
            clean, count = _clean(part, lid, net)
            if count:
                if not layout.outline.covers(clean):
                    raise Exclusion(
                        "unstable_overlay",
                        f"{net}: coordinate cleanup crossed the board boundary",
                        layer=lid,
                    )
                for other in layout.nearby(lid, clean):
                    if other.net != net:
                        if (
                            other.kind == "VOID"
                            and clean.distance(other.support) >= other.radius - 1e-10
                        ):
                            continue
                        raise Exclusion(
                            "unstable_overlay",
                            f"{net}: cleanup could touch {other.uid}",
                            layer=lid,
                            uid=other.uid,
                        )
            removed += count
            cleaned.append(clean)
            copper.append(_piece(lid, net, clean))
        if len(cleaned) > 1 and (
            not sh.MultiPolygon(cleaned).is_valid or not sh.MultiPolygon(cleaned).boundary.is_simple
        ):
            raise Exclusion("unstable_overlay", f"{net}: changed island connectivity", layer=lid)
    return copper, copper_ids, removed


def _assemble(board, layers, vias, copper, copper_ids, removed, pads, selected):
    mapping = {
        "copper_ids_by_net": {n: sorted(set(ids)) for n, ids in copper_ids.items()},
        "scope": "Entire selected nets including disconnected islands. Other nets screened for direct shorts.",
        "trace_end_model": "Round caps, 64-sided circle. Circular lands use 96 sides.",
        "via_assumption": "Normal through vias and plated component holes with finished inside diameter and all lands present.",
        "plated_hole_ids": [v["id"] for v in vias],
        "overlay_vertices_removed": removed,
        "fill_cutouts": {
            k: len(x["path"]) - 1
            for k, x in board.rows("FILL")
            if x.get("netName") in selected and k in copper_ids[x["netName"]] and len(x["path"]) > 1
        },
    }
    return {"layers": layers, "copper": copper, "vias": vias}, pads, mapping


def _kicad(board, req, magnetic):
    layout = board.layout
    layers = board.physical["layers"]
    pads = {}
    warnings = list(board.physical["warnings"])
    for anchor in (*req.contacts, *req.probes):
        f = layout.pad(anchor.pad_id)
        pads[anchor.id] = _piece(layout.faces[f.uid], f.net, f.geom)
        if f.uid in layout.maskless:
            warnings.append(f"{f.uid}: verify solder mask and physical access")
    selected = {p["net"] for p in pads.values()}
    layout.require(selected)
    vias = []
    for h in layout.holes.values():
        if h.net not in selected:
            continue
        if h.vector and (magnetic or req.via_model == "shell"):
            raise Exclusion(
                "slot_model",
                "Plated slots require the axial DC model. Magnetic and shell kernels require round holes.",
                uid=h.uid,
                at=h.xy,
            )
        land = layout.pads.get(h.uid)
        ring = land.geom.boundary.distance(h.axis) if land else h.land_mm / 2
        if h.drill_mm / 2 + req.plating_um * 1e-3 >= ring:
            raise Exclusion(
                "missing_or_invalid_plating", "Plating exceeds the available land", uid=h.uid, at=h.xy
            )
        vias.append(
            {
                "id": h.uid,
                "at_mm": h.xy,
                "net": h.net,
                "plating_um": req.plating_um,
                "drill_mm": h.drill_mm,
                "layers": [layout.order[0], layout.order[-1]],
                "model": req.via_model,
                **({"slot_vector_mm": list(h.vector)} if h.vector else {}),
            }
        )
    copper, ids, removed = _copper(layout, selected)
    mapping = {
        "scope": "Complete selected KiCad nets, including disconnected islands. Other metal and mechanical bores remain obstacles.",
        "copper_ids_by_net": {n: sorted(set(items)) for n, items in ids.items()},
        "plated_hole_ids": [v["id"] for v in vias],
        "plated_slot_ids": [v["id"] for v in vias if "slot_vector_mm" in v],
        "overlay_vertices_removed": removed,
        "via_assumption": "Finished bore, full-stack plating. Through pads contacted on F.Cu.",
        "trace_end_model": "Round caps, 128 sides. Three-point arcs tessellated to 0.1 um centreline sag.",
        "source_warnings": warnings,
    }
    return {"layers": layers, "copper": copper, "vias": vias}, pads, mapping


def dc(job, req, board, base_dir, name):
    run, mapping = dc_run(job, req, board, base_dir, name)
    return run.report, mapping


def dc_run(job, req, board, base_dir, name, *, magnetic=False):
    """Keep the validated FEM solution for consumers of physical current fields."""
    if job.kicad:
        data, pads, mapping = _kicad(board, req, magnetic)
    else:
        data, pads, mapping = _jlc(board, job, req)

    def terminal(t):
        geometry = pads[t.id]
        return {**t.model_dump(exclude={"pad_id", "layer", "radius_mm"}), **geometry}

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

    def resolve(task):
        physical = prepare(task, base_dir)
        if job.kicad:
            physical.hashes["kicad_sha256"] = board.board_sha256
            physical.warnings.extend(mapping["source_warnings"])
            physical.warnings.append("Saved KiCad copper only. Refill and save all zones before import.")
        return physical

    def solve_dc(physical):
        return _solve_prepared(physical, physical.job.model_dump_json(), base_dir)

    eligible = bool(job.kicad or board.placement.origins or model.vias)
    run = run_mesh(model, req, mapping, resolve, solve_dc, eligible=eligible)
    resolved = run.board.job
    anchors = {a.id: a.pad_id for a in [*req.contacts, *req.probes]}
    mapping["terminals"] = {
        t.id: {
            "object_id": anchors[t.id],
            **(
                board.layout.anchors[anchors[t.id]]
                if job.kicad
                else board.placement.origins.get(anchors[t.id], {})
            ),
            "net": t.net,
            "layer": t.layer,
            "at_mm": list(sh.Polygon(t.outline_mm).centroid.coords[0]),
        }
        for t in [*resolved.contacts, *resolved.probes]
    }
    return run, mapping
