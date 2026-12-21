"""Saved adjacent copper overlap and optional, source-traceable projected MLCCs."""

from __future__ import annotations

from math import dist, sqrt

import shapely as sh

from .. import pdn, planes
from ..jlceda import JlcTask
from ..jlceda.extract import plane_pair as rectangular_pair
from ..jlceda.geometry import Exclusion
from ..jlceda.layout import extract
from ..jlceda.schema import Anchor
from ..pdn.cavity import Unsupported
from ..pdn.schema import Port, Shunt
from ..planes.schema import patch
from .route_layout import _easy_stack


def plane_layout(board, kicad):
    if not kicad and any(row.get("polyType") == "BOARD_CUTOUT" for _, row in board.rows("POLY")):
        return extract(board, plane_projection=True)
    return board.layout


def _saved(layout, layer, net):
    features = layout.layers.get(layer, ())
    fills = [f for f in features if f.kind == "FILL" and f.net == net]
    for reason, uid, lid, xy in getattr(layout, "problems", {}).get(net, ()):
        if lid == layer and reason != "board_edge":
            raise Exclusion(reason, f"Unresolved {net} copper on {lid}", layer=lid, uid=uid, at=xy)
    if not fills:
        raise Exclusion("missing_fill", f"No saved {net} fill on {layer}", layer=layer)
    copper = sh.union_all([f.geom for f in fills])
    # KiLayout has already punched NPTHs. Internal Edge.Cuts may also remove
    # material. Neither a zone's design boundary nor a via land adds plane area.
    if not sh.Polygon(layout.outline.exterior).covers(copper):
        raise Exclusion("outside_outline", "Saved fill extends beyond the board", layer=layer)
    copper = copper.intersection(layout.outline)
    if copper.is_empty:
        raise Exclusion("missing_fill", f"No {net} copper remains on {layer}", layer=layer)
    for other in layout.nearby(layer, copper):
        if other.net == net or other.kind == "VOID":
            continue
        # A foreign via needs a real saved clearance. Never guess its antipad.
        reason = "unresolved_copper" if other.kind == "UNRESOLVED" else "copper_short"
        raise Exclusion(
            reason,
            f"{other.uid} conflicts with saved {net} copper",
            layer=layer,
            uid=other.uid,
            at=list(sh.shortest_line(copper, other.geom).coords[0]),
        )
    return copper, [f.uid for f in fills]


def pair_regions(layout, power_layer, power_net, return_layer, return_net):
    power, pids = _saved(layout, power_layer, power_net)
    ground, gids = _saved(layout, return_layer, return_net)
    regions = planes.overlap_regions(power, ground)
    return regions, {"power_fill_ids": pids, "return_fill_ids": gids}


def _material(stack, req):
    layers = [req.power_layer, req.return_layer]
    gap = next((g for g in stack["gaps"] if {g["above"], g["below"]} == set(layers)), None)
    if gap is None:
        raise Exclusion("nonadjacent_pair", "Power and return must be adjacent copper layers")
    er = {p["er"] for p in gap["plies"]}
    if None in er or len(er) != 1:
        raise Exclusion("unsupported_dielectric", "Need a known homogeneous dielectric permittivity")
    loss = req.tan_delta
    origin = "request"
    if loss is None:
        loss = gap["plies"][0].get("tan_delta")
        if any(p.get("tan_delta") != loss for p in gap["plies"]):
            raise Exclusion("unsupported_dielectric", "Provide a homogeneous loss tangent")
        origin = "saved_stackup" if loss is not None else "missing_assumed_lossless"
    copper = {layer["id"]: layer["thickness_um"] for layer in stack["layers"]}
    return {
        "power_net": req.power_net,
        "return_net": req.return_net,
        "layers": list(map(str, layers)),
        "dielectric_mm": gap["height_mm"],
        "er": er.pop(),
        "tan_delta": 0.0 if loss is None else loss,
        "copper_um": [copper[lid] for lid in layers],
        "rho_ohm_m": req.rho_ohm_m,
    }, origin


def _port(layout, anchor, net):
    if isinstance(anchor, Port):
        return anchor
    uid = anchor.pad_id
    f = layout.pad(uid) if hasattr(layout, "pad") else layout.pads.get(uid)
    if f is None or f.net != net or uid in layout.holes:
        raise Exclusion("invalid_plane_pad", f"Expected a surface pad on {net}", uid=uid)
    x, y, u, v = f.geom.bounds
    if not f.geom.equals(sh.box(x, y, u, v)):
        raise Exclusion(
            "unsupported_pad", "Use an explicit rectangular projection for this pad", uid=uid
        )
    return Port(id=anchor.id, at_mm=[(x + u) / 2, (y + v) / 2], size_mm=[u - x, v - y])


def _select(regions, ports):
    if not regions:
        raise Exclusion("no_plane_overlap", "The selected fills have no common area")
    selected = None
    for port in ports:
        try:
            index = planes.port_region(regions, port)
        except Unsupported as exc:
            raise Exclusion(exc.reason, str(exc), at=port.at_mm, uid=port.id) from exc
        if selected is not None and index != selected:
            raise Exclusion(
                "disconnected_ports", "Ports span separate overlap regions", at=port.at_mm, uid=port.id
            )
        selected = index
    return selected


def decoupling_ports(layout, inventory, power, ground, area):
    """Use M5's nominal values and pad midpoint. Never bridge two islands with a capacitor."""
    for part in inventory["components"]:
        if (part.get("power_net"), part.get("return_net")) != (power, ground):
            continue
        pads = part["pads"]
        lands = [layout.pads.get(p["pad_id"]) for p in pads]
        if any(f is None or f.uid in layout.holes for f in lands):
            yield part, None, "unresolved_projection"
            continue
        # Uniform square with the smaller of the two saved land areas.
        side = sqrt(min(f.geom.area for f in lands))
        port = Port(id=part["reference"], at_mm=part["at_mm"], size_mm=[side, side])
        axis = sh.LineString([p["at_mm"] for p in pads])
        if not area.contains_properly(axis) or not area.contains_properly(patch(port)):
            yield part, None, "outside_selected_overlap"
            continue
        yield part, port, None


def _attach(layout, inventory, req, area, ports, shunts, mapping):
    attached, excluded = [], []
    proposed = {s["id"]: s for s in inventory["shunts"]}
    requested = tuple(ports)
    for part in inventory["components"]:
        if part["status"] == "unresolved" and part["reference"].upper().startswith("C"):
            nets = [p["net"] for p in part["pads"]]
            if len(nets) == 2 and all(nets) and set(nets) != {req.power_net, req.return_net}:
                continue
            excluded.append(
                {
                    "reference": part["reference"],
                    "status": "unresolved",
                    "reasons": part["reasons"],
                    "nets": nets,
                }
            )
    for part, port, reason in decoupling_ports(layout, inventory, req.power_net, req.return_net, area):
        ref = part["reference"]
        pad = next(p["pad_id"] for p in part["pads"] if p["net"] == req.power_net)
        # Reuse an explicit power pad or a user-specified port at this exact midpoint.
        shared = next(
            (
                p.id
                for p in requested
                if mapping["pad_ids"][p.id] == pad
                or (mapping["pad_ids"][p.id] is None and dist(p.at_mm, part["at_mm"]) <= 1e-9)
            ),
            None,
        )
        if any(s.id == ref or (s.kind == "decap" and s.port == shared) for s in req.shunts):
            reason = "explicit_shunt"
        if reason:
            excluded.append({"reference": ref, "status": "excluded", "reasons": [reason]})
            continue
        if shared is None:
            if any(p.id == ref for p in ports):
                raise Exclusion("duplicate_port", f"Port ID conflicts with automatic {ref}", uid=ref)
            if len(ports) >= 16:
                raise Exclusion("port_budget", "Automatic decoupling exceeds 16 plane ports", uid=ref)
            ports.append(port)
            mapping["pad_ids"][ref] = pad
        branch = Shunt.model_validate({**proposed[ref], "port": shared or ref})
        shunts.append(branch)
        attached.append(
            {
                "reference": ref,
                "package": part["package"],
                "port": branch.port,
                "source": branch.source,
                "esr_mohm": branch.r_mohm,
                "esl_nh": branch.l_nh,
                "c_nf": branch.c_nf,
            }
        )
    mapping["provenance"].update(attached=attached, excluded=excluded)
    mapping["assumptions"].append(
        "Nominal capacitance and estimated package ESR/ESL only. No bias, mounting or via corrections. "
        "Uniform square at the pad midpoint with the smaller land area, or a shared requested projection."
    )


def _polygon(job, req, board, name, inventory, settings):
    stack = board.physical if job.kicad else _easy_stack(board, job.thickness_unit)
    material, loss = _material(stack, req)
    layout = plane_layout(board, job.kicad)
    regions, mapping = pair_regions(
        layout, req.power_layer, req.power_net, req.return_layer, req.return_net
    )
    ports = [_port(layout, p, req.power_net) for p in req.ports]
    index = _select(regions, ports)
    area = regions[index]
    try:
        rings = planes.polygon_rings(area)
    except Unsupported as exc:
        raise Exclusion(exc.reason, str(exc)) from exc
    mapping.update(
        component=index + 1,
        component_count=len(regions),
        area_mm2=area.area,
        holes=len(area.interiors),
        pad_ids={p.id: getattr(p, "pad_id", None) for p in req.ports},
        port_projection="virtual_uniform_pair_ports_no_pad_connectivity_inferred",
        provenance={"tan_delta_source": loss, "auto_decoupling": req.auto_decoupling},
        assumptions=[
            "Only the common projected copper is modeled. No fringe fields or pad connectivity inferred."
        ],
    )
    if loss == "missing_assumed_lossless":
        mapping["assumptions"].append("No saved dielectric loss tangent. Assumed tan_delta=0.")
    shunts = list(req.shunts)
    if req.auto_decoupling:
        _attach(layout, inventory, req, area, ports, shunts, mapping)
    if "modes" in settings:
        raise Exclusion("incompatible_settings", "Use FEM settings instead of rectangular modes")
    settings.setdefault("mesh_rtol", 0.02)
    settings.setdefault("max_edge_mm", min(1.0, 2 * min(min(p.size_mm) for p in ports)))
    task = planes.PolygonTask(
        format="pcbphys.planes.polygon/1",
        name=name,
        plane={**material, **rings, "source": job.source},
        ports=ports,
        shunts=shunts,
        probes=req.probes,
        sweep=req.sweep,
        settings=settings,
    )
    return planes.solve(planes.PlanesTask(format="pcbphys.planes/1", pdn=task)), mapping


def solve_pair(job, req, board, name, inventory):
    settings = req.settings.model_dump(exclude_unset=True) if req.settings else {}
    if (
        not job.kicad
        and not req.auto_decoupling
        and req.tan_delta is None
        and all(isinstance(p, Anchor) for p in req.ports)
        and settings.keys() <= {"modes", "peak_rtol"}
        and not any(board.atoms.get(kind) for kind in ("COMPONENT", "VIA", "PAD_NET", "ATTR"))
    ):
        # Preserve the original rectangular solver, truncation bound and report.
        legacy = JlcTask(
            format="pcbphys.jlceda/1",
            name=name,
            project=job.project,
            pcb=job.pcb,
            thickness_unit=job.thickness_unit,
            source=job.source,
            analysis=req.model_dump(exclude={"auto_decoupling", "tan_delta"}, exclude_none=True),
        )
        try:
            plane, mapping = rectangular_pair(board, legacy)
        except Exclusion as exc:
            if exc.reason not in {
                "nonrectangular_pair",
                "ambiguous_plane",
                "unsupported_object",
                "unsupported_pad",
            }:
                raise
        else:
            return pdn.solve(plane), mapping
    return _polygon(job, req, board, name, inventory, settings)
