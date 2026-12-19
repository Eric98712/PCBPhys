"""Select a straight window between ideal port planes and its immediate real references."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path

from shapely import LineString, Point, Polygon, union_all
from shapely.errors import GEOSException

from .. import kicad as k
from ..stackup import StackError, parse_root, parse_stackup
from .board import TOL, UnsupportedBoard, _check_pads, _parse_tracks, _polygon, _slice
from .network import dielectric_infinity
from .schema import Broadband, Segment, Stackup, check_segments


def _resolve_layer(root, model, source):
    by_net = {n: set() for n in source.nets}
    for seg in k._children(root, "segment"):
        net = model.nets.resolve(seg)
        if net in by_net:
            (layer,) = k._copper_layers(seg, model.layers)
            by_net[net].add(layer)
    if any(not v for v in by_net.values()):
        raise ValueError("Missing selected KiCad signal")
    if source.signal_layer is not None:
        layer = source.signal_layer
        if layer not in model.layers:
            raise ValueError(f"Unknown signal_layer {layer}")
        if any(layer not in s for s in by_net.values()):
            raise UnsupportedBoard("missing_signal_layer", f"Expected all selected signals on {layer}")
        if not source.port_inset_mm and any(len(s) > 1 for s in by_net.values()):
            raise UnsupportedBoard(
                "multiple_signal_layers", "Route changes layer. Select explicit inset port planes"
            )
        return layer
    choices = set.union(*by_net.values())
    if len(choices) != 1:
        raise UnsupportedBoard(
            "multiple_signal_layers",
            "Select signal_layer and inset the port planes to isolate one uniform route",
        )
    return next(iter(choices))


def _build_stack(job, stack, idx):
    names = [r["id"] for r in stack["layers"]]
    gaps = stack["gaps"]

    # Coordinates increase towards B.Cu. For bottom microstrip mirror the normal.
    def plies(index, reverse=False):
        seq = gaps[index]["plies"]
        if any(p["er"] is None for p in seq):
            raise UnsupportedBoard(
                "missing_permittivity",
                f"Missing epsilon_r between {names[index]} and {names[index + 1]}",
            )
        return [{"height_mm": p["height_mm"], "er": p["er"]} for p in (seq[::-1] if reverse else seq)]

    embedded = 0 < idx < len(names) - 1
    bottom = plies(idx) if idx < len(names) - 1 else plies(idx - 1, True)
    top = plies(idx - 1, True) if embedded else None
    side = job.kicad.side_er
    if side is not None and not embedded:
        raise ValueError("side_er is only valid for a buried signal")
    if embedded and not side and top[0]["er"] != bottom[0]["er"]:
        raise UnsupportedBoard(
            "unknown_side_dielectric",
            "Specify kicad.side_er beside the buried copper. It touches unlike dielectrics",
        )
    try:
        field = Stackup(
            kind="stripline" if embedded else "microstrip",
            thickness_mm=stack["layers"][idx]["thickness_um"] / 1000,
            height_mm=sum(p["height_mm"] for p in bottom),
            er=bottom[0]["er"],
            lower_plies=bottom,
            upper_plies=top,
            side_er=side,
            source="KiCad setup.stackup; dielectric plies listed outward from trace",
        )
    except ValueError as exc:
        raise UnsupportedBoard("unsupported_cross_section", str(exc)) from exc
    if isinstance(job.loss, Broadband):
        eps = [e for _, e in field.lower + field.upper]
        if embedded:
            eps.append(field.wall_er)
        if min(dielectric_infinity(e, job.loss) for e in eps) < 1:
            raise UnsupportedBoard("invalid_dielectric_law", "High-frequency permittivity below one")
    return field


def _crop(tracks, direction, inset):
    if not inset:
        return tracks
    x, y = direction
    out = []
    for rows in tracks:
        start, stop = rows[0]["a"] + inset, rows[-1]["b"] - inset
        if start + TOL >= stop:
            raise UnsupportedBoard("port_inset", "Port insets leave no trace to evaluate")
        selected = []
        for r in rows:
            a, b = max(r["a"], start), min(r["b"], stop)
            if b - a <= TOL:
                continue
            h = r["h"]
            selected.append(
                {
                    **r,
                    "a": a,
                    "b": b,
                    "p": (a * x - h * y, a * y + h * x),
                    "q": (b * x - h * y, b * y + h * x),
                }
            )
        if not selected:
            raise UnsupportedBoard("port_inset", "Empty trace after port selection")
        out.append(selected)
    return out


def _plane_fills(root, model, layer, net):
    planes = []
    for z in k._children(root, "zone"):
        if layer not in k._layers(z, model.layers):
            continue
        if k._children(z, "keepout"):
            raise UnsupportedBoard("reference_keepout", f"Keepout on {layer}")
        if model.nets.resolve(z) != net:
            continue
        outline = k._children(z, "polygon")
        if not outline:
            raise ValueError("Missing reference zone design")
        intended = Polygon(k._points(outline[0]), [k._points(p) for p in outline[1:]])
        if not intended.is_valid:
            raise UnsupportedBoard("ambiguous_outline", f"Bad zone on {layer}")
        for p in k._children(z, "filled_polygon"):
            if k._copper_layers(p, model.layers) == [layer]:
                planes.append(k.shapes.filled_polygon(k._points(p)).intersection(intended))
    return union_all(planes)


def _reference(root, model, layer, net, centerlines, corridor):
    ref = _plane_fills(root, model, layer, net)
    if ref.is_empty:
        raise UnsupportedBoard("no_reference", f"No saved {net} plane on {layer}")
    missing = corridor.difference(ref)
    if not missing.is_empty:
        cross = centerlines.difference(ref)
        problem = missing if cross.is_empty else cross
        if cross.is_empty:
            point = problem.representative_point()
        else:
            spans = list(problem.geoms) if hasattr(problem, "geoms") else [problem]
            span = max(spans, key=lambda s: s.length)
            point = (
                span.interpolate(0.5, normalized=True) if span.length else span.representative_point()
            )
        raise UnsupportedBoard(
            "reference_margin" if cross.is_empty else "reference_gap",
            f"{layer} / {net} does not cover the selected traces and margin",
            point.coords[0],
        )
    # Only a connected component that actually covers the corridor can serve as return.
    parts = list(ref.geoms) if ref.geom_type == "MultiPolygon" else [ref]
    for part in parts:
        if part.covers(corridor):
            return part
    raise UnsupportedBoard("fragmented_reference", f"Discontinuous reference on {layer}")


def _read(job, root, info, slicer):
    source = job.kicad
    stack = parse_stackup(root)
    names = [r["id"] for r in stack["layers"]]
    model = k._Board(root, 1e-6, layers=names)
    layer = _resolve_layer(root, model, source)
    idx = names.index(layer)
    refs = [names[n] for n in (idx - 1, idx + 1) if 0 <= n < len(names)]
    info.update(
        signal_layer=layer,
        reference_layers=refs,
        stackup=stack,
        port_inset_mm=source.port_inset_mm,
        net_names=source.nets,
        reference_net=source.reference_net,
        clearance_mm=source.clearance_mm,
    )
    field = _build_stack(job, stack, idx)
    info["resolved_stackup"] = field.model_dump()
    if k._children(root, "arc"):
        raise UnsupportedBoard("arc", "Arc conductors are outside the supported subset")
    for z in k._children(root, "zone"):
        if (
            not k._children(z, "keepout")
            and layer in k._layers(z, names)
            and model.nets.resolve(z) in source.nets
        ):
            raise UnsupportedBoard("signal_zone", "Signal copper pours change the local cross section")
    try:
        model.convert(root)
    except ValueError as exc:
        if "filled_polygon" in str(exc) or "not filled" in str(exc):
            raise UnsupportedBoard("missing_fill", "Refill all zones and save the board") from exc
        raise UnsupportedBoard("unsupported_conductor", str(exc)) from exc
    tracks, direction = _parse_tracks(root, model, source.nets, layer=layer)
    selected = _crop(tracks, direction, source.port_inset_mm)
    segments, slices = slicer(selected, direction)
    info["slices"] = slices
    lines = union_all([LineString((r[0]["p"], r[-1]["q"])) for r in selected])
    padding = max(r["w"] for track in selected for r in track) / 2 + source.clearance_mm
    corridor = lines.convex_hull.buffer(padding * 1.00031, quad_segs=32)
    if not model.edges:
        raise UnsupportedBoard("missing_outline", "Need a closed Edge.Cuts boundary")
    if not k.shapes.board_outline(model.edges).covers(corridor):
        raise UnsupportedBoard(
            "board_edge", "A board edge or internal cutout intersects the requested clearance"
        )
    if not source.port_inset_mm:
        _check_pads(model, source.nets, tracks, corridor, layer=layer)
    else:
        for pad in model.pads.values():
            if (
                pad["net"] in source.nets
                and pad["layer"] == layer
                and _polygon(pad).intersects(corridor)
            ):
                raise UnsupportedBoard("pad_inside_window", "Move port planes beyond all launch metal")
    for via in model.vias:
        if Point(via["at_mm"]).distance(corridor) <= model.land_radius[via["id"]]:
            raise UnsupportedBoard(
                "via_near_trace",
                "A via or pin land intersects the selected trace corridor",
                via["at_mm"],
            )
    # Check pads/lands on the signal layer, including a via whose centre lies outside the corridor.
    for item in model.copper:
        if item["layer"] not in [layer, *refs]:
            continue
        if item["layer"] == layer and item["net"] in source.nets:
            continue
        if item["layer"] in refs and item["net"] == source.reference_net:
            continue
        poly = _polygon(item)
        if corridor.intersects(poly):
            if item["layer"] in refs:
                info["affected_reference"] = item["layer"]
            xy = poly.intersection(corridor).representative_point().coords[0]
            reason = "neighbour_copper" if item["layer"] == layer else "reference_net_mismatch"
            raise UnsupportedBoard(
                reason, f"{item['layer']} contains {item['net']} within the requested margin", xy
            )
    planes = []
    for ref in refs:
        try:
            planes.append(_reference(root, model, ref, source.reference_net, lines, corridor))
        except UnsupportedBoard:
            info["affected_reference"] = ref
            raise
    links = [
        v["at_mm"]
        for v in model.vias
        if v["net"] == source.reference_net
        and all(
            p.contains(Point(v["at_mm"]))
            and p.boundary.distance(Point(v["at_mm"])) > model.land_radius[v["id"]]
            for p in planes
        )
    ]
    if len(refs) == 2 and not links:
        raise UnsupportedBoard(
            "unlinked_references",
            "No same-net through connection of the two reference regions was established",
        )
    info["reference_vias_mm"] = links
    info["warnings"] = [
        *stack["warnings"],
        *model.warnings,
        "Only the selected segment between ideal port planes enters this model. No launch, via or stub S parameters.",
        "References are treated as equipotential sheets. Deeper layers behind them, mask and dispersion of local geometry are excluded.",
    ]
    if isinstance(job.loss, Broadband):
        info["warnings"].append("All dielectric plies use the same specified fractional loss law.")
    return field, segments, info


def extract_window(job, path: Path, slicer):
    """Check one common physical corridor, even when the port planes are staggered."""
    raw = path.read_bytes()
    root = parse_root(raw)
    info = {"type": "kicad", "board_sha256": sha256(raw).hexdigest()}
    try:
        return _read(job, root, info, slicer)
    except (StackError, UnsupportedBoard) as exc:
        err = exc if isinstance(exc, UnsupportedBoard) else UnsupportedBoard(exc.code, str(exc))
        err.geometry = info
        err.board_sha256 = info["board_sha256"]
        if err is exc:
            raise
        raise err from exc
    except (IndexError, TypeError, OverflowError, GEOSException) as exc:
        raise ValueError("Invalid multilayer geometry") from exc


def extract_layers(job, path: Path):
    from .analysis import Geometry

    field, raw, info = extract_window(job, path, _slice)
    try:
        segments = [Segment.model_validate(s) for s in raw]
        check_segments(segments, field, job.lines)
    except ValueError as exc:
        error = UnsupportedBoard("unsupported_cross_section", str(exc))
        error.geometry, error.board_sha256 = info, info["board_sha256"]
        raise error from exc
    return Geometry(segments, info)
