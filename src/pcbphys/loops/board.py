"""Read-only extraction of isolated, fully identifiable KiCad return-path fixtures."""

from __future__ import annotations

from hashlib import sha256
from math import dist, pi, sqrt
from pathlib import Path

import sexpdata
from shapely import LineString, Point, Polygon, box, union_all
from shapely.affinity import affine_transform
from shapely.errors import GEOSException

from .. import kicad as k
from ..si.board import TOL, UnsupportedBoard, _check_pads, _parse_tracks, _polygon
from .schema import Aperture, Barrel, Slot, SlotBoard, Via, ViaBoard

TWO = ["F.Cu", "B.Cu"]


def _reject(code, detail, xy=None):
    raise UnsupportedBoard(code, detail, xy)


def _uid(item):
    v = k._field(item, "uuid", optional=True) or k._field(item, "tstamp", optional=True)
    return str(v[0]) if v else None


def _stack(root, names):
    from ..stackup import StackError, parse_stackup

    if k._layer_names(root) != names:
        _reject("layer_count", f"Expected {names}")
    try:
        stack = parse_stackup(root)
    except StackError as exc:
        _reject(exc.code, str(exc))
    gaps = []
    for gap in stack["gaps"]:
        plies = gap["plies"]
        if len(plies) != 1:
            _reject("layered_dielectric", "Local loop screening requires one dielectric per gap")
        if plies[0]["er"] is None:
            _reject("missing_stackup", "Permittivity missing for electrical-size check")
        gaps.append({"height_mm": gap["height_mm"], "er": plies[0]["er"]})
    return {
        "copper_mm": {layer["id"]: layer["thickness_um"] / 1000 for layer in stack["layers"]},
        "gaps": gaps,
    }


def _planes(root, model, names, ref):
    if not model.edges:
        _reject("missing_outline", "Edge.Cuts required for clipping checks")
    edge = k.shapes.board_outline(model.edges)
    if edge.geom_type != "Polygon" or len(edge.interiors):
        _reject("board_cutout", "Only a single unperforated board outline is supported")
    result = {}
    for zone in k._children(root, "zone"):
        layers = k._layers(zone)
        if (
            len(layers) != 1
            or layers[0] not in names
            or layers[0] in result
            or k._children(zone, "keepout")
        ):
            _reject(
                "zone_configuration",
                "Expected exactly one solid reference zone per selected layer, no keepouts",
            )
        layer = layers[0]
        if model.nets.resolve(zone) != ref:
            _reject("reference_net", "Both sides must use the same named reference")
        fill = k._field(zone, "fill", optional=True)
        if (
            not fill
            or str(fill[0]) != "yes"
            or any(isinstance(i, list) and str(i[0]) == "mode" and str(i[1]) != "solid" for i in fill)
        ):
            _reject("missing_fill", "Solid filled zones required. Refill and save the board")
        if (
            k._children(zone, "filled_areas_thickness")
            and str(k._one(zone, "filled_areas_thickness")) != "no"
        ):
            _reject("legacy_fill", "Zone boundary thickness is unsupported")
        saved = k._children(zone, "filled_polygon")
        if len(saved) != 1 or k._layers(saved[0]) != [layer]:
            _reject("missing_fill", "Need one connected saved filled_polygon on each reference layer")
        try:
            plane = k.shapes.filled_polygon(k._points(saved[0]))
        except ValueError as exc:
            _reject("ambiguous_fill", str(exc))
        polygons = k._children(zone, "polygon")
        if not polygons:
            raise ValueError("Missing design polygon")
        design = Polygon(k._points(polygons[0]), [k._points(p) for p in polygons[1:]])
        if not design.is_valid or design.is_empty or plane.geom_type != "Polygon":
            _reject("ambiguous_outline", "Invalid design or ambiguous plane")
        if not edge.covers(design) or not edge.covers(plane):
            _reject("board_cutout", "Reference geometry extends beyond the board")
        # A native fill rounds the four exterior corners. Admit only those tiny
        # removals, not arbitrary slots, missing slivers or expanded copper.
        outer = Polygon(design.exterior)
        actual = Polygon(plane.exterior)
        if not outer.buffer(TOL).covers(actual):
            _reject("fill_mismatch", "Saved reference extends past the intended boundary")
        mt = k._number(k._one(zone, "min_thickness"))
        if not 0 < mt <= 1:
            _reject("fill_mismatch", "Unsupported zone minimum thickness")
        corners = union_all(
            [Point(pt).buffer(mt * 0.55) for pt in outer.minimum_rotated_rectangle.exterior.coords]
        )
        lost = outer.difference(actual).difference(corners)
        if lost.area > 1e-8:
            _reject(
                "fill_mismatch",
                "Refill zones. Saved exterior and design differ",
                lost.representative_point().coords[0],
            )
        result[layer] = (zone, design, plane)
    if set(result) != set(names):
        _reject("no_reference", f"Need saved reference copper on {names}")
    return result


def _outer(root, spec):
    plating = spec.plating_um if isinstance(spec, ViaBoard) and spec.plating_um else 0.0
    model = k._Board(root, plating_um=plating)
    outer = [root[0]]
    for item in root[1:]:
        tag = str(item[0])
        if tag == "zone":
            continue
        if tag in {"arc", "module", "track"}:
            _reject("unsupported_route", "Arcs and legacy route objects require a different model")
        if tag == "segment" and k._layers(item) not in [["F.Cu"], ["B.Cu"]]:
            _reject("internal_track", "No internal traces are allowed")
        if tag == "via":
            if isinstance(spec, SlotBoard):
                _reject(
                    "via_in_slot_fixture", "Aperture and barrels cannot be combined", k._xy(item, "at")
                )
            if (
                k._layers(item) != TWO
                or any(str(x) not in {"through", "locked"} for x in item[1:] if not isinstance(x, list))
                or (k._children(item, "type") and str(k._one(item, "type")) != "through")
            ):
                _reject("via_span", "Only full-height through barrels are supported", k._xy(item, "at"))
            try:
                k._reject_nonstandard_land(item)
            except ValueError as exc:
                _reject("via_padstack", str(exc), k._xy(item, "at"))
        if tag == "footprint":
            for pad in k._children(item, "pad"):
                if str(pad[2]) != "smd" or any(
                    layer.endswith(".Cu") and layer not in TWO for layer in k._layers(pad)
                ):
                    _reject("unexpected_pad", "Through-hole parts and internal lands are unsupported")
        outer.append(item)
    try:
        model.convert(outer)
    except ValueError as exc:
        _reject("outer_geometry", str(exc))
    if any(item["net"] not in (spec.net, spec.reference_net) for item in model.copper):
        _reject("neighbour_copper", "Other conductor in the fixture")
    return model


def _rect(shape, reason):
    x0, y0, x1, y1 = shape.bounds
    if (
        (x1 - x0) <= TOL
        or (y1 - y0) <= TOL
        or shape.symmetric_difference(box(x0, y0, x1, y1)).area > 1e-7
    ):
        _reject("nonrectangular_plane", reason, shape.centroid.coords[0])
    return x0, y0, x1, y1


def _slot(root, spec, model, stack):
    zone, design, plane = _planes(root, model, ["B.Cu"], spec.reference_net)["B.Cu"]
    if len(design.interiors) > 1:
        _reject("multiple_apertures", "Only a single rectangular aperture is supported")
    if len(design.interiors) != len(plane.interiors) or (
        design.interiors
        and Polygon(design.interiors[0]).symmetric_difference(Polygon(plane.interiors[0])).area > 1e-8
    ):
        _reject("fill_mismatch", "Designed and saved aperture boundaries disagree. Refill and save")
    for item in model.copper:
        if item["net"] == spec.reference_net and (
            item["layer"] != "B.Cu" or not plane.covers(_polygon(item))
        ):
            _reject(
                "neighbour_copper",
                "Reference copper extends outside the modelled plane",
                _polygon(item).centroid.coords[0],
            )
    tracks, (u, v) = _parse_tracks(root, model, [spec.net])
    rows = tracks[0]
    _check_pads(model, [spec.net], tracks, LineString([rows[0]["p"], rows[-1]["q"]]))
    h = rows[0]["h"]

    def project(poly):
        return affine_transform(poly, [u, v, -v, u, 0, -h])

    def point(x, y=0):
        return [round(u * x - v * (h + y), 9), round(v * x + u * (h + y), 9)]

    x0, y0, x1, y1 = _rect(
        project(Polygon(design.exterior)), "Reference must be a rectangle aligned to the trace"
    )
    if not (x0 <= rows[0]["a"] and x1 >= rows[-1]["b"] and y0 < 0 < y1):
        _reject("reference_margin", "Trace extends past the reference plane")
    for row in rows:
        if not Polygon(plane.exterior).covers(LineString([row["p"], row["q"]]).buffer(row["w"] / 2)):
            _reject("reference_margin", "Trace edge extends past the plane", row["p"])
    aperture = None
    mid = (rows[0]["a"] + rows[-1]["b"]) / 2
    offset = 0
    if design.interiors:
        a, b, c, d = _rect(
            project(Polygon(design.interiors[0])),
            "Aperture must be rectangular and aligned to the trace",
        )
        mid = (a + c) / 2
        offset = (b + d) / 2
        aperture = Aperture(
            along_mm=round(c - a, 9), across_mm=round(d - b, 9), offset_mm=round(offset, 9)
        )
    # Merge segmentation with unchanged width before testing distance to steps.
    ranges = []
    for r in rows:
        if not ranges or ranges[-1][2] != r["w"]:
            ranges.append([r["a"], r["b"], r["w"], [r["uuid"]]])
        else:
            ranges[-1][1] = r["b"]
            ranges[-1][3].append(r["uuid"])
    margin = aperture.along_mm / 2 if aperture else 0.0
    location = point(mid)
    matches = [r for r in ranges if r[0] + margin + TOL < mid < r[1] - margin - TOL]
    if not matches:
        _reject("step_at_aperture", "Need one uniform trace extending past both slot ends", location)
    start, end, width, ids = matches[0]
    model_spec = Slot(
        kind="slot",
        width_mm=width,
        height_mm=stack["gaps"][0]["height_mm"],
        negative_mm=round(-y0, 9),
        positive_mm=round(y1, 9),
        aperture=aperture,
    )
    return model_spec, {
        "aperture_corners_mm": [point(x, y) for x, y in ((a, b), (c, b), (c, d), (a, d))]
        if aperture
        else None,
        "trace_centre_mm": location,
        "aperture_centre_mm": point(mid, offset) if aperture else None,
        "along_unit": [u, v],
        "positive_unit": [-v, u],
        "trace_uuids": ids,
        "uniform_start_mm": point(start),
        "uniform_end_mm": point(end),
        "uniform_half_window_mm": round(min(mid - start, end - mid), 9),
        "zone_uuid": _uid(zone),
        "control_anchor": "route_midpoint" if not aperture else "aperture",
        "layers": ["F.Cu", "B.Cu"],
    }


def _via(root, spec, model, stack):
    inner = list(stack["copper_mm"])[1:-1]
    selected = spec.reference_layers
    if selected is None:
        if len(inner) != 2:
            _reject(
                "ambiguous_reference_pair",
                "Select an adjacent inner reference_layers pair; no whole-stack sum is inferred",
            )
        selected = inner
    if (
        selected[0] not in inner
        or inner[inner.index(selected[0]) : inner.index(selected[0]) + 2] != selected
    ):
        _reject("reference_span", "Need adjacent inner reference layers in front-to-back order")
    gap_index = 1 + inner.index(selected[0])
    planes = _planes(root, model, inner, spec.reference_net)
    barrels = []
    records = []
    for i, (item, via) in enumerate(zip(k._children(root, "via"), model.vias, strict=True)):
        xy = via["at_mm"]
        r = via["drill_mm"] / 2 + (spec.plating_um or 0) / 1000
        barrel = Barrel(id=_uid(item) or f"V{i + 1}", x_mm=xy[0], y_mm=xy[1], radius_mm=round(r, 10))
        barrels.append(barrel)
        records.append(
            {
                "id": barrel.id,
                "at_mm": xy,
                "net": via["net"],
                "land_radius_mm": k._number(k._one(item, "size")) / 2,
                "drill_mm": via["drill_mm"],
            }
        )
    sig = [i for i, r in enumerate(records) if r["net"] == spec.net]
    if len(sig) != 1:
        _reject("signal_transition_count", "Select a fixture with exactly one signal via")
    idx = sig[0]
    signal = barrels[idx]
    xy = records[idx]["at_mm"]
    center = Point(xy)
    reference = [v for i, v in enumerate(barrels) if i != idx]
    if not reference:
        _reject("no_return_conductor", "No through conductor ties the two reference layers", xy)
    if len(reference) > 12:
        _reject("via_count", "More than twelve return conductors", xy)
    for i, a in enumerate(records):
        for b in records[:i]:
            if dist(a["at_mm"], b["at_mm"]) <= a["land_radius_mm"] + b["land_radius_mm"]:
                _reject("overlapping_lands", "Distinct circular via lands are required", a["at_mm"])
    arms = {}
    for segment in k._children(root, "segment"):
        if model.nets.resolve(segment) == spec.net:
            layer = k._one(segment, "layer")
            ends = [k._xy(segment, key) for key in ("start", "end")]
            if layer in arms or tuple(xy) not in ends or dist(*ends) <= records[idx]["land_radius_mm"]:
                _reject(
                    "via_arms",
                    "One direct trace per outer layer, centred on the signal hole, is required",
                    xy,
                )
            arms[layer] = _uid(segment)
    if set(arms) != set(TWO):
        _reject("via_arms", "Signal must transition between both outer layers", xy)
    for layer in TWO:
        a, b = [
            union_all(
                [
                    _polygon(item)
                    for item in model.copper
                    if item["layer"] == layer and item["net"] == net
                ]
            )
            for net in (spec.net, spec.reference_net)
        ]
        if a.intersects(b) or a.geom_type != "Polygon":
            _reject("outer_connection", "Shorted or disconnected exterior signal", xy)
    height = stack["gaps"][gap_index]["height_mm"]
    holes = []
    ids = {}
    edge_clearance = []
    for layer, (zone, design, plane) in planes.items():
        _rect(Polygon(design.exterior), "Need rectangular internal reference planes")
        if design.interiors or len(plane.interiors) != 1:
            _reject(
                "plane_topology",
                "Each reference plane must have exactly the signal antipad and no slots",
                xy,
            )
        if not design.equals(planes[inner[0]][1]):
            _reject("plane_topology", "Require matching footprints of the two planes", xy)
        connect = k._field(zone, "connect_pads", optional=True)
        if not connect or str(connect[0]) != "yes":
            _reject("plane_connection", "Require direct ground connections, no thermal spokes", xy)
        clearance = k._number(k._one([zone[0], *connect], "clearance"))
        if clearance <= 0:
            _reject("plane_connection", "Need positive explicit clearance", xy)
        hole = Polygon(plane.interiors[0])
        expected = records[idx]["land_radius_mm"] + clearance
        minor = hole.exterior.distance(center)
        major = max(dist(xy, pt) for pt in hole.exterior.coords)
        if (
            not hole.contains(center)
            or center.distance(hole.centroid) > 0.001
            or abs(minor - expected) > 0.002
            or major > expected * 1.02 + 0.001
        ):
            _reject(
                "antipad_geometry",
                "The saved antipad must match the signal centre, land and clearance. Refill zones",
                xy,
            )
        if holes and hole.symmetric_difference(holes[0]).area > 1e-7:
            _reject("antipad_geometry", "The two saved antipads differ", xy)
        holes.append(hole)
        for i, row in enumerate(records):
            pt = Point(row["at_mm"])
            if i != idx and (
                not plane.covers(pt) or plane.boundary.distance(pt) < row["land_radius_mm"] - TOL
            ):
                _reject(
                    "unbonded_return",
                    "Need a solid copper connection on both internal planes",
                    row["at_mm"],
                )
            edge_clearance.append(plane.exterior.distance(pt) - row["land_radius_mm"])
        ids[layer] = _uid(zone)
    if min(edge_clearance) < height:
        _reject("near_plane_edge", "Outer edge within one dielectric gap of a land", xy)
    equivalent = round(sqrt(holes[0].area / pi), 9)
    return Via(
        kind="via", height_mm=height, signal=signal, returns=reference, antipad_radius_mm=equivalent
    ), {
        "signal_centre_mm": xy,
        "via_records": records,
        "layer_zone_uuids": ids,
        "trace_uuids": arms,
        "drill_basis": spec.drill_basis,
        "plating_um": spec.plating_um,
        "antipad_area_equivalent_radius_mm": equivalent,
        "min_edge_clearance_mm": min(edge_clearance),
        "layers": selected,
        "gap_index": gap_index,
    }


def extract_board(spec: SlotBoard | ViaBoard, base_dir: Path | str):
    raw = (Path(base_dir) / spec.path).read_bytes()
    fingerprint = sha256(raw).hexdigest()
    try:
        (root,) = sexpdata.parse(raw.decode("utf-8-sig"), nil=None, true=None)
    except (
        sexpdata.ExpectClosingBracket,
        sexpdata.ExpectNothing,
        sexpdata.ExpectSExp,
        AttributeError,
        IndexError,
        RecursionError,
        ValueError,
    ) as exc:
        raise ValueError("Invalid KiCad S-expression") from exc
    if not isinstance(root, list) or not root or str(root[0]) != "kicad_pcb":
        raise ValueError("Expected a KiCad board")
    try:
        slot = isinstance(spec, SlotBoard)
        names = TWO
        if not slot:
            try:
                names = k._layer_names(root)
            except ValueError as exc:
                _reject("layer_count", str(exc))
            if len(names) < 4:
                _reject("layer_count", "A via fixture needs at least two internal reference layers")
        stack = _stack(root, names)
        model = _outer(root, spec)
        resolved, info = (_slot if slot else _via)(root, spec, model, stack)
    except UnsupportedBoard as exc:
        exc.board_sha256 = fingerprint
        raise
    except (IndexError, TypeError, OverflowError, GEOSException) as exc:
        raise ValueError(f"Invalid KiCad geometry: {exc}") from exc
    info.update(
        {
            "board_sha256": fingerprint,
            "stackup": stack,
            "net": spec.net,
            "reference_net": spec.reference_net,
            "type": "kicad",
            "warnings": [
                *model.warnings,
                "Saved fills are used. Refill in KiCad and run DRC after edits.",
                *(
                    [
                        "Only the selected gap contributes to this value. Do not sum windows into a full transition model."
                    ]
                    if not slot
                    else []
                ),
            ],
        }
    )
    return resolved, info
