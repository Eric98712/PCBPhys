"""Read a narrow, auditable subset of saved KiCad microstrip coupons."""

from __future__ import annotations

import itertools
from hashlib import sha256
from math import dist, hypot, isfinite
from pathlib import Path

import sexpdata
from shapely import LineString, Point, Polygon, union_all
from shapely.errors import GEOSException

from .. import kicad as k

TOL = 1e-8  # mm, well below the KiCad coordinate quantum


class UnsupportedBoard(ValueError):
    """A valid structure outside this model. Do not silently remove it."""

    def __init__(self, code: str, detail: str, coordinates_mm=None):
        super().__init__(detail)
        self.code, self.detail = code, detail
        self.coordinates_mm = list(coordinates_mm) if coordinates_mm is not None else None


def _hint(root):
    layers = [
        row
        for setup in k._children(root, "setup")
        for item in k._children(setup, "stackup")
        for row in k._children(item, "layer")
    ]
    bulk = [row for row in layers if str(k._one(row, "type")) in {"core", "prepreg"}]
    if len(bulk) > 1 or any(k._children(row, "addsublayer") for row in layers):
        raise UnsupportedBoard("layered_dielectric", "Only one homogeneous dielectric is supported")
    hint = {}
    for row in layers:
        if any(str(value) == "addsublayer" for value in row[2:] if not isinstance(value, list)):
            raise UnsupportedBoard("layered_dielectric", "Dielectric sublayers are unsupported")
        fields = {}
        if row[1] == "F.Cu":
            fields = {"thickness": "thickness_mm"}
        if row in bulk:
            fields = {"thickness": "height_mm", "epsilon_r": "er"}
        for key, dst in fields.items():
            if k._children(row, key):
                hint[dst] = k._number(k._one(row, key))
    return hint


def _parse_tracks(root, converter, nets, *, layer=None):
    tracks = {net: [] for net in nets}
    direction = None
    for segment in k._children(root, "segment"):
        net = converter.nets.resolve(segment)
        if net not in nets:
            continue
        p, q = k._xy(segment, "start"), k._xy(segment, "end")
        if layer is not None and k._copper_layers(segment, converter.layers) != [layer]:
            continue
        if layer is None and k._copper_layers(segment) != ["F.Cu"]:
            raise UnsupportedBoard("not_top_trace", f"{net}: expected F.Cu only", p)
        if direction is None:
            dx, dy = q[0] - p[0], q[1] - p[1]
            length = hypot(dx, dy)
            if length == 0:
                raise ValueError("Zero length segment")
            sign = 1 if dx > 0 or (dx == 0 and dy > 0) else -1
            direction = (sign * dx / length, sign * dy / length)
        x, y = direction
        a, b = (p[0] * x + p[1] * y, q[0] * x + q[1] * y)
        h = p[1] * x - p[0] * y
        if abs(q[1] * x - q[0] * y - h) > TOL or abs(a - b) < TOL:
            raise UnsupportedBoard(
                "bend_or_branch", f"{net}: all traces must be straight and parallel", p
            )
        if a > b:
            a, b, p, q = b, a, q, p
        uid = k._field(segment, "uuid", optional=True) or k._field(segment, "tstamp", optional=True)
        tracks[net].append(
            {
                "a": a,
                "b": b,
                "h": h,
                "p": p,
                "q": q,
                "w": k._number(k._one(segment, "width")),
                "uuid": str(uid[0]) if uid else None,
            }
        )
    for net, rows in tracks.items():
        if not rows:
            raise ValueError(f"Missing signal tracks for {net}")
        rows.sort(key=lambda r: r["a"])
        for u, v in itertools.pairwise(rows):
            if dist(u["q"], v["p"]) > TOL or abs(v["h"] - rows[0]["h"]) > TOL:
                raise UnsupportedBoard(
                    "noncontiguous_path", f"{net}: disconnected, overlapping, or branched tracks", v["p"]
                )
    return list(tracks.values()), direction


def _slice(rows, direction):
    first = rows[0]
    for track in rows[1:]:
        if abs(first[0]["a"] - track[0]["a"]) > TOL or abs(first[-1]["b"] - track[-1]["b"]) > TOL:
            raise UnsupportedBoard("partial_coupling", "Paired lines require common port planes")
    limits = sorted({u[key] for track in rows for u in track for key in ("a", "b")})
    segments, sources = [], []
    positions = [0] * len(rows)
    x, y = direction
    for a, b in itertools.pairwise(limits):
        if b - a < TOL:
            continue
        current = []
        for i, track in enumerate(rows):
            while positions[i] < len(track) - 1 and track[positions[i]]["b"] <= a + TOL:
                positions[i] += 1
            current.append(track[positions[i]])

        def point(t, h):
            return [round(t * x - h * y, 10), round(t * y + h * x, 10)]

        w = current[0]["w"]
        gap = None
        if len(rows) == 2:
            if current[1]["w"] != w:
                raise UnsupportedBoard(
                    "unequal_widths", "Coupled strips require equal widths", point(a, current[0]["h"])
                )
            gap = round(abs(current[0]["h"] - current[1]["h"]) - w, 10)
            if gap <= 0:
                raise ValueError("Coupled strips touch or overlap")
        segments.append({"length_mm": round(b - a, 10), "width_mm": w, "gap_mm": gap})
        sources.append(
            [
                {"start_mm": point(a, r["h"]), "end_mm": point(b, r["h"]), "uuid": r["uuid"]}
                for r in current
            ]
        )
    return segments, sources


def _polygon(item):
    return Polygon(item["outline_mm"], item["holes_mm"])


def _check_pads(model, nets, tracks, corridor, *, layer="F.Cu"):
    counted = set()
    for pad, item in model.pads.items():
        geom = _polygon(item)
        if item["net"] not in nets:
            continue
        if item["layer"] != layer:
            raise UnsupportedBoard("unexpected_pad", f"{pad}: signal pad on other layer")
        row = tracks[nets.index(item["net"])]
        for end, pt, width in [(0, row[0]["p"], row[0]["w"]), (1, row[-1]["q"], row[-1]["w"])]:
            if Point(pt).distance(geom.centroid) < TOL and Point(pt).buffer(
                width / 2 + TOL, quad_segs=32
            ).covers(geom):
                marker = (item["net"], end)
                if marker in counted:
                    raise UnsupportedBoard("duplicate_port", f"{pad}: duplicate port", pt)
                counted.add(marker)
                break
        else:
            raise UnsupportedBoard(
                "nonideal_pad",
                f"{pad}: only endpoint pads within ideal end caps are supported",
                geom.centroid.coords[0],
            )
    for via in model.vias:
        if via["net"] in nets or corridor.distance(Point(via["at_mm"])) <= via["drill_mm"] / 2:
            raise UnsupportedBoard(
                "via_near_trace", "A signal via or a nearby hole needs a 3D model", via["at_mm"]
            )


def _extract(root, nets, reference_net, clearance_mm):
    k._check_layers(root, ["F.Cu", "B.Cu"])
    hint = _hint(root)
    # Only geometry is used. The tiny positive thickness satisfies the shared
    # reader's annulus check. No via conductivity enters this SI calculation.
    model = k._Board(root, plating_um=1e-6)
    for zone in k._children(root, "zone"):
        if k._children(zone, "keepout"):
            if "B.Cu" in k._layers(zone):
                raise UnsupportedBoard(
                    "reference_keepout", "Refill and review reference-plane keepouts before evaluation"
                )
            continue
        if "F.Cu" in k._layers(zone) and model.nets.resolve(zone) in nets:
            raise UnsupportedBoard("signal_zone", "Signal pours require a different cross section")
    if k._children(root, "arc"):
        raise UnsupportedBoard("arc", "Curved traces are not modelled")
    try:
        model.convert(root)
    except ValueError as exc:
        if "Missing KiCad filled_polygon" in str(exc) or "not filled" in str(exc):
            raise UnsupportedBoard("missing_fill", "Refill all copper zones and save the board") from exc
        raise
    tracks, direction = _parse_tracks(root, model, nets)
    segments, slices = _slice(tracks, direction)
    centerlines = union_all([LineString([rows[0]["p"], rows[-1]["q"]]) for rows in tracks]).convex_hull
    padding = max(s["width_mm"] for s in segments) / 2 + clearance_mm
    # Bound the disk from outside when testing clearance.
    corridor = centerlines.buffer(padding * 1.00031, quad_segs=32)
    _check_pads(model, nets, tracks, corridor)
    planes = []
    for item in model.copper:
        if item["layer"] == "F.Cu" and item["net"] in nets:
            continue
        if item["layer"] == "B.Cu" and item["net"] == reference_net:
            # Only an actual saved plane below counts as a reference.
            continue
        p = _polygon(item)
        if p.intersects(corridor):
            xy = p.intersection(corridor).representative_point().coords[0]
            raise UnsupportedBoard(
                "neighbour_copper", f"Other conductor {item['net']} intersects the clearance region", xy
            )
    for zone in k._children(root, "zone"):
        if (
            k._children(zone, "keepout")
            or "B.Cu" not in k._layers(zone)
            or model.nets.resolve(zone) != reference_net
        ):
            continue
        design = k._children(zone, "polygon")
        if not design:
            raise ValueError("Missing KiCad zone design polygon")
        intended = Polygon(k._points(design[0]), [k._points(p) for p in design[1:]])
        if not intended.is_valid:
            raise UnsupportedBoard("ambiguous_outline", "Cannot establish the reference zone outline")
        for fill in k._children(zone, "filled_polygon"):
            if k._copper_layers(fill) == ["B.Cu"]:
                planes.append(k.shapes.filled_polygon(k._points(fill)).intersection(intended))
    if not planes:
        raise UnsupportedBoard("no_reference", "No saved B.Cu fill for the reference net")
    reference = union_all(planes)
    missing = corridor.difference(reference)
    if not missing.is_empty:
        cross = centerlines.difference(reference)
        coord = (missing if cross.is_empty else cross).centroid.coords[0]
        if not missing.covers(Point(coord)):
            coord = missing.representative_point().coords[0]
        raise UnsupportedBoard(
            "reference_gap" if not cross.is_empty else "reference_margin",
            "B.Cu reference plane does not cover the signal corridor and declared clearance",
            coord,
        )
    return {
        "segments": segments,
        "provenance": {
            "type": "kicad",
            "net_names": nets,
            "reference_net": reference_net,
            "clearance_mm": clearance_mm,
            "slices": slices,
            "stackup_hint": hint,
            "warnings": [
                *model.warnings,
                "Port planes are endpoint centres. End caps, mask and local step fringing are excluded.",
            ],
        },
    }


def extract_board(path: Path, *, nets: list[str], reference_net: str, clearance_mm: float) -> dict:
    if not 1 <= len(nets) <= 2 or len({*nets, reference_net}) != len(nets) + 1:
        raise ValueError("Select one or two traces and a distinct ground plane")
    if not isfinite(clearance_mm) or clearance_mm <= 0:
        raise ValueError("Supply a positive physical clearance")
    data = Path(path).read_bytes()
    try:
        (root,) = sexpdata.parse(data.decode("utf-8-sig"), nil=None, true=None)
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
        raise ValueError("Expected a KiCad PCB")
    try:
        result = _extract(root, nets, reference_net, clearance_mm)
    except UnsupportedBoard as exc:
        exc.board_sha256 = sha256(data).hexdigest()
        raise
    except (IndexError, TypeError, OverflowError, GEOSException) as exc:
        raise ValueError(f"Invalid board geometry: {exc}") from exc
    result["provenance"]["board_sha256"] = sha256(data).hexdigest()
    return result
