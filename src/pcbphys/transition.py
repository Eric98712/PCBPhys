"""Local, geometric via and reference-transfer screening. No lumped discontinuity fit."""

from __future__ import annotations

from hashlib import sha256
from math import dist, sqrt
from pathlib import Path
from typing import Annotated, Literal, Self

from pydantic import Field, TypeAdapter, model_validator
from scipy.constants import c
from shapely import LineString, Point
from shapely.errors import GEOSException

from . import kicad as k
from .contract import digest
from .schema import Name, Positive, Spec
from .schema import Point as XY
from .si.board import TOL, UnsupportedBoard, _polygon
from .si.multilayer import _plane_fills
from .stackup import StackError, parse_root, parse_stackup


class Source(Spec):
    path: Name
    net: Name
    reference_net: Name
    probe_offset_mm: float = Field(
        gt=0,
        le=100,
        description="Distance along each arm to test the reference under a trace-width disk",
    )

    @model_validator(mode="after")
    def distinct(self) -> Self:
        if self.net == self.reference_net:
            raise ValueError("Signal and return nets must differ")
        return self


class TransitionTask(Spec):
    format: Literal["pcbphys.transition/1"]
    name: Name
    kicad: Source


class Stub(Spec):
    face: Literal["F.Cu", "B.Cu"]
    tap: Name
    centre_span_mm: Positive
    to_outer_face_mm: Positive
    quarter_wave_cases_ghz: XY | None = Field(
        description="Slow and fast uniform-er scenarios, not bounds on a physical resonance"
    )


class Probe(Spec):
    signal_layer: Name
    reference_layer: Name
    at_mm: XY
    nets: list[Name]
    width_mm: Positive


class Return(Spec):
    id: Name
    at_mm: XY
    distance_mm: Positive


class Marker(Spec):
    id: Name
    at_mm: XY
    layers: list[Name]
    reference_probes: list[Probe]
    stubs: list[Stub]
    direct_returns: list[Return]
    reasons: list[Name]


class Metrics(Spec):
    count: int = Field(gt=0)
    stub_count: int = Field(ge=0)
    longest_stub_mm: float = Field(ge=0)
    max_nearest_return_mm: Positive


SCOPE = "local_through_via_geometry"
Hash = Annotated[str, Field(pattern=r"^[0-9a-f]{64}$")]


class Provenance(Spec):
    input_sha256: Hash
    board_sha256: Hash
    code_sha256: Hash


class Result(Spec):
    format: Literal["pcbphys.transition.result/1"]
    name: Name
    scope: Literal["local_through_via_geometry"]
    hardware_validation: Literal["not_established"]
    markers: list[Marker]
    warnings: list[str]
    specification: TransitionTask
    provenance: Provenance
    result_sha256: Hash


class Accepted(Spec):
    passed: Literal[True]
    reasons: list[Name] = Field(max_length=0)
    coordinates_mm: None
    detail: None


class Rejected(Spec):
    passed: Literal[False]
    reasons: list[Name] = Field(min_length=1)
    coordinates_mm: XY | None
    detail: str


class Success(Result):
    status: Literal["ok"]
    stackup: dict
    markers: list[Marker] = Field(min_length=1)
    metrics: Metrics
    quality: Accepted


class Refusal(Result):
    status: Literal["abstain"]
    stackup: dict | None
    metrics: None
    quality: Rejected


RESULT = TypeAdapter(Success | Refusal)
WARNINGS = [
    "Reference metal is sampled only under each arm, not along the complete route.",
    "Direct returns are same-net through conductors touching all sampled plane regions. Distance is centre to centre, not a pass threshold.",
    "Stub length runs from the tap midplane to the outer copper face. Quarter-wave cases use uniform extreme gap permittivities; no pad, end or loading corrections.",
    "No backdrill, capacitor path, launch impedance, resonance prediction or via S-parameters.",
]


def _stubs(stack, lo, hi):
    layers = stack["layers"]
    stubs = []
    for tap, outer in ((lo, 0), (hi, len(layers) - 1)):
        if tap == outer:
            continue
        span = round(abs(layers[tap]["z_mm"] - layers[outer]["z_mm"]), 12)
        length = round(span + layers[outer]["thickness_um"] / 2000, 12)
        es = [p["er"] for gap in stack["gaps"][min(tap, outer) : max(tap, outer)] for p in gap["plies"]]
        scenarios = (
            None if None in es else [c * 1e-6 / (4 * length * sqrt(er)) for er in (max(es), min(es))]
        )
        stubs.append(
            Stub(
                face=layers[outer]["id"],
                tap=layers[tap]["id"],
                centre_span_mm=span,
                to_outer_face_mm=length,
                quarter_wave_cases_ghz=scenarios,
            )
        )
    return stubs


def _via_id(item, i):
    v = k._field(item, "uuid", optional=True) or k._field(item, "tstamp", optional=True)
    return str(v[0]) if v else f"V{i}"


def _collect(root, stack, spec):
    names = [layer["id"] for layer in stack["layers"]]
    model = k._Board(root, 0.0, layers=names)
    try:
        model.convert(root)
    except ValueError as exc:
        raise UnsupportedBoard("unsupported_conductor", str(exc)) from exc
    if not model.edges:
        raise UnsupportedBoard("missing_outline", "A closed Edge.Cuts is required")
    if any(v["id"].startswith("PTH:") and v["net"] == spec.net for v in model.vias):
        raise UnsupportedBoard("signal_pad_hole", "A plated component pin is not a bare signal via")
    vias = []
    for i, item in enumerate(k._children(root, "via"), 1):
        vias.append(
            (
                _via_id(item, i),
                model.nets.resolve(item),
                k._xy(item, "at"),
                k._number(k._one(item, "size")) / 2,
            )
        )
    signal = [v for v in vias if v[1] == spec.net]
    if not signal:
        raise UnsupportedBoard("no_signal_via", "No full-height signal via on the selected net")
    if len({v[0] for v in vias}) != len(vias):
        raise ValueError("Duplicate via identity")
    segments = []
    for s in k._children(root, "segment"):
        layer = k._one(s, "layer")
        segments.append(
            (
                model.nets.resolve(s),
                names.index(layer),
                k._xy(s, "start"),
                k._xy(s, "end"),
                k._number(k._one(s, "width")),
            )
        )
    by_layer = {}
    for zone in k._children(root, "zone"):
        if k._children(zone, "keepout"):
            continue
        for layer in k._layers(zone, names):
            if layer in names:
                by_layer.setdefault(layer, set()).add(model.nets.resolve(zone))
    planes = {}
    for layer, nets in by_layer.items():
        for net in sorted(nets):
            plane = _plane_fills(root, model, layer, net)
            planes[layer, net] = list(plane.geoms) if plane.geom_type == "MultiPolygon" else [plane]
    if any(net == spec.net for _, net in planes):
        raise UnsupportedBoard("signal_zone", "A signal pour may change the tap topology")
    markers = []
    pths = [v for v in model.vias if v["id"].startswith("PTH:")]
    for ident, _, xy, radius in signal:
        point = Point(xy)
        row = Marker(
            id=ident,
            at_mm=list(xy),
            layers=[],
            reference_probes=[],
            stubs=[],
            direct_returns=[],
            reasons=[],
        )
        markers.append(row)

        def flag(code, row=row):
            if code not in row.reasons:
                row.reasons.append(code)

        if any(vid != ident and dist(pos, xy) <= radius + r for vid, _, pos, r in vias):
            flag("overlapping_lands")
        if any(dist(p["at_mm"], xy) <= radius + model.land_radius[p["id"]] for p in pths):
            flag("overlapping_holes")
        if any(_polygon(pad).distance(point) <= radius for pad in model.pads.values()):
            flag("pad_on_land")
        if any(
            _polygon(item).distance(point) <= radius - TOL and item["net"] != spec.net
            for item in model.copper
        ):
            flag("foreign_copper_on_land")
        arms = []
        for net, idx, start, stop, width in segments:
            if net != spec.net or LineString([start, stop]).distance(point) > radius + width / 2 + TOL:
                continue
            if min(dist(xy, start), dist(xy, stop)) > TOL:
                flag("off_centre_contact")
                continue
            end = stop if dist(xy, start) <= TOL else start
            arms.append((idx, end, width))
        arms.sort()
        row.layers = [names[j] for j in sorted({a[0] for a in arms})]
        if len(arms) != 2 or len(row.layers) != 2:
            flag("ambiguous_arms")
        if row.reasons:
            continue
        row.stubs = _stubs(stack, arms[0][0], arms[1][0])
        required = []
        for idx, end, width in arms:
            distance = dist(xy, end)
            if not radius + width / 2 < spec.probe_offset_mm < distance - width / 2:
                flag("probe_outside_arm")
                continue
            pos = [x + (v - x) * spec.probe_offset_mm / distance for x, v in zip(xy, end, strict=True)]
            centre = Point(pos)
            for ref in [j for j in (idx - 1, idx + 1) if 0 <= j < len(names)]:
                candidates = [
                    (net, part)
                    for (layer, net), parts in planes.items()
                    if layer == names[ref]
                    for part in parts
                    if part.contains(centre) and part.boundary.distance(centre) > width / 2
                ]
                nets = sorted({net for net, _ in candidates})
                row.reference_probes.append(
                    Probe(
                        signal_layer=names[idx],
                        reference_layer=names[ref],
                        at_mm=pos,
                        nets=nets,
                        width_mm=width,
                    )
                )
                if not candidates:
                    flag("reference_unresolved")
                elif len(candidates) != 1 or nets != [spec.reference_net]:
                    flag("reference_net_change")
                elif any(
                    item["layer"] == names[ref]
                    and item["net"] != spec.reference_net
                    and _polygon(item).distance(centre) <= width / 2
                    for item in model.copper
                ):
                    flag("reference_obstructed")
                else:
                    required.append(candidates[0][1])
        if row.reasons:
            continue
        for vid, net, pos, r in vias:
            if net != spec.reference_net:
                continue
            loc = Point(pos)
            if all(p.contains(loc) and p.boundary.distance(loc) > r for p in required) and not any(
                item["net"] != net and _polygon(item).distance(loc) <= r for item in model.copper
            ):
                row.direct_returns.append(Return(id=vid, at_mm=list(pos), distance_mm=dist(xy, pos)))
        row.direct_returns.sort(key=lambda x: (x.distance_mm, x.id))
        if not row.direct_returns:
            flag("no_direct_return")
    return markers, model.warnings


def screen(task, *, base_dir="."):
    """Evaluate one JSON-compatible transition task. Refused rows retain partial local geometry."""
    from .si.analysis import si_code_hash

    task = TransitionTask.model_validate(task)
    raw = (Path(base_dir) / task.kicad.path).read_bytes()
    root = parse_root(raw)
    stack = None
    metrics = None
    markers = []
    reasons = []
    location = None
    warnings = []
    detail = None
    try:
        stack = parse_stackup(root)
        markers, warnings = _collect(root, stack, task.kicad)
        reasons = list(dict.fromkeys(reason for m in markers for reason in m.reasons))
        if reasons:
            location = next(m.at_mm for m in markers if m.reasons)
            detail = (
                "Inspect individual via markers. No common-reference result for the complete selection."
            )
        else:
            lengths = [s.to_outer_face_mm for m in markers for s in m.stubs]
            metrics = Metrics(
                count=len(markers),
                stub_count=len(lengths),
                longest_stub_mm=max(lengths, default=0.0),
                max_nearest_return_mm=max(m.direct_returns[0].distance_mm for m in markers),
            ).model_dump()
    except (UnsupportedBoard, StackError) as exc:
        reasons = [exc.code]
        location = getattr(exc, "coordinates_mm", None)
        detail = str(exc)
    except (TypeError, IndexError, OverflowError, GEOSException) as exc:
        raise ValueError("Malformed KiCad signal transition") from exc
    payload = {
        "format": "pcbphys.transition.result/1",
        "name": task.name,
        "scope": SCOPE,
        "status": "abstain" if reasons else "ok",
        "hardware_validation": "not_established",
        "quality": {
            "passed": not reasons,
            "reasons": reasons,
            "coordinates_mm": location,
            "detail": detail,
        },
        "markers": [m.model_dump() for m in markers],
        "metrics": metrics,
        "stackup": stack,
        "warnings": [*(stack or {}).get("warnings", []), *warnings, *WARNINGS],
        "specification": task.model_dump(),
        "provenance": {
            "input_sha256": digest(task.model_dump()),
            "board_sha256": sha256(raw).hexdigest(),
            "code_sha256": si_code_hash(),
        },
    }
    result = {**payload, "result_sha256": digest(payload)}
    RESULT.validate_python(result)
    return result
