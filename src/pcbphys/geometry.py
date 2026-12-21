"""Resolve board adapters and join copper geometrically, preserving distinct islands."""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass, field
from hashlib import sha256
from pathlib import Path

import shapely as sh

from .contract import digest
from .schema import Contact, Copper, Job, Probe, Via

EPS_MM = 1e-9


@dataclass
class Sheet:
    copper: dict[str, sh.Geometry] = field(default_factory=dict)
    areas: dict[str, tuple[str, sh.Geometry]] = field(default_factory=dict)
    probes: dict[str, tuple[str, sh.Geometry]] = field(default_factory=dict)
    edges: dict[str, tuple[str, sh.LineString]] = field(default_factory=dict)
    rings: dict[str, tuple[str, sh.LinearRing]] = field(default_factory=dict)
    landing_mm: dict[str, float] = field(default_factory=dict)


@dataclass
class Board:
    job: Job
    sheets: dict[str, Sheet]
    spans: dict[str, list[str]]
    warnings: list[str]
    hashes: dict[str, str]


def _polygon(item: Copper | Probe | Contact) -> sh.Polygon:
    poly = sh.Polygon(item.outline_mm, item.holes_mm)
    if not poly.is_valid or not math.isfinite(poly.area) or poly.area <= 0:
        raise ValueError(f"Invalid polygon on {item.layer}/{item.net}: {sh.is_valid_reason(poly)}")
    return poly


def _deduplicate_kicad(geometry: sh.Geometry) -> tuple[sh.Geometry, int, float]:
    """Reject topology changes while removing coincident CAD union vertices."""
    scale = max(map(abs, geometry.bounds))
    tolerance = min(1e-10, 512 * math.ulp(scale))
    before = sh.get_num_coordinates(geometry)
    clean = sh.remove_repeated_points(geometry, tolerance=tolerance)
    removed = int(before - sh.get_num_coordinates(clean))
    if not removed:
        return geometry, 0, 0.0
    original_parts, clean_parts = sh.get_parts(geometry), sh.get_parts(clean)
    if (
        not clean.is_valid
        or clean.is_empty
        or geometry.geom_type != clean.geom_type
        or len(original_parts) != len(clean_parts)
    ):
        raise ValueError("CAD vertex cleanup would change connectivity")
    for a, b in zip(original_parts, clean_parts):
        if len(a.interiors) != len(b.interiors) or not b.boundary.is_simple:
            raise ValueError("CAD vertex cleanup would change holes or point contacts")
        if (
            abs(a.area - b.area) > min(1e-10 * a.area, tolerance * a.length)
            or abs(a.length - b.length) > 2 * removed * tolerance
            or a.symmetric_difference(b).area > min(1e-10 * a.area, tolerance * a.length)
        ):
            raise ValueError("CAD vertex cleanup would move significant copper")
    return clean, removed, tolerance


def _resolve(job: Job, base_dir: Path) -> tuple[Job, list[str], dict]:
    """Expand the adapter exactly once. Hash both source and resolved task."""
    raw = job.model_dump()
    hashes = {"input_sha256": digest(raw)}
    if not job.kicad:
        return job, [], hashes
    from .kicad import read_kicad

    path = base_dir / job.kicad.path
    source_hash = sha256(path.read_bytes()).hexdigest()
    names = None if job.layers == "from_board" else [x.id for x in job.layers]
    data = read_kicad(path, layers=names, plating_um=job.kicad.plating_um)
    if names is None:
        raw["layers"] = data["stackup"]["layers"]
        data["warnings"].append("Copper thickness and z coordinates from the saved KiCad stackup.")
    elif len(names) > 2:
        data["warnings"].append(
            "Explicit DC layer dimensions are used instead of KiCad thickness values."
        )
    if sha256(path.read_bytes()).hexdigest() != source_hash:
        raise ValueError("Board changed during import")
    hashes["kicad_sha256"] = source_hash
    for point in raw["contacts"] + raw["probes"]:
        if point["pad"] is not None:
            pad = point["pad"]
            if pad not in data["pads"]:
                raise ValueError(f"Unknown KiCad pad {pad!r}")
            point.update(data["pads"][pad])
            point["pad"] = None
    raw.update(
        kicad=None,
        copper=data["copper"],
        vias=[dict(v, model=job.kicad.via_model) for v in data["vias"]],
    )
    return Job.model_validate(raw), list(data["warnings"]), hashes


def _span(via: Via, layer_ids: list[str]) -> list[str]:
    i, j = (layer_ids.index(name) for name in via.layers)
    return layer_ids[i : j + 1] if i < j else layer_ids[j : i + 1][::-1]


def barrel_axis(via: Via):
    """Distance from this point or line to the wall equals the bore half-width."""
    if via.slot_vector_mm is None:
        return sh.Point(via.at_mm)
    x, y = via.at_mm
    u, v = via.slot_vector_mm
    axis = sh.LineString([(x - u / 2, y - v / 2), (x + u / 2, y + v / 2)])
    if not math.isfinite(axis.length) or axis.length <= EPS_MM:
        raise ValueError(f"{via.id}: degenerate slot axis")
    return axis


def _barrels(job: Job, sheets: dict[str, Sheet]) -> dict[str, list[str]]:
    """Punch the *outer* barrel diameter once. Unlanded internal layers are skipped."""
    spans = {}
    cuts = defaultdict(list)
    layer_holes = defaultdict(list)
    positions = [barrel_axis(v) for v in job.vias]
    radii = [v.drill_mm / 2 + v.plating_um * 1e-3 for v in job.vias]
    spans_all = [_span(v, list(sheets)) for v in job.vias]
    trees = {name: (sh.STRtree(list(s.copper.values())), list(s.copper)) for name, s in sheets.items()}
    for i, (via, center, radius, layers) in enumerate(zip(job.vias, positions, radii, spans_all)):
        disk = center.buffer(radius, quad_segs=job.settings.via_sides // 4)
        landed = []
        for name in layers:
            layer_holes[name].append(i)
            sheet = sheets[name]
            tree, nets = trees[name]
            for j in tree.query(center, predicate="dwithin", distance=radius + EPS_MM):
                net = nets[j]
                copper = sheet.copper[net]
                if net != via.net:
                    raise ValueError(f"{via.id}: barrel shorts {via.net!r} to {net!r} on {name}")
                clearance = copper.boundary.distance(center) - radius
                if not copper.contains(center) or clearance <= EPS_MM:
                    raise ValueError(f"{via.id}: partial annular landing on {name} is unsupported")
                landed.append(name)
                sheet.landing_mm[via.id] = float(clearance)
                sheet.rings[via.id] = (net, disk.exterior)
                cuts[name, net].append(disk)
            if name in via.layers and name not in landed:
                raise ValueError(f"{via.id}: missing annular landing on {name}")
        spans[via.id] = landed

    for name, indices in layer_holes.items():
        tree = sh.STRtree([positions[i] for i in indices])
        max_radius = max(radii[i] for i in indices)
        for k, i in enumerate(indices):
            for m in tree.query(
                positions[i], predicate="dwithin", distance=radii[i] + max_radius + EPS_MM
            ):
                j = indices[m]
                if m < k and positions[i].distance(positions[j]) <= radii[i] + radii[j] + EPS_MM:
                    raise ValueError(
                        f"Overlapping via barrels on {name}: {job.vias[i].id}, {job.vias[j].id}"
                    )
    for (name, net), polygons in cuts.items():
        sheet = sheets[name]
        sheet.copper[net] = sheet.copper[net].difference(sh.union_all(polygons))
    return spans


def _locations(job: Job, sheets: dict[str, Sheet], original: dict, warnings: list[str]) -> None:
    footprints = defaultdict(list)
    for p in [*job.contacts, *job.probes]:
        sheet = sheets[p.layer]
        cu = sheet.copper.get(p.net)
        if cu is None:
            raise ValueError(f"{p.id}: no copper for {p.net!r} on {p.layer}")
        if isinstance(p, Contact) and p.edge_mm is not None:
            geom = sh.LineString(p.edge_mm)
            if (
                geom.length <= EPS_MM
                or not geom.is_simple
                or geom.is_closed
                or not (cu.boundary.covers(geom) or cu.boundary.buffer(EPS_MM).covers(geom))
            ):
                raise ValueError(f"{p.id}: edge must be an open, simple path on a copper boundary")
            # Keep even collinear endpoints as constrained mesh vertices.
            cu = sh.snap(cu, sh.MultiPoint(p.edge_mm), EPS_MM)
            if not cu.is_valid:
                raise ValueError(f"{p.id}: invalid copper after splitting boundary")
            sheet.copper[p.net] = cu
            sheet.edges[p.id] = (p.net, geom)
        elif isinstance(p, Probe) and p.at_mm is not None:
            geom = sh.Point(p.at_mm)
            if not cu.covers(geom):
                raise ValueError(f"{p.id}: probe outside copper or in a hole")
            sheet.probes[p.id] = (p.net, geom)
        else:
            geom = _polygon(p)
            # Boolean union of coincident sloping pad/trace edges may move
            # one vertex by a few ulps. Do not clip actual off-board areas.
            plate = original[p.layer][p.net]
            if not plate.covers(geom) and geom.difference(plate).area > EPS_MM * geom.length:
                raise ValueError(f"{p.id}: region extends beyond copper")
            clipped = geom.intersection(cu)
            if not isinstance(clipped, sh.Polygon) or clipped.is_empty or not clipped.is_valid:
                raise ValueError(f"{p.id}: region spans holes/islands or has no usable copper")
            if geom.area - clipped.area > EPS_MM * geom.length:
                warnings.append(f"{p.id}: via hole area removed from contact/probe")
            geom = clipped
            target = sheet.areas if isinstance(p, Contact) else sheet.probes
            target[p.id] = (p.net, geom)
        if isinstance(p, Contact):
            footprints[p.layer].append((p.id, geom))
    for name, pairs in footprints.items():
        tree = sh.STRtree([p[1] for p in pairs])
        for i, (label, geom) in enumerate(pairs):
            for j in tree.query(geom, predicate="intersects"):
                if i > j:
                    raise ValueError(f"Contacts {label!r}, {pairs[j][0]!r} touch or overlap on {name}")


def prepare(job: Job, base_dir: Path | str = ".") -> Board:
    # Revalidate in case callers have mutated nested lists since parsing.
    job = Job.model_validate(job.model_dump())
    imported = job.kicad is not None
    job, warnings, hashes = _resolve(job, Path(base_dir))
    sheets = {layer.id: Sheet() for layer in job.layers}
    parts = defaultdict(list)
    for c in job.copper:
        parts[c.layer, c.net].append(_polygon(c))
    for (name, net), pieces in parts.items():
        union = sh.union_all(pieces)
        if not union.is_valid:
            raise ValueError(f"Invalid copper union on {name}/{net}")
        sheets[name].copper[net] = union
    for layer, sheet in sheets.items():
        nets = list(sheet.copper)
        index = sh.STRtree(list(sheet.copper.values()))
        for i, net in enumerate(nets):
            for j in index.query(sheet.copper[net], predicate="intersects"):
                if i > j:
                    raise ValueError(f"Copper short between {net!r} and {nets[j]!r} on {layer}")
    original = {name: sheet.copper.copy() for name, sheet in sheets.items()}
    spans = _barrels(job, sheets)
    if imported:
        for name, sheet in sheets.items():
            for net, polygon in sheet.copper.items():
                clean, removed, tol = _deduplicate_kicad(polygon)
                if removed:
                    for probe in job.probes:
                        if probe.layer == name and probe.net == net and probe.at_mm:
                            point = sh.Point(probe.at_mm)
                            if polygon.covers(point) != clean.covers(point):
                                raise ValueError("CAD cleanup would change point probe membership")
                    warnings.append(
                        f"{name}/{net}: removed {removed} near-coincident vertices after "
                        f"KiCad polygon overlay (distance threshold {tol:.3g} mm)"
                    )
                    sheet.copper[net] = clean
    if any(v.slot_vector_mm is not None for v in job.vias):
        warnings.append(
            "Axial barrels use equipotential rims and uniform plating around the full perimeter"
        )
    elif any(v.model == "axial" for v in job.vias):
        warnings.append("Via barrels use equipotential circular rims and uniform axial resistance")
    if any(v.model == "shell" for v in job.vias):
        warnings.append(
            "Shell vias resolve angular and axial flow on a thin mid-wall surface, "
            "excluding 3D corner spreading and thickness variation"
        )
    if any(c.mode == "ideal" and c.outline_mm for c in job.contacts):
        warnings.append("Ideal area contacts short the covered copper to a single potential")
    if not -20 <= job.temperature_c <= 120:
        warnings.append("Check the validity of linear resistivity extrapolation at this temperature")
    hashes["geometry_sha256"] = digest(
        {
            "layers": [layer.model_dump(exclude={"material"}) for layer in job.layers],
            "copper": [
                [name, net, sh.to_wkb(sh.normalize(p), hex=True, byte_order=1)]
                for name, nets in original.items()
                for net, p in sorted(nets.items())
            ],
            "vias": [v.model_dump(exclude={"material", "model"}) for v in job.vias],
        }
    )
    hashes["protocol_sha256"] = digest(job.model_dump(exclude={"name", "copper", "kicad"}))
    _locations(job, sheets, original, warnings)
    return Board(job, sheets, spans, warnings, hashes)
