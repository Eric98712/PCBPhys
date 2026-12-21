"""Conforming, region-aware triangular meshes of planar copper in millimetres."""

from __future__ import annotations

import math
from dataclasses import dataclass
from numbers import Integral, Real

import numpy as np
import shapely as shp
from shapely.errors import GEOSException


@dataclass(frozen=True)
class LayerMesh:
    """Indices are zero based. Triangles are counterclockwise in the xy plane."""

    xy_mm: np.ndarray
    triangles: np.ndarray
    triangle_nets: np.ndarray
    region_triangles: dict[str, np.ndarray]
    # Minimum admission budget including intermediate guards, not just the
    # final number of nodes. Rechecked when a layer mesh is reused.
    required_nodes: int = 0


class MeshBudgetExceeded(ValueError):
    """A resource bound, distinct from invalid geometry or a failed physical check."""

    code = "mesh_budget_exceeded"

    def __init__(self, message, *, sheet_nodes=None):
        super().__init__(message)
        self.sheet_nodes = sheet_nodes


def nested_node_count(mesh, levels):
    """Exact vertex count after splitting every edge into 2**(levels-1) parts."""
    n = len(mesh.xy_mm)
    parts = 2 ** (levels - 1)
    if parts == 1:
        return n
    tri = mesh.triangles
    other = tri[:, [1, 2, 0]]
    edges = len(np.unique(np.minimum(tri, other) * np.int64(n) + np.maximum(tri, other)))
    return n + (parts - 1) * edges + (parts - 1) * (parts - 2) // 2 * len(tri)


def nested_budget(meshes, settings):
    """Reserve all requested verification levels before solving. Only planar sheets count here."""
    planned = {key: nested_node_count(m, settings.levels) for key, m in meshes.items()}
    total = sum(planned.values())
    if total > settings.max_nodes:
        raise MeshBudgetExceeded(
            f"Nested mesh exceeds max_nodes={settings.max_nodes}. The current starting mesh "
            f"requires {total} sheet nodes at level {settings.levels}, before any local refinement "
            "or via wall interiors. Review max_edge_mm or the node budget.",
            sheet_nodes=planned,
        )
    return settings.max_nodes - total


class _BadMesh(ValueError):
    """Numerically suspect overlay or triangulation, eligible for retry."""


def _parts(geometry: shp.Geometry, label: str) -> list[shp.Polygon]:
    if not isinstance(geometry, (shp.Polygon, shp.MultiPolygon)) or geometry.is_empty:
        raise ValueError(f"{label} must be a nonempty Polygon or MultiPolygon")
    if (
        shp.get_coordinate_dimension(geometry) != 2
        or not np.isfinite(shp.get_coordinates(geometry)).all()
    ):
        raise ValueError(f"{label} needs finite 2D coordinates in mm")
    if not geometry.is_valid or not (0 < geometry.area < math.inf):
        raise ValueError(f"Invalid {label}: {shp.is_valid_reason(geometry)}")
    # Canonicalize ring starts, directions and multipolygon order. Only *exact*
    # duplicate vertices are removed. Distinct islands never share a node map.
    return list(shp.get_parts(shp.normalize(shp.remove_repeated_points(geometry))))


def _islands(copper, regions):
    if any(not isinstance(key, str) for key in (*copper, *regions)):
        raise ValueError("Net and region names must be strings")
    polygons = []
    nets = []
    for net in sorted(copper):
        for poly in _parts(copper[net], f"copper on net {net!r}"):
            if not poly.boundary.is_simple:
                raise ValueError(f"Ambiguous copper point contact on net {net!r}")
            polygons.append(poly)
            nets.append(net)

    tree = shp.STRtree(polygons)
    for i, poly in enumerate(polygons):
        for j in tree.query(poly, predicate="intersects"):
            if j >= i:
                continue
            if nets[i] == nets[j]:
                raise ValueError(f"Ambiguous point contact between islands on net {nets[i]!r}")
            raise ValueError(f"Copper short between nets {nets[i]!r} and {nets[j]!r} (overlap or touch)")

    contacts = [[] for _ in polygons]
    for name in sorted(regions):
        net, region = regions[name]
        if net not in copper:
            raise ValueError(f"Region {name!r} refers to unknown copper net {net!r}")
        for part in _parts(region, f"region {name!r}"):
            owners = tree.query(part.representative_point(), predicate="within")
            if len(owners) != 1 or nets[owners[0]] != net:
                raise ValueError(f"Region {name!r} lies outside copper on net {net!r}")
            owner = owners[0]
            plate = polygons[owner]
            # An already-clipped point on a slanted edge can miss it by an ulp.
            # Permit only an area consistent with that evaluation error.
            scale = max(map(abs, plate.bounds))
            if not plate.covers(part) and part.difference(plate).area > (
                64 * math.ulp(scale) * part.length
            ):
                raise ValueError(f"Region {name!r} extends outside copper on net {net!r}")
            contacts[owner].append((name, part))
    return zip(nets, polygons, contacts)


@dataclass
class _Budget:
    limit: int
    consumed: int = 0
    required: int = 0

    def check(self, n: float) -> None:
        if n > self.limit - self.consumed:
            raise MeshBudgetExceeded("Mesh exceeds max_nodes. Increase max_edge_mm or the node budget")
        self.required = max(self.required, self.consumed + math.ceil(n))


def _strip_cuts(points, axis, step, limit):
    """Choose nearly regular cuts while avoiding vertices and tiny slivers."""
    levels = np.unique(points[:, axis])
    span = levels[-1] - levels[0]
    limit.check(span / step)
    intervals = math.ceil(span / step)
    centers = np.linspace(levels[0], levels[-1], intervals + 1)[1:-1]
    width = span / intervals
    # Keep regular spacing unless it would put a cut close to an overlay
    # vertex, e.g. the side of a contact or the corner of an antipad.
    best = centers.copy()
    score = np.full_like(centers, -np.inf)
    for offset in (0, -0.04, 0.04, -0.08, 0.08, -0.12, 0.12, -0.16, 0.16):
        trial = centers + width * offset
        idx = np.searchsorted(levels, trial).clip(1, len(levels) - 1)
        room = np.minimum(trial - levels[idx - 1], levels[idx] - trial)
        merit = np.minimum(room, width * 0.15) / (1 + abs(offset))
        use = merit > score
        best[use], score[use] = trial[use], merit[use]
    # Repeated features can coincide with every candidate (e.g. an array of
    # pads on a regular pitch). Use the widest available local gap instead.
    for i in np.flatnonzero(score <= width * 1e-7):
        lo, hi = centers[i] - 0.16 * width, centers[i] + 0.16 * width
        local = levels[np.searchsorted(levels, lo) : np.searchsorted(levels, hi)]
        edges = np.r_[lo, local, hi]
        j = np.argmax(np.diff(edges))
        best[i] = (edges[j] + edges[j + 1]) * 0.5
    return best


def _cut(overlay, plate, axis, pitch, limit):
    points = shp.get_coordinates(overlay)
    cuts = _strip_cuts(points, axis, pitch, limit)
    if not len(cuts):
        return overlay
    ab = np.empty((len(cuts), 2, 2))
    ab[:, :, axis] = cuts[:, None]
    low, high = np.min(points[:, 1 - axis]), np.max(points[:, 1 - axis])
    ab[:, :, 1 - axis] = (low - pitch, high + pitch)
    lines = shp.get_parts(shp.union_all([overlay, shp.multilinestrings(ab)]))
    # Discard outside portions *before* densification or cross-cutting. A thin
    # diagonal trace can have a bounding box millions of times its area.
    counts = shp.get_num_coordinates(lines)
    coords = shp.get_coordinates(lines)
    start = counts.cumsum() - counts
    a, b = coords[start], coords[start + counts - 1]
    on_cut = (counts == 2) & (a[:, axis] == b[:, axis]) & np.isin(a[:, axis], cuts)
    mids = (a[on_cut] + b[on_cut]) * 0.5
    keep = ~on_cut
    keep[on_cut] = shp.contains_xy(plate, mids[:, 0], mids[:, 1])
    return shp.multilinestrings(lines[keep])


def _faces(plate, contacts, edge, limit, grid):
    """Node all constraints before densifying, so shared sides are bit-identical."""
    boundaries = [plate.boundary, *(part.boundary for _, part in contacts)]
    overlay = shp.union_all(boundaries, grid_size=grid)
    axis = int(np.argmax(np.ptp(shp.get_coordinates(overlay), axis=0)))
    step = edge / math.sqrt(2)
    overlay = _cut(overlay, plate, axis, step, limit)
    # GEOS may stop improving very long chains of collinear vertices before
    # all long diagonals have been flipped. Bound strip length as well.
    overlay = _cut(overlay, plate, 1 - axis, 32 * step, limit)
    lines = shp.get_parts(overlay)
    # A planar triangulation on N vertices has fewer than 3N distinct edges.
    # Bound allocations before GEOS can generate a very dense subdivision.
    limit.check(shp.length(lines).sum() / step / 3)
    limit.check((shp.get_num_coordinates(lines).sum() - len(lines)) / 3)
    cells = shp.get_parts(shp.polygonize(shp.segmentize(lines, step * (1 + 1e-12))))
    interior = shp.point_on_surface(cells)
    keep = shp.contains(plate, interior)
    if not np.any(keep):
        raise _BadMesh("No positive-area copper faces after overlay")
    return cells[keep], interior[keep]


def _refine(xy, triangles, owners, edge, limit):
    """Bisect long edges globally, using the same midpoint on both sides."""
    for _ in range(16):
        ends = triangles[:, [1, 2, 0]]
        delta = xy[triangles] - xy[ends]
        split = np.hypot(delta[..., 0], delta[..., 1]) > edge * (1 + 1e-12)
        if not np.any(split):
            return xy, triangles, owners
        xy, triangles, owners = _split_edges(xy, triangles, owners, split, limit)
    raise _BadMesh("Edge refinement stalled. Check feature sizes and coordinate precision")


def _split_edges(xy, triangles, owners, split, limit):
    """Conforming midpoint templates. The caller marks both sides of every shared edge."""
    ends = triangles[:, [1, 2, 0]]
    pairs = np.column_stack((triangles[split], ends[split]))
    pairs.sort(axis=1)
    pairs, ids = np.unique(pairs, axis=0, return_inverse=True)
    limit.check(len(xy) + len(pairs))
    mid = np.full_like(triangles, -1)
    mid[split] = len(xy) + ids.ravel()
    xy = np.vstack((xy, xy[pairs].mean(axis=1)))

    # Rotate each parent to put a single split at AB, two at AB and BC.
    count = split.sum(axis=1)
    rotation = np.where(count == 2, (~split).argmax(axis=1) + 1, split.argmax(axis=1))
    columns = (np.arange(3) + rotation[:, None]) % 3
    a, b, c = np.take_along_axis(triangles, columns, axis=1).T
    ab, bc, ca = np.take_along_axis(mid, columns, axis=1).T
    chunks = [triangles[count == 0]]
    labels = [owners[count == 0]]
    for n, children in (
        (1, ((a, ab, c), (ab, b, c))),
        (2, ((a, ab, c), (ab, b, bc), (ab, bc, c))),
        (3, ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))),
    ):
        mask = count == n
        for child in children:
            chunks.append(np.column_stack([v[mask] for v in child]))
            labels.append(owners[mask])
    return xy, np.vstack(chunks), np.concatenate(labels)


def _validate(xy, triangles, plate):
    """Check orientation, conditioning, exposed edges, area and Euler characteristic."""
    a, b, c = xy[triangles].transpose(1, 0, 2)
    u, v = b - a, c - a
    cross = u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]
    longest2 = np.maximum.reduce([np.sum(w * w, axis=1) for w in (u, v, b - c)])
    if not np.isfinite(cross).all() or np.any(abs(cross) <= 1e-8 * longest2):
        raise _BadMesh("Degenerate or poorly conditioned triangles. Check near-coincident boundaries")
    neg = cross < 0
    triangles[neg] = triangles[neg, ::-1]
    areas = abs(cross) * 0.5
    if not math.isclose(areas.sum(), plate.area, rel_tol=1e-9):
        raise _BadMesh("Triangle area does not match copper area")

    n = len(xy)
    ends = triangles[:, [1, 2, 0]]
    codes = np.minimum(triangles, ends) * n + np.maximum(triangles, ends)
    codes, counts = np.unique(codes, return_counts=True)
    if counts.max() > 2 or n - len(codes) + len(triangles) != 1 - len(plate.interiors):
        raise _BadMesh("Invalid mesh topology. Check for point contacts or vanishing gaps")
    exterior = codes[counts == 1]
    lengths = np.linalg.norm(xy[exterior // n] - xy[exterior % n], axis=1)
    if not math.isclose(lengths.sum(), plate.length, rel_tol=1e-9):
        raise _BadMesh("Unmatched triangle edges or lost copper boundaries")
    return areas


def _mesh_island(plate, contacts, edge, limit, grid):
    faces, interior = _faces(plate, contacts, edge, limit, grid)
    parts, owners = shp.get_parts(shp.constrained_delaunay_triangles(faces), return_index=True)
    if not len(parts) or not np.all(shp.get_num_coordinates(parts) == 4):
        raise _BadMesh("Constrained triangulation failed")
    coords = shp.get_coordinates(parts).reshape(-1, 4, 2)[:, :3]
    xy, indices = np.unique(coords.reshape(-1, 2), axis=0, return_inverse=True)
    limit.check(len(xy))
    xy, triangles, owners = _refine(xy, indices.reshape(-1, 3), owners, edge, limit)
    areas = _validate(xy, triangles, plate)

    # Classify whole faces. An overlapping contact can own the same triangle
    # as another contact. Both integrate the identical piecewise-linear field.
    grouped = []
    if contacts:
        face_idx, part_idx = shp.STRtree([p for _, p in contacts]).query(interior, predicate="within")
        for i, (name, part) in enumerate(contacts):
            selected = np.flatnonzero(np.isin(owners, face_idx[part_idx == i]))
            if not math.isclose(areas[selected].sum(), part.area, rel_tol=1e-9):
                raise _BadMesh(f"Region {name!r} lost area in overlay. Check its boundary")
            grouped.append((name, selected))
    return xy, triangles, grouped


def mesh_layer(
    copper: dict[str, shp.Geometry],
    regions: dict[str, tuple[str, shp.Geometry]],
    max_edge_mm: float,
    *,
    max_nodes: int = 250_000,
) -> LayerMesh:
    """Mesh one drilled copper layer and named, pre-clipped contact regions.

    Copper is unioned per net by the caller. Overlapping regions are supported.
    A node never belongs to more than one physical copper island. Raises
    ValueError on shorts, ambiguous touches, invalid geometry or a failed mesh.
    """
    if (
        isinstance(max_edge_mm, bool)
        or not isinstance(max_edge_mm, Real)
        or not 0 < max_edge_mm < math.inf
    ):
        raise ValueError("max_edge_mm must be a finite positive number")
    if isinstance(max_nodes, bool) or not isinstance(max_nodes, Integral) or max_nodes < 1:
        raise ValueError("max_nodes must be a positive integer")
    edge = float(max_edge_mm)
    points, cells, labels = [], [], []
    groups = {name: [] for name in regions}
    n, m = 0, 0
    limit = _Budget(int(max_nodes))
    try:
        for net, plate, contacts in _islands(copper, regions):
            limit.consumed = n
            limit.check(max(3, plate.area / edge / edge))
            # Two coincident edges clipped separately may differ by an ulp.
            # A vertex can lie on a rounding-cell boundary, so try more than
            # one grid. Only the overlay on this island may be snap-rounded.
            ulp = math.ulp(max(map(abs, plate.bounds)))
            for scale in (0, 32, 128, 512):
                try:
                    xy, triangles, selected = _mesh_island(plate, contacts, edge, limit, scale * ulp)
                    break
                except (_BadMesh, GEOSException):
                    if scale == 512:
                        raise
            points.append(xy)
            cells.append(triangles + n)
            labels.append(np.repeat(net, len(triangles)))
            for name, ids in selected:
                groups[name].append(ids + m)
            n += len(xy)
            m += len(triangles)
    except GEOSException as exc:
        raise ValueError(f"Failed copper topology or triangulation: {exc}") from exc
    return LayerMesh(
        np.vstack(points) if points else np.empty((0, 2)),
        np.vstack(cells) if cells else np.empty((0, 3), dtype=np.intp),
        np.concatenate(labels) if labels else np.empty(0, dtype=str),
        {name: np.sort(np.concatenate(groups[name])) for name in sorted(groups)},
        limit.required,
    )
