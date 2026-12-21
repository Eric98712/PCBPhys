"""Conforming triangular FEM, a static block Krylov reduction and refinement checks."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import shapely as shp
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from ..mesh import _Budget, _split_edges, _validate, mesh_layer
from ..pdn.cavity import Unsupported, sheet
from ..pdn.network import _terminate
from ..pdn.sweep import sweep
from .schema import PolygonTask, patch


def _refine_rims(area, regions, grid, labels, edge, budget):
    """Resolve current crowding without refining the entire plane to the rim pitch."""
    xy, cells = grid.xy_mm, grid.triangles
    rims = shp.STRtree(shp.get_rings(area)[1:])
    ports = shp.STRtree([region for _, region in regions.values()])
    limit = _Budget(budget)
    # Grade from edge/8 at the void wall towards the original edge length.
    # Both mesh levels scale with edge, so their local resolutions stay distinct.
    for _ in range(3):
        points = shp.points(xy)
        pitch = np.full(len(xy), edge, dtype=float)
        # Include the port and its near field, where the local spreading
        # impedance matters most around a self-impedance minimum.
        for index, target in ((rims, edge / 8), (ports, edge / 2)):
            near, distance = index.query_nearest(
                points, max_distance=4 * (edge - target), return_distance=True, all_matches=False
            )
            pitch[near[0]] = np.minimum(pitch[near[0]], target + distance / 4)
        ends = cells[:, [1, 2, 0]]
        length = np.linalg.norm(xy[cells] - xy[ends], axis=2)
        # A shared edge must have the same decision on both incident triangles.
        split = length > np.minimum(pitch[cells], pitch[ends]) * (1 + 1e-12)
        if not np.any(split):
            break
        xy, cells, labels = _split_edges(xy, cells, labels, split, limit)
    _validate(xy, cells, area)
    return xy, cells, labels


@dataclass(frozen=True)
class Geometry:
    outline: bytes
    patches: tuple[bytes, ...]
    edge: float
    nodes: int
    steps: int

    def mesh(self):
        """Exact polygon and port boundaries, never a bounding-box approximation."""
        area = shp.from_wkb(self.outline)
        regions = {str(j): ("pair", shp.from_wkb(wkb)) for j, wkb in enumerate(self.patches)}
        budget = min(self.nodes, 4_000_000 // (self.steps * len(self.patches)))
        try:
            grid = mesh_layer({"pair": area}, regions, self.edge, max_nodes=budget)
        except ValueError as exc:
            raise Unsupported("mesh_unavailable", str(exc)) from exc
        labels = np.full(len(grid.triangles), -1, dtype=np.int32)
        for key, ids in grid.region_triangles.items():
            if not len(ids) or np.any(labels[ids] != -1):
                raise Unsupported("port_coverage", "Missing or overlapping port triangles")
            labels[ids] = int(key)
        if area.interiors:
            try:
                return _refine_rims(area, regions, grid, labels, self.edge, budget)
            except (ValueError, shp.errors.GEOSException) as exc:
                raise Unsupported("mesh_unavailable", str(exc)) from exc
        return grid.xy_mm, grid.triangles, labels


def _domain(job: PolygonTask, patches: tuple[shp.Polygon, ...]) -> shp.Polygon:
    """One connected sheet with open (zero normal current) outer and inner edges."""
    p = job.plane
    polygon = shp.Polygon(p.outline_mm, p.holes_mm)
    if not polygon.is_valid:
        raise Unsupported("invalid_holes", shp.is_valid_reason(polygon))
    # OGC validity alone permits two rings to meet at an isolated point.
    if not polygon.boundary.is_simple:
        raise Unsupported("invalid_holes", "Holes must be strictly inside and mutually disjoint")
    for i, ring in enumerate(polygon.interiors):
        hole = shp.Polygon(ring)
        for port, region in zip(job.ports, patches, strict=True):
            if hole.intersects(region):
                raise Unsupported("port_hole_overlap", f"Port {port.id} touches or overlaps hole {i}")
    return shp.normalize(shp.remove_repeated_points(polygon))


def geometries(job: PolygonTask):
    p, s = job.plane, job.settings
    h = p.dielectric_mm
    contacts = tuple(patch(port) for port in job.ports)
    try:
        polygon = _domain(job, contacts)
        rect = shp.get_coordinates(polygon.minimum_rotated_rectangle)
        inset = polygon.buffer(-0.5 * h, join_style="mitre")
    except shp.errors.GEOSException as exc:
        raise Unsupported("invalid_geometry", "Could not resolve the plane boundaries") from exc
    spans = np.linalg.norm(np.diff(rect, axis=0), axis=1)
    if (
        min(spans) < 20 * h
        or min(min(port.size_mm) for port in job.ports) < h
        or inset.is_empty
        or not isinstance(inset, shp.Polygon)
        # A thin bridge can vanish between two holes or to the outer edge
        # while the rest of the sheet remains connected.
        or len(inset.interiors) != len(polygon.interiors)
    ):
        raise Unsupported(
            "thin_gap", "Check plane spans, narrow necks and port size relative to the gap"
        )
    z, y = sheet(p, np.array([job.sweep.stop_hz]))
    wave = np.sqrt(abs(z[0] * y[0]))
    if wave * h * 1e-3 > 0.3:
        raise Unsupported("thin_gap", "The gap is electrically too thick")
    if wave * s.max_edge_mm * 1e-3 > 0.35:
        raise Unsupported("wavelength_resolution", "Reduce max_edge_mm or lower the upper frequency")
    if s.max_edge_mm > 2 * min(min(port.size_mm) for port in job.ports):
        raise Unsupported("port_resolution", "Reduce max_edge_mm to resolve the smallest port")
    patches = tuple(region.wkb for region in contacts)
    return tuple(
        Geometry(polygon.wkb, patches, scale * s.max_edge_mm, s.max_nodes, s.steps) for scale in (1, 2)
    )


@dataclass(frozen=True)
class Reduction:
    eigenvalues: np.ndarray
    weights: np.ndarray

    def solve(self, z, y, shunt, area):
        n, p = shunt.shape
        factors = z[:, None] / (1 + (z * y)[:, None] * self.eigenvalues)
        spread = np.einsum("fi,ipq->fpq", factors, self.weights)
        return _terminate(spread.reshape(n, p, p), shunt, y * area)


@dataclass(frozen=True)
class MeshModel:
    area: float
    nodes: int
    cells: int
    residual: float
    low_k2: np.ndarray
    check_modes: int
    full: Reduction
    short: Reduction

    def solve(self, z, y, shunt, check_order):
        value, residual = self.full.solve(z, y, shunt, self.area)
        if not check_order:
            return value, None, residual
        short, err = self.short.solve(z, y, shunt, self.area)
        return value, short, max(err, residual)


def _assemble(xy, cells, labels, ports):
    nodes = len(xy)
    pts = xy[cells]
    edges = pts[:, [1, 2, 0]] - pts[:, [2, 0, 1]]
    cross = edges[:, 0, 0] * edges[:, 1, 1] - edges[:, 0, 1] * edges[:, 1, 0]
    area = 0.5e-6 * cross
    rows, cols = cells.repeat(3, axis=1).ravel(), np.tile(cells, (1, 3)).ravel()

    def matrix(values):
        return coo_matrix((values.ravel(), (rows, cols)), shape=(nodes, nodes)).tocsc()

    k = matrix((edges @ edges.transpose(0, 2, 1)) / (2 * cross[:, None, None]))
    m = matrix(area[:, None, None] * (np.eye(3) + 1) / 12)
    lump = np.asarray(m.sum(axis=1)).ravel()
    b = np.zeros((nodes, ports))
    selected = labels >= 0
    np.add.at(b, (cells[selected], labels[selected, None]), area[selected, None] / 3)
    b /= b.sum(axis=0)
    b -= (lump / lump.sum())[:, None]
    return k, m, lump, b


def _krylov(k, m, lump, load, steps):
    """K-orthonormal basis of K⁺B, K⁺MK⁺B, ... on the M-mean-zero subspace."""
    n, p = load.shape
    lu = splu(k[:-1, :-1])
    abs_k = abs(k)
    basis = np.empty((n, steps * p), order="F")
    area = lump.sum()
    rank = previous = reduced = 0
    error = 0.0
    for step in range(steps):
        if step == steps - 2:
            reduced = rank
        end = rank
        rhs = m @ basis[:, previous:end] if step else load
        for column in rhs.T:
            if rank == n - 1:
                break
            b = column - lump * (column.sum() / area)
            if not step and np.linalg.norm(b) < 1e-13:
                continue
            v = np.append(lu.solve(b[:-1]), 0.0)
            denom = (abs_k @ abs(v) + abs(b)).max()
            error = max(error, float(np.max(abs(k @ v - b)) / max(denom, 1e-300)))
            v -= (lump @ v) / area
            norm = v @ (k @ v)
            if not np.isfinite(norm) or norm <= 0:
                raise ArithmeticError("Nonpositive Poisson energy")
            q = basis[:, :rank]
            for _ in range(2):
                v -= q @ (q.T @ (k @ v))
            v -= (lump @ v) / area
            projected = v @ (k @ v)
            if projected <= norm * 1e-20:
                continue
            basis[:, rank] = v / np.sqrt(projected)
            rank += 1
        if end == rank or rank >= n - 1:
            if step < steps - 2:
                reduced = rank
            break
        previous = end
    if error > 1e-8:
        raise ArithmeticError("Poisson residual exceeds tolerance")
    return basis[:, :rank], reduced, error


@lru_cache(maxsize=8)
def reference_model(geometry: Geometry):
    xy, cells, labels = geometry.mesh()
    k, m, lump, b = _assemble(xy, cells, labels, len(geometry.patches))

    def reduce(q):
        eigenvalues, u = np.linalg.eigh(q.T @ (m @ q))
        if not np.all(np.isfinite(eigenvalues) & (eigenvalues > 0)):
            raise ArithmeticError("Indefinite projected mass")
        g = u.T @ (q.T @ b)
        return Reduction(eigenvalues, g[:, :, None] * g[:, None, :])

    try:
        basis, short, residual = _krylov(k, m, lump, b, geometry.steps)
        full, check = reduce(basis), reduce(basis[:, :short])
    except (RuntimeError, np.linalg.LinAlgError, ArithmeticError) as exc:
        raise Unsupported("fem_numerical", "Could not resolve the finite-element reduction") from exc
    return MeshModel(
        float(lump.sum()), len(xy), len(cells), residual, 1 / full.eigenvalues, short, full, check
    )


class PolygonSweep:
    """Independent convergence indicators accumulated over each adaptive scan."""

    nx = ny = 0  # Interface used by the rectangular frequency scanner, omitted from polygon evidence.

    def __init__(self, job: PolygonTask, model, *, all_pairs=False):
        self.fine, self.coarse = (model(g) for g in geometries(job))
        self.area = self.fine.area
        if self.fine.nodes <= self.coarse.nodes and self.fine.low_k2.size:
            raise Unsupported("mesh_resolution", "The two mesh levels must be distinct")
        if not np.isclose(self.area, self.coarse.area, rtol=1e-9, atol=0.0):
            raise Unsupported("mesh_area", "Coarse and fine mesh areas disagree")
        self.low_k2 = np.concatenate((self.fine.low_k2, self.coarse.low_k2))
        if all_pairs:
            self.observe, self.drive = np.indices((len(job.ports),) * 2).reshape(2, -1)
        else:
            port = {p.id: i for i, p in enumerate(job.ports)}
            self.observe = [port[p.observe] for p in job.probes]
            self.drive = [port[p.drive] for p in job.probes]
        self.changes = np.zeros((2, len(self.drive)))

    def block(self, expansion, z, y, shunt):
        fine, short, r1 = self.fine.solve(z, y, shunt, True)
        coarse, _, r2 = self.coarse.solve(z, y, shunt, False)
        mesh, order = np.abs(fine - coarse), np.abs(fine - short)
        if not np.isfinite(mesh).all() or not np.isfinite(order).all():
            raise ArithmeticError("Invalid refinement data")
        for i, delta in enumerate((mesh, order)):
            self.changes[i] = np.maximum(self.changes[i], delta[:, self.observe, self.drive].max(axis=0))
        return fine, mesh + order, max(r1, r2)

    def refinement(self, job, peak_ohm):
        mesh, order = (self.changes / np.maximum(peak_ohm, 1e-15)).max(axis=1)
        if mesh > job.settings.mesh_rtol:
            raise Unsupported(
                "mesh_convergence",
                f"Mesh change {mesh:.2%} exceeds {job.settings.mesh_rtol:.2%}. Reduce max_edge_mm",
            )
        if order > job.settings.rom_rtol:
            raise Unsupported("order_convergence", "Increase steps or split the frequency band")
        return float(mesh), float(order)

    def run(self, job):
        samples, quality, change = sweep(job, self, self)
        mesh, order = self.refinement(job, np.abs(samples.z).max(axis=0) * 1e-3)
        quality.pop("highest_mode_xy")
        quality.pop("dynamic_modes")
        quality.update(
            mesh_change_relative=float(mesh),
            order_change_relative=float(order),
            spatial_check="empirical_complex_difference",
            spatial_bound_proven=False,
            meshes=[
                {
                    "nodes": m.nodes,
                    "triangles": m.cells,
                    "area_mm2": m.area * 1e6,
                    "reduced_modes": len(m.low_k2),
                    "check_modes": m.check_modes,
                    "poisson_residual": m.residual,
                }
                for m in (self.fine, self.coarse)
            ],
        )
        return samples, quality, change, [None] * len(change)
