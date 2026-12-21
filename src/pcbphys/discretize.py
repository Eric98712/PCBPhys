"""Conforming sheet meshes, virtual probes and exact terminal constraints."""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import shapely as sh

from .core import current
from .elements import _gradient, _subdivide
from .geometry import EPS_MM, Board
from .mesh import LayerMesh, MeshBudgetExceeded, mesh_layer
from .wall import Wall, build_walls

# A functional is a sparse, normalized linear combination of node voltages.
Weights = tuple[np.ndarray, np.ndarray]


@dataclass
class Domain:
    xy: np.ndarray
    triangles: np.ndarray
    tri_layers: np.ndarray
    tri_nets: np.ndarray
    dof: np.ndarray
    area: np.ndarray
    grad: np.ndarray
    sheet_s: np.ndarray
    rho: np.ndarray
    regions: dict[str, np.ndarray]
    taps: dict[str, Weights]
    rims: dict[tuple[str, str], int]
    n: int
    walls: dict[tuple[str, str, str], Wall] = field(default_factory=dict)
    boundary_segments: dict[str, np.ndarray] = field(default_factory=dict)
    probe_edge_mm: dict[str, float] = field(default_factory=dict)
    rim_segments: dict[tuple[str, str], np.ndarray] = field(default_factory=dict)


class _Boundary:
    """Search *exposed* edges only. A near-boundary interior node must not be tied."""

    def __init__(self, mesh: LayerMesh):
        n = len(mesh.xy_mm)
        a, b = mesh.triangles, mesh.triangles[:, [1, 2, 0]]
        codes = np.minimum(a, b) * np.int64(n) + np.maximum(a, b)
        unique, first, count = np.unique(codes, return_index=True, return_counts=True)
        exterior = unique[count == 1]
        self.nets = mesh.triangle_nets[first[count == 1] // 3]
        self.nodes = np.column_stack([exterior // n, exterior % n])
        self.lines = sh.linestrings(mesh.xy_mm[self.nodes])
        self.index = sh.STRtree(self.lines)

    def select(self, label: str, net: str, line: sh.Geometry) -> np.ndarray:
        indices = self.index.query(line, predicate="dwithin", distance=EPS_MM)
        indices = indices[self.nets[indices] == net]
        candidates = self.lines[indices]
        keep = sh.dwithin(sh.get_point(candidates, 0), line, EPS_MM)
        keep &= sh.dwithin(sh.get_point(candidates, 1), line, EPS_MM)
        keep &= sh.dwithin(sh.centroid(candidates), line, EPS_MM)
        if not keep.any() or not math.isclose(
            sh.length(candidates[keep]).sum(), line.length, abs_tol=EPS_MM * 4, rel_tol=1e-9
        ):
            raise ValueError(f"{label}: mesh does not cover requested boundary")
        return self.nodes[indices[keep]]


def _normalize(nodes: np.ndarray, w: np.ndarray) -> Weights:
    ids, inverse = np.unique(nodes.ravel(), return_inverse=True)
    values = np.bincount(inverse, weights=w.ravel())
    if values.min() < -1e-8 or not math.isclose(values.sum(), 1.0, rel_tol=1e-8):
        raise ValueError("Unreliable interpolation weights")
    values = np.maximum(values, 0)
    use = values > 0
    return ids[use], values[use] / values.sum()


def _sample(mesh: LayerMesh, probes: dict, local_size: dict[str, float]) -> dict[str, Weights]:
    """Integrate a probe against the existing FEM basis without remeshing."""
    if not probes:
        return {}
    coords = mesh.xy_mm[mesh.triangles]
    # Avoid materializing a GEOS polygon and an index entry per element when
    # there are only a few observations on a large sheet.
    if len(probes) <= 16:
        lower, upper = coords.min(axis=1), coords.max(axis=1)
        tree = None
    else:
        tri_polys = sh.polygons(coords)
        tree = sh.STRtree(tri_polys)
    weights = {}
    for name, (net, geom) in probes.items():
        if tree is None:
            x0, y0, x1, y1 = geom.bounds
            ids = np.flatnonzero(
                (upper[:, 0] >= x0) & (upper[:, 1] >= y0) & (lower[:, 0] <= x1) & (lower[:, 1] <= y1)
            )
            ids = ids[sh.intersects(sh.polygons(coords[ids]), geom)]
        else:
            ids = tree.query(geom, predicate="intersects")
        ids = ids[mesh.triangle_nets[ids] == net]
        if not len(ids):
            raise ValueError(f"{name}: no triangles at probe")
        if isinstance(geom, sh.Point):
            # P1 is continuous across a shared edge.
            selected = ids[:1]
            center = np.array(geom.coords)
            fraction = np.array([1.0])
            nearby = coords[ids]
            local_size[name] = float(np.max(np.linalg.norm(nearby - nearby[:, [1, 2, 0]], axis=2)))
        else:
            pieces = sh.intersection(sh.polygons(coords[ids]), geom)
            area = sh.area(pieces)
            selected = ids[area > 0]
            center = sh.get_coordinates(sh.centroid(pieces[area > 0]))
            fraction = area[area > 0] / geom.area
        local = coords[selected]
        _, grad = _gradient(local)
        w = np.einsum("nij,nj->ni", grad, center - local[:, 0])
        w[:, 0] += 1
        weights[name] = _normalize(mesh.triangles[selected], w * fraction[:, None])
    return weights


def _single(i: int) -> Weights:
    return np.array([i], dtype=np.intp), np.ones(1)


def discretize(
    board: Board,
    edge_mm: float,
    *,
    meshes: dict[str, LayerMesh] | None = None,
    initial: dict[str, LayerMesh] | None = None,
) -> Domain:
    job = board.job
    core = current()
    nodes, cells, layer_ids, net_ids = [], [], [], []
    n_points = n_cells = 0
    regions, edges, rings, samples = {}, {}, {}, {}
    segments, probe_size, rim_segments = {}, {}, {}
    for i, layer in enumerate(job.layers):
        sheet = board.sheets[layer.id]
        if not sheet.copper:
            continue
        limit = job.settings.max_nodes - n_points
        if limit <= 0:
            raise MeshBudgetExceeded("Mesh exceeds max_nodes before all layers have been meshed")
        parent = meshes.get(layer.id) if meshes is not None else None
        if initial is not None:
            if parent is not None:
                raise ValueError("An initial mesh cannot replace an existing nested parent")
            mesh = initial[layer.id]
            if len(mesh.xy_mm) > limit:
                raise MeshBudgetExceeded("Adaptive mesh exceeds max_nodes")
        elif core is not None:
            mesh = core.dc.meshes.get(job, layer, sheet, edge_mm, limit, parent)
        elif parent is not None:
            mesh = _subdivide(parent, limit)
        else:
            mesh = mesh_layer(sheet.copper, sheet.areas, edge_mm, max_nodes=limit)
        if meshes is not None:
            meshes[layer.id] = mesh
        nodes.append(mesh.xy_mm)
        cells.append(mesh.triangles + n_points)
        layer_ids.append(np.full(len(mesh.triangles), i, dtype=np.int32))
        net_ids.append(mesh.triangle_nets)
        for name, group in mesh.region_triangles.items():
            regions[name] = group + n_cells
        if sheet.edges or sheet.rings:
            boundary = _Boundary(mesh)
            for name, (net, line) in sheet.edges.items():
                segments[name] = boundary.select(name, net, line) + n_points
                edges[name] = np.unique(segments[name])
            for name, (net, ring) in sheet.rings.items():
                rim_segments[name, layer.id] = boundary.select(name, net, ring) + n_points
                rings[name, layer.id] = np.unique(rim_segments[name, layer.id])
        for name, (ids, w) in _sample(mesh, sheet.probes, probe_size).items():
            samples[name] = (ids + n_points, w)
        n_points += len(mesh.xy_mm)
        n_cells += len(mesh.triangles)
    xy, triangles = np.vstack(nodes), np.vstack(cells)
    area, grad = _gradient(xy[triangles])

    # Contacts are disjoint. A rim may touch one ideal contact, e.g. via-in-pad.
    # Identify DOFs exactly instead of adding a numerically stiff tiny resistor.
    representative = np.arange(n_points)
    owner = np.full(n_points, -1, dtype=np.intp)
    ideal = {}
    for p in job.contacts:
        if p.mode == "ideal":
            ids = edges[p.id] if p.edge_mm else np.unique(triangles[regions[p.id]])
            if (owner[ids] >= 0).any():
                raise ValueError(f"{p.id}: shared ideal contact nodes")
            representative[ids] = owner[ids] = ideal[p.id] = ids[0]
    shells = {v.id for v in job.vias if v.model == "shell"}
    for key, ids in rings.items():
        if key[0] in shells:
            continue
        ties = np.unique(owner[ids][owner[ids] >= 0])
        if len(ties) > 1:
            raise ValueError(f"{key}: via shorts two separate contacts")
        representative[ids] = ties[0] if len(ties) else ids[0]
    unique, dof = np.unique(representative, return_inverse=True)
    n = len(unique)
    rims = {key: int(dof[ids[0]]) for key, ids in rings.items()}
    taps = {name: _normalize(dof[ids], w) for name, (ids, w) in samples.items()}
    for p in job.contacts:
        if p.mode == "ideal":
            taps[p.id] = _single(dof[ideal[p.id]])
        elif p.mode == "interface":
            taps[p.id] = _single(n)
            n += 1
        elif p.edge_mm:
            pairs = segments[p.id]
            lengths = np.linalg.norm(xy[pairs[:, 1]] - xy[pairs[:, 0]], axis=1)
            taps[p.id] = _normalize(dof[pairs], np.repeat(lengths / (2 * lengths.sum()), 2))
        else:
            group = regions[p.id]
            w = np.repeat(area[group] / (3 * area[group].sum()), 3)
            taps[p.id] = _normalize(dof[triangles[group]], w)
    tri_layers = np.concatenate(layer_ids)
    rho = np.array([(layer.material or job.material).rho(job.temperature_c) for layer in job.layers])[
        tri_layers
    ]
    thickness = np.array([layer.thickness_um for layer in job.layers])[tri_layers] * 1e-6
    walls, n = build_walls(board, rings, xy, dof, n, edge_mm, meshes)
    return Domain(
        xy,
        triangles,
        tri_layers,
        np.concatenate(net_ids),
        dof,
        area,
        grad,
        thickness / rho,
        rho,
        regions,
        taps,
        rims,
        n,
        walls,
        segments,
        probe_size,
        rim_segments,
    )
