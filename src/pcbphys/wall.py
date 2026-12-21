"""Conforming P1 mesh of an unrolled copper cylinder, periodic at the seam."""

from __future__ import annotations

import math
from dataclasses import dataclass
from itertools import pairwise

import numpy as np
import shapely as sh

from .elements import _gradient, _subdivide
from .geometry import Board
from .mesh import LayerMesh, MeshBudgetExceeded


@dataclass
class Wall:
    mesh: LayerMesh
    dof: np.ndarray
    area: np.ndarray
    grad: np.ndarray
    sheet_s: float
    rho: float
    mean_a: tuple[np.ndarray, np.ndarray]
    mean_b: tuple[np.ndarray, np.ndarray]
    geometric_nodes: np.ndarray

    @property
    def elements(self):
        return self.dof[self.mesh.triangles]

    def mean_drop(self, x):
        a, wa = self.mean_a
        b, wb = self.mean_b
        datum = x[a[0]]
        return wa @ (x[a] - datum) - wb @ (x[b] - datum)

    def losses(self, x):
        ids = self.elements
        q = np.zeros((x.shape[1], x.shape[1]))
        span = max(256, 500_000 // x.shape[1])
        for i in range(0, len(ids), span):
            part = slice(i, i + span)
            local = x[ids[part]]
            grad = np.einsum("tij,tip->tjp", self.grad[part], local - local[:, :1])
            weighted = grad * np.sqrt(self.sheet_s * self.area[part])[:, None, None]
            flat = weighted.reshape(-1, len(q))
            q += flat.T @ flat
        return q


def _circumference(ring, ids, xy, dof, length):
    # Piecewise linear arclength on the polygon maps to the exact mid-wall
    # circumference. A bisected sheet edge then maps to a bisected wall edge.
    u = sh.line_locate_point(ring, sh.points(xy[ids]), normalized=True)
    u = np.where(u > 1 - 1e-11, 0, u)
    order = np.argsort(u)
    positions = u[order] * length
    if positions[0] > 1e-9 or np.min(np.diff(positions)) <= 0:
        raise ValueError("Cannot align plated via rim with periodic seam")
    positions[0] = 0
    row = np.r_[positions, length]
    mapped = dof[ids[order]]
    weights = (np.diff(row) + np.roll(np.diff(row), 1)) / (2 * length)
    ordered = ids[order]
    return row, np.r_[mapped, mapped[0]], (mapped, weights), np.r_[ordered, ordered[0]]


def _zipper(top, bottom, t0, b0):
    """Triangulate a strip between unequal boundary discretizations."""
    i = j = 0
    cells = []
    while i + 1 < len(top) or j + 1 < len(bottom):
        if j + 1 == len(bottom) or (
            i + 1 < len(top) and abs(top[i + 1] - bottom[j]) <= abs(bottom[j + 1] - top[i])
        ):
            cells.append([t0 + i, t0 + i + 1, b0 + j])
            i += 1
        else:
            cells.append([t0 + i, b0 + j + 1, b0 + j])
            j += 1
    return cells


def _initial(top, bottom, length, height, sides, edge, limit):
    pitch = edge / math.sqrt(2)
    count = max(sides, math.ceil(length / pitch))
    # Uniform internal rows avoid replicating very small CAD edges down the
    # whole cylinder. The first and last strips retain every sheet vertex.
    levels = max(1, math.ceil(height / min(pitch, 2 * length / count)))
    if (levels - 1) * count > limit:
        raise MeshBudgetExceeded("Via wall mesh exceeds max_nodes")
    inner = np.linspace(0, length, count + 1)
    rows = [top] + [inner] * (levels - 1) + [bottom]
    coords = []
    tri = []
    first = 0
    for k, row in enumerate(rows):
        z = height * (k / levels)
        coords.append(np.column_stack((row, np.full(len(row), z))))
        if k:
            tri.extend(_zipper(rows[k - 1], row, first, first + len(rows[k - 1])))
            first += len(rows[k - 1])
    return LayerMesh(np.vstack(coords), np.array(tri, dtype=np.intp), np.full(len(tri), "wall"), {})


def _ordered(xy, axis, value):
    ids = np.flatnonzero(xy[:, axis] == value)
    return ids[np.argsort(xy[ids, 1 - axis])]


def _attach(mesh, top, bottom, length, height, n):
    coords = mesh.xy_mm
    dof = np.full(len(coords), -1, dtype=np.intp)
    for z, (positions, source, _, _) in [(0, top), (height, bottom)]:
        row = _ordered(coords, 1, z)
        if len(row) != len(source) or not np.allclose(coords[row, 0], positions, atol=1e-9, rtol=1e-10):
            raise ValueError("Nonconforming connection between copper and via wall")
        dof[row] = source
    left, right = _ordered(coords, 0, 0), _ordered(coords, 0, length)
    if not np.array_equal(coords[left, 1], coords[right, 1]):
        raise ValueError("Nonconforming via seam")
    dof[right[1:-1]] = -2
    assign = dof == -1
    count = np.count_nonzero(assign)
    dof[assign] = np.arange(n, n + count)
    dof[right] = dof[left]
    if np.any(dof < 0):
        raise ValueError("Unmapped via wall vertex")
    return dof, int(n + count)


def build_walls(board: Board, rings, xy, dof, n, edge, meshes):
    job = board.job
    origin = n
    height = {layer.id: layer.z_mm for layer in job.layers}
    walls = {}
    for via in job.vias:
        if via.model != "shell":
            continue
        length = math.pi * (via.drill_mm + via.plating_um * 1e-3)
        rho = (via.material or job.material).rho(job.temperature_c)
        g = via.plating_um * 1e-6 / rho
        rims = {}
        for layer in board.spans[via.id]:
            ring = board.sheets[layer].rings[via.id][1]
            rims[layer] = _circumference(ring, rings[via.id, layer], xy, dof, length)
        for a, b in pairwise(board.spans[via.id]):
            key = (via.id, a, b)
            h = abs(height[b] - height[a])
            remaining = job.settings.max_nodes - len(xy) - (n - origin)
            top, bottom = rims[a], rims[b]
            if meshes is not None and key in meshes:
                # The two end rows are shared with planar sheets. The seam has
                # a duplicate geometric representation but only one voltage.
                allowed = 2 * remaining + len(top[0]) + len(bottom[0])
                mesh = _subdivide(meshes[key], allowed)
            else:
                mesh = _initial(top[0], bottom[0], length, h, job.settings.via_sides, edge, remaining)
            if meshes is not None:
                meshes[key] = mesh
            ids, n = _attach(mesh, top, bottom, length, h, n)
            if n - origin + len(xy) > job.settings.max_nodes:
                raise MeshBudgetExceeded("Via wall mesh exceeds max_nodes")
            area, grad = _gradient(mesh.xy_mm[mesh.triangles])
            if not math.isclose(area.sum(), length * h, rel_tol=1e-10):
                raise ValueError("Via wall area check failed")
            # Topology for the optional equilibrated-flux reconstruction.
            # Coincident ideal terminal voltages do not identify physical edges.
            vertices = ids + len(xy)
            vertices[_ordered(mesh.xy_mm, 1, 0)] = top[3]
            vertices[_ordered(mesh.xy_mm, 1, h)] = bottom[3]
            walls[key] = Wall(mesh, ids, area, grad, g, rho, top[2], bottom[2], vertices)
    return walls, n
