"""Cell-centred finite volumes on a fixed stack of thermally thin sheets."""

from __future__ import annotations

import math
from contextlib import contextmanager
from functools import cached_property

import numpy as np
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import splu

from ..core import current
from .native import NativeFactor
from .schema import Via


class Unsupported(Exception):
    def __init__(self, reason, detail):
        self.reason = reason
        super().__init__(detail)


def all_vias(task, board):
    vias = list(task.vias)
    if board and board.job.vias:
        if not task.electrical.via_k_w_mk:
            raise ValueError("Specify via_k_w_mk for the electrical barrels")
        for v in board.job.vias:
            if v.slot_vector_mm is not None:
                raise Unsupported("unsupported_via", "Thermal barrel model requires circular holes")
            if v.model != "axial":
                raise Unsupported("unsupported_via", "Electrothermal feedback requires axial vias")
            vias.append(
                Via(
                    id=v.id,
                    at_mm=v.at_mm,
                    drill_mm=v.drill_mm,
                    plating_um=v.plating_um,
                    layers=v.layers,
                    k_w_mk=task.electrical.via_k_w_mk,
                )
            )
    if len(vias) > 4096:
        raise Unsupported("via_budget", "At most 4096 barrels including electrical vias")
    if len({v.id for v in vias}) != len(vias):
        raise ValueError("Electrical vias are included automatically. Remove duplicate thermal vias")
    if not vias:
        return []
    xmin, ymin, xmax, ymax = task.board_mm
    order = [layer.id for layer in task.layers]
    spans = [sorted(order.index(layer) for layer in v.layers) for v in vias]
    points = sh.points([v.at_mm for v in vias])
    radii = np.array([0.5 * v.drill_mm + 0.001 * v.plating_um for v in vias])
    tree = sh.STRtree(points)
    for i, (via, point, r) in enumerate(zip(vias, points, radii, strict=True)):
        x, y = via.at_mm
        if not xmin + r <= x <= xmax - r or not ymin + r <= y <= ymax - r:
            raise ValueError(f"{via.id}: plated barrel extends outside thermal board")
        for j in tree.query(point, predicate="dwithin", distance=r + radii.max()):
            if i <= j or spans[i][1] < spans[j][0] or spans[j][1] < spans[i][0]:
                continue
            if point.distance(points[j]) < r + radii[j]:
                raise ValueError(f"Overlapping thermal via barrels {via.id} and {vias[j].id}")
    return vias


class Grid:
    def __init__(self, task, factor):
        self.task = task
        self.order = [layer.id for layer in task.layers]
        self.nx, self.ny = task.settings.nx * factor, task.settings.ny * factor
        self.plane = self.nx * self.ny
        self.n = self.plane * len(self.order)
        xmin, ymin, xmax, ymax = task.board_mm
        self.x = np.linspace(xmin, xmax, self.nx + 1)
        self.y = np.linspace(ymin, ymax, self.ny + 1)
        self.dx, self.dy = (xmax - xmin) / self.nx, (ymax - ymin) / self.ny
        self.area = self.dx * self.dy  # mm²
        self.thickness = np.array([layer.thickness_mm for layer in task.layers])
        self.z = np.cumsum(self.thickness) - self.thickness / 2
        if self.area <= 0 or min(np.diff(self.x)) <= 0 or min(np.diff(self.y)) <= 0:
            raise ValueError("Unresolvable thermal board dimensions")
        self.weights = np.zeros((self.n, len(task.sources)))
        for j, s in enumerate(task.sources):
            x0, y0, x1, y1 = s.rect_mm
            wx = np.maximum(0, np.minimum(x1, self.x[1:]) - np.maximum(x0, self.x[:-1]))
            wy = np.maximum(0, np.minimum(y1, self.y[1:]) - np.maximum(y0, self.y[:-1]))
            v = np.outer(wy, wx).ravel()
            start = self.plane * self.order.index(s.layer)
            self.weights[start : start + self.plane, j] = v / v.sum()
        self.barrels = {}

    @cached_property
    def cells(self):
        return sh.box(
            np.tile(self.x[:-1], self.ny),
            np.repeat(self.y[:-1], self.nx),
            np.tile(self.x[1:], self.ny),
            np.repeat(self.y[1:], self.nx),
        )

    @cached_property
    def tree(self):
        return sh.STRtree(self.cells)

    def _barrel(self, v):
        center = sh.Point(v.at_mm)
        inner = 0.5 * v.drill_mm
        outer = inner + 0.001 * v.plating_um
        disk = center.buffer(outer, quad_segs=48)
        ring = disk.difference(center.buffer(inner, quad_segs=48))
        cells = np.sort(self.tree.query(disk))
        cut = sh.area(sh.intersection(self.cells[cells], disk))
        wall = sh.area(sh.intersection(self.cells[cells], ring))
        if wall.sum() <= 0:
            raise ValueError("Unresolvable annular thermal via")
        weight = wall / wall.sum()
        self.barrels[v.id] = (cells, weight)
        return cells, cut, weight * (math.pi * (outer - inner) * (outer + inner))

    def via_weights(self, name, layers):
        """Power and temperature duals for uniform axial heating between two landings."""
        cells, weight = self.barrels[name]
        a, b = sorted(self.order.index(layer) for layer in layers)
        # Integrate linear interpolation of adjacent midplane temperatures along the wall.
        dz = np.diff(self.z[a : b + 1])
        axial = (np.r_[dz, 0] + np.r_[0, dz]) / (2 * dz.sum())
        nodes = np.arange(a, b + 1)[:, None] * self.plane + cells
        return nodes.ravel(), np.outer(axial, weight).ravel()

    def network(self, vias, coverage):
        """Series face resistances, parallel wall sections and external Robin sinks."""
        kxy, kz = np.empty((2, len(self.order), self.plane))
        for i, layer in enumerate(self.task.layers):
            kxy[i] = layer.k_xy_w_mk
            kz[i] = layer.k_z_w_mk
            if layer.copper_k_w_mk:
                f = coverage[i]
                kxy[i] = (1 - f) * layer.k_xy_w_mk + f * layer.copper_k_w_mk
                kz[i] = (1 - f) * layer.k_z_w_mk + f * layer.copper_k_w_mk

        dz = self.thickness[:, None] * 1e-3
        half = 0.5 * dz / kz
        boundary = self.task.boundary
        sink = np.zeros_like(kz)
        for i, h in ((0, boundary.top_w_m2k), (-1, boundary.bottom_w_m2k)):
            if h > 0:
                sink[i] += self.area * 1e-6 / (half[i] + 1 / h)
        vertical_area = np.full((len(self.order) - 1, self.plane), self.area)
        axial = np.zeros_like(vertical_area)
        for v in vias:
            ids, cut, wall = self._barrel(v)
            lo, hi = sorted(self.order.index(layer) for layer in v.layers)
            vertical_area[lo:hi, ids] -= cut
            gap = np.diff(self.z[lo : hi + 1])[:, None]
            axial[lo:hi, ids] += v.k_w_mk * wall[None, :] * 1e-3 / gap
        vertical = np.maximum(vertical_area, 0) * 1e-6 / (half[1:] + half[:-1]) + axial
        nodes = np.arange(self.n).reshape(len(self.order), self.ny, self.nx)
        left, right, conductance = [], [], []
        sheet = (kxy * dz).reshape(nodes.shape)
        for axis, ratio in ((2, self.dy / self.dx), (1, self.dx / self.dy)):
            first = (slice(None),) * axis + (slice(None, -1),)
            second = (slice(None),) * axis + (slice(1, None),)
            left.append(nodes[first].ravel())
            right.append(nodes[second].ravel())
            conductance.append((2 * ratio / (1 / sheet[first] + 1 / sheet[second])).ravel())
        keep = vertical.ravel() > 0
        left.append(nodes[:-1].ravel()[keep])
        right.append(nodes[1:].ravel()[keep])
        conductance.append(vertical.ravel()[keep])
        edges = tuple(np.concatenate(x) for x in (left, right, conductance))
        return Network(edges, sink.ravel())

    def peak(self, temperature):
        index = int(np.argmax(temperature))
        # Stable witness for a uniform plate even across sparse pivot orderings.
        index = int(np.flatnonzero(temperature >= temperature[index] - 1e-10)[0])
        layer, local = divmod(index, self.plane)
        j, i = divmod(local, self.nx)
        return {
            "layer": self.order[layer],
            "at_mm": [float((self.x[i] + self.x[i + 1]) / 2), float((self.y[j] + self.y[j + 1]) / 2)],
            "temperature_c": float(temperature[index]),
            "cell_mm": [float(self.x[i]), float(self.y[j]), float(self.x[i + 1]), float(self.y[j + 1])],
        }


class Network:
    def __init__(self, edges, sink):
        self.edges = edges
        self.sink = sink
        self.max_residual = 0.0
        self.max_imbalance = 0.0

    @contextmanager
    def factor(self):
        if (core := current()) is not None:
            factor = NativeFactor(core, self.edges, self.sink)
            try:
                yield factor
            finally:
                factor.close()
            return
        a, b, g = self.edges
        n = len(self.sink)
        row = np.r_[a, b, a, b, np.arange(n)]
        col = np.r_[b, a, a, b, np.arange(n)]
        matrix = sparse.csc_matrix((np.r_[-g, -g, g, g, self.sink], (row, col)), shape=(n, n))
        try:
            factor = splu(matrix)
        except RuntimeError as exc:
            raise ArithmeticError("Thermal factorization failed") from exc
        yield factor.solve

    def solve(self, factor, power):
        rise = factor(power)
        if not np.isfinite(rise).all() or rise.min() < -1e-8:
            raise ArithmeticError("Nonphysical temperature in a passive thermal network")
        a, b, g = self.edges
        for q, t in zip(power.T, rise.T, strict=True):
            scale = max(float(np.abs(q).sum()), 1e-30)
            residual = self.sink * t - q
            self.max_imbalance = max(self.max_imbalance, abs(float(residual.sum())) / scale)
            flux = g * (t[a] - t[b])
            residual += np.bincount(a, flux, minlength=len(t)) - np.bincount(b, flux, minlength=len(t))
            self.max_residual = max(self.max_residual, float(np.abs(residual).max()) / scale)
        if max(self.max_residual, self.max_imbalance) > 1e-7:
            raise ArithmeticError("Thermal flux residual or integrated heat balance failed")
        return rise
