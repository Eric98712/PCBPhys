"""Conservative projection of unstructured DC sheet currents onto magnetic cells."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import shapely as sh
from scipy.sparse import csr_matrix

from ..core import current
from ..thermal.native import project
from .magnetic_sparse import MAX_ACTIVE, MAX_SAMPLES, MagneticBudget, merge


@dataclass
class _Grid:
    x: np.ndarray
    y: np.ndarray

    @property
    def nx(self):
        return len(self.x) - 1

    @property
    def ny(self):
        return len(self.y) - 1


def _intersections(core, grid, points, low, high, sizes, ids):
    """Tile work, never geometry. Every triangle is clipped in one call only."""
    if not len(ids):
        return
    lo = low[ids].min(axis=0)
    hi = high[ids].max(axis=0)
    span = hi - lo
    count = int(sizes[ids].sum())
    if len(ids) > 1 and (count > (350000 if core else 24000) or (core and span[0] * span[1] > 131072)):
        axis = int(np.argmax(span))
        mid = len(ids) // 2
        ordered = ids[np.argpartition(low[ids, axis], mid)]
        for half in (ordered[:mid], ordered[mid:]):
            yield from _intersections(core, grid, points, low, high, sizes, half)
        return
    if core:
        if span[0] * span[1] > 131072:
            raise MagneticBudget("One triangle spans too many cells. Reduce the DC edge length.")
        x, y = lo
        local = _Grid(grid.x[x : hi[0] + 1], grid.y[y : hi[1] + 1])
        tri, cell, area = project(core, points[ids], local, count)
        yield ids[tri], (cell // local.nx + y) * grid.nx + cell % local.nx + x, area
    else:
        if count > 131072:
            raise MagneticBudget("One triangle spans too many cells. Reduce the DC edge length.")
        triangles = sh.polygons(points[ids])
        rep = np.repeat(np.arange(len(ids)), sizes[ids])
        within = np.arange(count) - np.repeat(np.cumsum(sizes[ids]) - sizes[ids], sizes[ids])
        idx = ids[rep]
        width = high[idx, 0] - low[idx, 0]
        x = low[idx, 0] + within % width
        y = low[idx, 1] + within // width
        boxes = sh.box(grid.x[x], grid.y[y], grid.x[x + 1], grid.y[y + 1])
        area = sh.area(sh.intersection(triangles[rep], boxes))
        keep = area > 0
        yield idx[keep], (y * grid.nx + x)[keep], area[keep]


def _transfer(grid, points, area):
    low = np.column_stack(
        [
            np.searchsorted(edges, values, side="right") - 1
            for edges, values in zip((grid.x, grid.y), points.min(axis=1).T, strict=True)
        ]
    )
    high = np.column_stack(
        [
            np.searchsorted(edges, values, side="left")
            for edges, values in zip((grid.x, grid.y), points.max(axis=1).T, strict=True)
        ]
    )
    if np.any(low < 0) or np.any(high > [grid.nx, grid.ny]) or np.any(low >= high):
        raise ArithmeticError("Invalid magnetic projection extents")
    sizes = (high - low).prod(axis=1)
    if sizes.sum() > 8_000_000:
        raise MagneticBudget("Too many cell intersections. Refine the DC mesh or use larger cells.")
    simple = np.flatnonzero(sizes == 1)
    entries = [(simple, low[simple, 1] * grid.nx + low[simple, 0], area[simple])]
    entries.extend(_intersections(current(), grid, points, low, high, sizes, np.flatnonzero(sizes > 1)))
    cols, rows, weights = (np.concatenate(items) for items in zip(*entries, strict=True))
    partition = np.bincount(cols, weights=weights, minlength=len(area)) / area
    error = float(np.abs(partition - 1).max())
    if not np.isfinite(error) or error > 1e-7:
        raise ArithmeticError(f"Magnetic projection lost element area (relative error {error:g})")
    active, inverse = np.unique(rows, return_inverse=True)
    matrix = csr_matrix((weights / partition[cols], (inverse, cols)), shape=(len(active), len(area)))
    return active, matrix, error


def _chunk(ids):
    for start in range(0, len(ids), 32768):
        yield ids[start : start + 32768]


def _active(job, sol):
    d = sol.domain
    driven = {sol.component[d.taps[p.positive][0][0]] for p in job.ports}
    live = np.isin(sol.component[d.dof], list(driven))
    return live[d.triangles[:, 0]]


def project_sheets(job, sol, pitch):
    """K = -sheet_conductance * grad_xy(V), in A/mm for each 1 A drive."""
    d = sol.domain
    live = _active(job, sol)
    lower, upper = np.full(2, np.inf), np.full(2, -np.inf)
    for idx in _chunk(np.flatnonzero(live)):
        pts = d.xy[d.triangles[idx]]
        lower = np.minimum(lower, pts.min(axis=(0, 1)))
        upper = np.maximum(upper, pts.max(axis=(0, 1)))
    used = np.unique(d.tri_layers[live])
    ports = len(job.ports)
    layers = [job.layers[i] for i in used]
    if pitch is None:
        pitch = max(0.05, max(layer.thickness_um for layer in layers) / 8000)
        # A plane filling much of its bounding rectangle needs a dense FFT.
        # Size that transform before allocating any grids. A fine sparse
        # trace can still use dyadic interpolation over the same extent.
        if d.area[live].sum() / pitch**2 > min(80_000, 220_000 / ports):
            dense = np.sqrt(np.prod(upper - lower) * len(layers) * ports / MAX_SAMPLES)
            pitch = max(pitch, float(np.ceil(1.03 * dense * 100)) / 100)
        if pitch > 10:
            raise MagneticBudget("Automatic magnetic pitch exceeds 10 mm")
    extent = (upper - lower) / (2 * pitch)
    if not np.isfinite(extent).all() or np.any(extent > 500000):
        raise MagneticBudget("Invalid or excessively large magnetic grid")
    nx, ny = (int(np.ceil(v)) * 2 for v in extent)
    if nx * ny > 400_000_000 or len(used) > 32:
        raise MagneticBudget("Limit 400 million bounding cells and 32 active layers. Increase cell_mm.")
    grid = _Grid(lower[0] + pitch * np.arange(nx + 1), lower[1] + pitch * np.arange(ny + 1))
    # An ulp at the last boundary must not put a vertex outside the domain.
    grid.x[-1], grid.y[-1] = np.maximum([grid.x[-1], grid.y[-1]], upper)
    values = []
    allocated = 0
    gram = np.zeros((ports, ports))
    worst = 0.0
    for layer in used:
        coords = [np.empty((0, 2), dtype=np.int64)]
        fields = [np.empty((0, 2, ports))]
        for ids in _chunk(np.flatnonzero(live & (d.tri_layers == layer))):
            tri = d.triangles[ids]
            v = sol.x[d.dof[tri]]
            field = np.einsum("tip,tij->tjp", v - v[:, :1, :], d.grad[ids])
            field *= -d.sheet_s[ids, None, None]
            nz = np.any(field != 0, axis=(1, 2))
            if not np.any(nz):
                continue
            field = field[nz]
            area = d.area[ids[nz]]
            gram += np.einsum("tjp,tjq,t->pq", field, field, area, optimize=True)
            cells, transfer, error = _transfer(grid, d.xy[tri[nz]], area)
            projected = transfer @ field.reshape(len(area), -1)
            allocated += len(cells) * ports
            if allocated > 2 * MAX_ACTIVE:
                raise MagneticBudget("Too many projected magnetic currents. Increase cell_mm.")
            coords.append(np.column_stack((cells % nx, cells // nx)))
            fields.append(projected.reshape(-1, 2, ports))
            worst = max(worst, error)
        values.append(merge(np.concatenate(coords), np.concatenate(fields)))
    projected = sum(np.einsum("tip,tiq->pq", v.data, v.data) for v in values) / pitch**2
    if not np.isfinite(projected).all():
        raise ArithmeticError("Nonfinite projected current")
    info = {
        "cell_mm": pitch,
        "shape_yx": [ny, nx],
        "occupied_cells": [len(c.xy) for c in values],
        "origin_mm": lower.tolist(),
        "layers": [layer.id for layer in layers],
        "max_element_area_relative_error": worst,
        "projection": "cpp17_clip" if current() else "geos_clip",
        "sheet_norm": gram.tolist(),
        "projected_norm": projected.tolist(),
    }
    return values, layers, info
