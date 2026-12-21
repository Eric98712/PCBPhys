"""Multilevel summation on thin, widely separated traces.

Interpolate currents dyadically onto a smaller FFT lattice. Subtract the
interpolant and restore the actual volume kernel for every local interaction.
The underlying copper cell and its thickness never change in this recursion.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree

from .magnetic_kernel import MU, _green, sheets

MAX_SAMPLES = 4_000_000
MAX_ACTIVE = 4_000_000
# Lagrange interpolation at half a mesh interval on eight adjacent nodes.
_SHIFT = np.arange(-7, 8, 2)
_WEIGHT = np.array([-5, 49, -245, 1225, 1225, -245, 49, -5]) / 2048
_RADIUS = 18


class MagneticBudget(ValueError):
    code = "magnetic_budget_exceeded"


@dataclass
class Sheet:
    xy: np.ndarray
    data: np.ndarray  # [occupied cell, direction, port]


def merge(xy, data):
    """Coalesce repeated cells without allocating a dense rectangle."""
    if not len(xy):
        return Sheet(xy, data)
    key = xy[:, 0].astype(np.int64) + (xy[:, 1].astype(np.int64) << 32)
    ids = np.argsort(key, kind="stable")
    indices = np.r_[0, np.flatnonzero(np.diff(key[ids])) + 1]
    return Sheet(xy[ids[indices]], np.add.reduceat(data[ids], indices, axis=0))


def coarser(charges):
    return [merge(c.xy // 2, c.data) for c in charges]


def _restrict(c):
    for axis in (0, 1):
        odd = c.xy[:, axis] % 2 == 1
        even = ~odd
        xy = np.concatenate((c.xy[even], np.repeat(c.xy[odd], 8, axis=0)))
        xy[even.sum() :, axis] += np.tile(_SHIFT, odd.sum())
        xy[:, axis] = (xy[:, axis] + 8) // 2
        spread = c.data[odd, None] * _WEIGHT[None, :, None, None]
        values = np.concatenate((c.data[even], spread.reshape(-1, *c.data.shape[1:])))
        c = merge(xy, values)
    return c


def _lookup(a, b, pitch, stride, radius):
    # An even coordinate is on the coarse grid. An odd one uses an eight-tap
    # stencil. The pair stencil depends only on the number of odd endpoints.
    size = radius + 15
    g = _green(
        size, size, pitch, abs(a.z_mm - b.z_mm), a.thickness_um / 1000, b.thickness_um / 1000, stride
    )
    rows = np.arange(radius + 1)
    taps = np.zeros((3, len(rows), size))
    for k, weights in enumerate(([1.0], _WEIGHT, np.convolve(_WEIGHT, _WEIGHT))):
        for offset, w in zip(range(-7 * k, 7 * k + 1, 2), weights, strict=True):
            taps[k, rows, np.abs(rows + offset)] += w
    t = taps.reshape(-1, size)
    residual = g[: len(rows), None, : len(rows)] - (t @ g @ t.T).reshape(3, len(rows), 3, len(rows))
    # Pack all local offsets by source parity. Neighbor lookup now needs
    # just one integer difference and one table read per directed pair.
    coords = np.arange(-radius, radius + 1)
    x, y = np.meshgrid(coords, coords)
    table = []
    for py in (0, 1):
        for px in (0, 1):
            ax, ay = px + ((x + px) & 1), py + ((y + py) & 1)
            table.append(residual[ay, np.abs(y), ax, np.abs(x)])
    return MU * np.ravel(table)


def _contract(values, i, j, left, v):
    p = left.shape[-1]
    w = coo_matrix((values, (i, j)), shape=(len(left) // 2, len(v)))
    # COO matvec avoids sorting this single-use stencil into CSR.
    contracted = np.column_stack([w @ col for col in v.T])
    return left.T @ contracted.reshape(-1, p)


def _local(first, second, tree, correction, radius, z, compare):
    """Contract the near correction in bounded batches. Each pair is directed."""
    p = first.data.shape[2]
    total = np.zeros((p, p))
    ring = np.zeros_like(total)
    if not len(first.xy) or not len(second.xy):
        return total, ring
    cutoff = np.sqrt(radius**2 - z**2)
    v = second.data.reshape(len(second.xy), -1)
    width = 2 * radius + 1
    x, y = first.xy.T
    center = x + y * width + ((x & 1) + 2 * (y & 1)) * width**2 + width**2 // 2
    other = second.xy[:, 0] + second.xy[:, 1] * width
    for start in range(0, len(first.xy), 512):
        xy = first.xy[start : start + 512]
        neighbors = cKDTree(xy).sparse_distance_matrix(tree, cutoff, output_type="ndarray")
        i, j = neighbors["i"], neighbors["j"]
        if not len(i):
            continue
        values = correction[center[start:][i] - other[j]]
        left = first.data[start : start + len(xy)].reshape(-1, p)

        total += _contract(values, i, j, left, v)
        if compare:
            # Same interpolated charges and far FFT. Only the restored
            # radius changes, isolating the interpolation sensitivity.
            mask = neighbors["v"] ** 2 + z**2 > (radius - 4) ** 2
            ring += _contract(values[mask], i[mask], j[mask], left, v)
    return total, ring


def _dense(charges, layers, pitch, stride, nx, ny):
    ports = charges[0].data.shape[2]
    values = np.zeros((len(layers), ports, 2, ny, nx))
    for layer, c in zip(values, charges, strict=True):
        x, y = c.xy.T
        layer[:, :, y, x] = c.data.T
    return sheets(values, layers, pitch, stride)


def interactions(charges, layers, pitch, *, compare=False, force_depth=None):
    """Return pair contributions, interpolation levels and the local-radius change."""
    radius = _RADIUS
    stride = 1
    ports = charges[0].data.shape[2]
    corrections = {}
    change = np.zeros((ports, ports))
    for depth in range(7):
        high = np.max([c.xy.max(axis=0, initial=0) for c in charges], axis=0)
        nx, ny = map(int, high + 1)
        samples = nx * ny * len(charges) * ports
        active = sum(len(c.xy) for c in charges)
        sparse = samples > 450000 and active * ports < 0.035 * samples and active <= 60000
        if force_depth is not None:
            sparse = depth < force_depth
        if not sparse and samples <= MAX_SAMPLES:
            parts = _dense(charges, layers, pitch, stride, nx, ny)
            return [(ids, m + corrections.get(tuple(ids), 0)) for ids, m in parts], depth, change
        if depth == 6 or active * ports > 220000 or active > 80000:
            raise MagneticBudget(
                f"{nx} x {ny} cells x {len(charges)} layers x {ports} ports exceed "
                "the magnetic grid budget. Increase cell_mm or reduce ports."
            )
        trees = [cKDTree(c.xy) for c in charges]
        for i, a in enumerate(layers):
            for j, b in enumerate(layers[i:], i):
                z = abs(a.z_mm - b.z_mm) / (pitch * stride)
                if z > radius:
                    continue
                lookup = _lookup(a, b, pitch, stride, radius)
                delta, ring = _local(charges[i], charges[j], trees[j], lookup, radius, z, compare)
                key = (a.id, b.id)
                corrections[key] = corrections.get(key, 0) + (delta + delta.T) / (2 if i == j else 1)
                change += (ring + ring.T) / (2 if i == j else 1)
        charges = [_restrict(c) for c in charges]
        stride *= 2
    raise AssertionError("Unreachable")
