"""Dimensionless interior-edge flux jumps for unit-current P1 sheet solutions."""

from __future__ import annotations

import numpy as np

from .core import current
from .discretize import Domain


def _interior_edges(triangles: np.ndarray, n: int):
    """Pair by geometric vertex IDs, never by tied potential DOFs or xy alone."""
    codes = np.empty(triangles.shape, dtype=np.int64)
    for k in range(3):
        a, b = triangles[:, k], triangles[:, (k + 1) % 3]
        codes[:, k] = np.minimum(a, b) * np.int64(n) + np.maximum(a, b)
    order = np.argsort(codes, axis=None)
    codes = codes.ravel()[order]
    shared = codes[1:] == codes[:-1]
    if np.any(shared[:-1] & shared[1:]):
        raise ValueError("Nonmanifold edge with more than two adjacent triangles")
    return codes[:-1][shared], order[:-1][shared] // 3, order[1:][shared] // 3


def _normal_flux(d: Domain, x: np.ndarray, ids: np.ndarray, normal: np.ndarray) -> np.ndarray:
    """Project sqrt(sheet conductance) * grad(V) onto a length-scaled normal."""
    node = d.dof[d.triangles[ids]]
    # Differences make the field invariant to a constant datum on each island.
    base = x[node[:, 0]]
    g = np.einsum("eij,ej->ei", d.grad[ids, 1:], normal)
    g *= np.sqrt(d.sheet_s[ids])[:, None]
    return g[:, :1] * (x[node[:, 1]] - base) + g[:, 1:] * (x[node[:, 2]] - base)


def flux_indicator(domain: Domain, x: np.ndarray, z: np.ndarray) -> dict:
    """Report summed squared interior jumps per unit drive, divided by drive power.

    This is a mesh diagnostic, not an upper bound on voltage or resistance error.
    The largest individual edge contribution is reported across all drives.
    """
    d = domain
    diagonal = np.diag(z)
    if x.ndim != 2 or x.shape != (d.n, len(diagonal)) or not len(diagonal):
        raise ValueError("Inconsistent nodal voltages and drive matrix")
    if not np.all(np.isfinite(diagonal) & (diagonal > 0)):
        raise ArithmeticError("Flux indicator requires positive, finite driving resistances")
    backend = current()
    if backend is not None:
        if len(d.grad) < len(d.triangles):
            # As on the reference path, report nonmanifold topology before
            # attempting to index incomplete per-triangle field data.
            _interior_edges(d.triangles, len(d.xy))
            raise ValueError("Missing gradient data for the interior flux calculation")
        return backend.dc.flux(d, x, z)

    n = len(d.xy)
    codes, first, second = _interior_edges(d.triangles, n)
    total = np.zeros(len(diagonal))
    largest = 0.0
    worst = None
    # Keep temporary work proportional to a bounded group of edges and drives.
    step = min(100_000, 500_000 // len(diagonal))
    for start in range(0, len(codes), step):
        group = slice(start, start + step)
        left, right = codes[group] // n, codes[group] % n
        # Shorted edges at an ideal electrode can exchange imposed current.
        keep = d.dof[left] != d.dof[right]
        if not np.any(keep):
            continue
        left, right = left[keep], right[keep]
        i, j = first[group][keep], second[group][keep]
        normal = (d.xy[right] - d.xy[left])[:, ::-1]
        normal[:, 1] *= -1
        jump = _normal_flux(d, x, i, normal) - _normal_flux(d, x, j, normal)
        jump **= 2
        jump /= diagonal
        total += jump.sum(axis=0)
        edge, port = np.unravel_index(np.argmax(jump), jump.shape)
        if jump[edge, port] > largest:
            largest = float(jump[edge, port])
            worst = {
                "layer_index": int(d.tri_layers[i[edge]]),
                "net": str(d.tri_nets[i[edge]]),
                "endpoints_mm": d.xy[[left[edge], right[edge]]].tolist(),
                "port_index": int(port),
                "contribution": largest,
            }
    if not np.all(np.isfinite(total)):
        raise ArithmeticError("Non-finite flux indicator")
    return {"per_port": total.tolist(), "max": float(total.max()), "worst_edge": worst}
