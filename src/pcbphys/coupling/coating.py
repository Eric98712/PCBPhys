"""Optional conformal surface dielectric. Q2 tensor elements between two modal maps.

Only the region occupied by the finite trace or coating needs a 2D mesh.
Uniform exterior slabs retain their exact vertical propagation on the P2
horizontal mesh. All coordinates in the cross section are scaled by h.
"""

from __future__ import annotations

from functools import lru_cache
from itertools import pairwise

import numpy as np
from scipy.constants import epsilon_0
from scipy.sparse import block_diag, coo_matrix, csr_matrix, kron
from scipy.sparse.linalg import splu

from ..si.section import _graded, _modes, _nodes
from .schema import Pair


def _operators(edges, eps):
    """Weighted P2 mass and stiffness. The dielectric is constant on an element."""
    h = np.diff(edges)
    nodes = 2 * np.arange(len(h))[:, None] + np.arange(3)
    ix = np.broadcast_to(nodes[:, :, None], (len(h), 3, 3))
    ij = (ix.ravel(), ix.transpose(0, 2, 1).ravel())

    def assemble(scale, local):
        return coo_matrix(((np.asarray(local) * scale[:, None, None]).ravel(), ij)).tocsr()

    return (
        assemble(h * eps / 30, [[4, 2, -1], [2, 16, 2], [-1, 2, 4]]),
        assemble(eps / h / 3, [[7, -8, 1], [-8, 16, -8], [1, -8, 7]]),
    )


def _from_corner(a, b, n):
    span = b - a
    # Subtraction of translated coordinates can put a one-height span a
    # single ulp beyond the grading knee, creating a zero-width last cell.
    knee = 1.0 if abs(span) > 1.0 + 1e-10 else abs(span)
    return a + np.sign(span) * _graded(abs(span), knee, n)


def _between(a, b, n):
    mid = (a + b) * 0.5
    return np.r_[_from_corner(a, mid, n)[:-1], _from_corner(b, mid, n)[::-1]]


def _edges(strips, d, n, extent):
    """Include material boundaries. Meeting side films fill the gap completely."""
    edges = [-_graded(extent - d, 1, n)[::-1][:-1] - d]
    nx = n // 2
    for i, (left, right) in enumerate(strips):
        before = after = d
        if i:
            prev = strips[i - 1][1]
            before = min(d, (left - prev) / 2)
            if left - prev > 2 * d + 1e-12:
                edges.append(_between(prev + d, left - d, nx)[:-1])
        if i + 1 < len(strips):
            after = min(d, (strips[i + 1][0] - right) / 2)
        edges.extend(
            [
                _from_corner(left, left - before, nx)[:0:-1],
                _between(left, right, nx)[:-1],
                _from_corner(right, right + after, nx)[:-1],
            ]
        )
    edges.append(strips[-1][1] + d + _graded(extent - d, 1, n))
    x = np.concatenate(edges)
    if np.diff(x).min() < 1e-11:
        raise ArithmeticError("Unresolved surface-dielectric edge")
    return x


def _interior(x, strips, t, d, er, n):
    # Horizontal bands have x-dependent permittivity but no z variation.
    # Fill inside PEC is immaterial because the entire rectangle is clamped.
    levels = sorted({0.0, d, t, t + d})
    if min(np.diff(levels)) < 1e-6:
        raise ArithmeticError("Unresolved vertical dielectric sliver")
    centers = (x[1:] + x[:-1]) / 2
    side = np.any([(centers >= lo - d) & (centers <= hi + d) for lo, hi in strips], axis=0)
    nx = 2 * len(x) - 1
    rows, cols, values, y = [], [], [], []
    pos = 0
    for bottom, top in pairwise(levels):
        eps = np.where(side | ((bottom + top) / 2 < d), er, 1.0)
        band = _between(bottom, top, max(2, n // 3))
        y.extend(band[1:] if y else band)
        mx, kx = _operators(x, eps)
        my, ky = _operators(band, 1.0)
        block = (kron(my, kx, format="csr") + kron(ky, mx, format="csr")).tocoo()
        rows.append(block.row + pos)
        cols.append(block.col + pos)
        values.append(block.data)
        pos += block.shape[0] - nx
    a = coo_matrix(
        (np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
        shape=(pos + nx, pos + nx),
    )
    return _nodes(np.asarray(y)), a.tocsr()


@lru_cache(maxsize=192)
def _coated(widths, gap, copper, thickness, er, plies, n, extent):
    h = sum(k for k, _ in plies)
    t, d = copper / h, thickness / h
    a = widths[0] / h
    strips = [(0.0, a)]
    if len(widths) > 1:
        strips.append((a + gap / h, a + gap / h + widths[1] / h))
    x = _edges(strips, d, n, extent)
    modes = _modes(x, False, False)
    bottom = modes.grounded_stack([(w / h, k) for w, k in plies])
    top = modes.admittance(extent, grounded=False)
    y, interior = _interior(x, strips, t, d, er, n)
    nx = 2 * len(x) - 1
    empty = interior.shape[0] - 2 * nx
    a = interior + block_diag([bottom, csr_matrix((empty, empty)), top], format="csr")
    xx, yy = np.meshgrid(_nodes(x), y)
    metal = np.column_stack(
        [((xx >= lo - 1e-12) & (xx <= hi + 1e-12) & (yy <= t + 1e-12)).ravel() for lo, hi in strips]
    )
    v = metal.astype(float)
    free = ~metal.any(axis=1)
    rhs = -(a @ v)[free]
    try:
        v[free] = splu(a[free][:, free].tocsc(), permc_spec="MMD_AT_PLUS_A").solve(rhs)
    except RuntimeError as exc:
        raise ArithmeticError("Surface dielectric solve failed") from exc
    flux = a @ v
    q = metal.T @ flux
    # Net electrode charge returns through the lower grounded stack.
    err = max(
        abs(flux[free]).max(),
        abs(q.sum(axis=0) - (bottom @ v[:nx]).sum(axis=0)).max(),
        abs(q - q.T).max(),
        abs(q - v.T @ flux).max(),
    ) / np.min(q.diagonal())
    if not np.isfinite(q).all() or np.linalg.eigvalsh(q).min() <= 0 or not 0 <= err < 1e-7:
        raise ArithmeticError("Surface dielectric charge or energy residual")
    result = (q + q.T) * (epsilon_0 / 2)
    result.flags.writeable = False
    return result, float(err)


def loaded(stack, piece, coating, n, extent):
    def compute(widths, gap=None):
        return _coated(
            widths, gap, stack.thickness_mm, coating.thickness_mm, coating.er, stack.lower, n, extent
        )

    a, b = piece.widths_mm
    if isinstance(piece, Pair):
        cap, err = compute(tuple(sorted((a, b))), piece.gap_mm)
        return (cap if a <= b else cap[::-1, ::-1]), err
    first = compute((a if piece.lengths[0] else b,))
    second = compute((b,)) if all(piece.lengths) and a != b else first
    return np.diag([first[0][0, 0], second[0][0, 0]]), max(first[1], second[1])
