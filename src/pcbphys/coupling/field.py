"""Full-width two-electrode quasi-static field solve for unequal strips.

Horizontal P2 elements, vertical slab Dirichlet-to-Neumann maps. All
dielectric interfaces meet the conductor faces or extend through a ply.
Two independent unit excitations yield the complete Maxwell matrix.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache, wraps
from math import sqrt

import numpy as np
from scipy.constants import c, epsilon_0
from scipy.linalg import block_diag, solve

from ..core import current
from ..si.analysis import _cached
from ..si.section import _graded, _modes, _nodes
from .schema import Pair


def _field_cache(name):
    """Keep field results and cache inspection local to the selected numerical backend."""

    def decorate(function):
        reference = lru_cache(maxsize=192)(function)

        def selected():
            core = current()
            return reference if core is None else getattr(core.field, name)

        @wraps(function)
        def dispatch(*args, **kwargs):
            return selected()(*args, **kwargs)

        dispatch.cache_info = lambda: selected().cache_info()
        dispatch.cache_clear = lambda: selected().cache_clear()
        return dispatch

    return decorate


def _mesh(x1, x2, gap, n, extent):
    """Edges run from the left truncation wall to the right one."""

    def both(span, left, right):
        a = _graded(span / 2, left, n)
        b = _graded(span / 2, right, n)
        return np.r_[a, span - b[-2::-1]]

    outer1, outer2 = min(1.0, x1 / 2), min(1.0, x2 / 2)
    inner1, inner2 = min(outer1, gap / 2), min(outer2, gap / 2)
    a = -_graded(extent, outer1, n)[::-1]
    b = both(x1, outer1, inner1)
    d = x1 + both(gap, inner1, inner2)
    e = x1 + gap + both(x2, inner2, outer2)
    f = x1 + gap + x2 + _graded(extent, outer2, n)
    edges = np.r_[a[:-1], b[:-1], d[:-1], e[:-1], f]
    if not np.all(np.diff(edges) > 0):
        raise ArithmeticError("Unresolved asymmetric mesh")
    return edges, np.cumsum([len(z) - 1 for z in (a, b, d, e)])


@dataclass(frozen=True)
class _Walls:
    even: np.ndarray
    odd: np.ndarray
    baseline: np.ndarray
    direct: np.ndarray


def _walls(edges, bounds, t):
    a, b, d, e = bounds
    nodes = _nodes(edges)
    electrodes = np.zeros((len(nodes), 2))
    electrodes[2 * a : 2 * b + 1, 0] = 1
    electrodes[2 * d : 2 * e + 1, 1] = 1
    free = ~electrodes.any(axis=1)
    base = np.clip((nodes[free] - edges[b]) / (edges[d] - edges[b]), 0, 1)
    # A linear potential between conductors plus a constant on either far
    # side. Subtraction leaves zero Dirichlet data on all vertical metal walls.
    baseline = np.column_stack((1 - base, base))
    direct = t / (edges[d] - edges[b]) * np.array([[1.0, -1.0], [-1.0, 1.0]])
    if t:
        regions = (
            _modes(edges[: a + 1], False, True),
            _modes(edges[b : d + 1], True, True),
            _modes(edges[e:], True, False),
        )
        normal = block_diag(*(m.admittance(t / 2, grounded=False) for m in regions))
        diff = block_diag(*(m.admittance(t / 2, grounded=True) for m in regions))
    else:
        normal = diff = np.zeros((int(free.sum()),) * 2)
    return electrodes, free, _Walls(normal, diff, baseline, direct)


def _solve(bottom, top, wall_er, t, electrodes, free, walls):
    block = np.ix_(free, free)
    total = bottom + top
    even = 2 * wall_er * walls.even
    odd = 2 * wall_er * walls.odd
    direct = wall_er * walls.direct
    h = total[block] + even
    rhs = even @ walls.baseline - (total @ electrodes)[free]
    mean = electrodes.copy()
    delta = np.zeros_like(mean)
    if t:
        diff = (bottom - top) * sqrt(t)
        h = np.block([[h, diff[block]], [diff[block], t * (total[block] + odd)]])
        rhs = np.vstack((rhs, -(diff @ electrodes)[free]))
        u, v = np.split(solve(h, rhs, assume_a="pos", check_finite=False), 2)
        mean[free], delta[free] = u, v * sqrt(t)
    else:
        mean[free] = solve(h, rhs, assume_a="pos", check_finite=False)
    lo, hi = mean + delta, mean - delta
    qlo, qhi = bottom @ lo, top @ hi
    displaced = mean[free] - walls.baseline
    qgap = even @ displaced
    qdiff = odd @ delta[free]
    # C_ij = integral eps grad(phi_i).grad(phi_j) over the entire section.
    energy = lo.T @ qlo + hi.T @ qhi + displaced.T @ qgap + delta[free].T @ qdiff + direct
    charge = electrodes.T @ (qlo + qhi) - walls.baseline.T @ qgap + direct
    err = max(
        abs((qlo + qhi)[free] + qgap).max(),
        abs(energy - charge).max(),
        abs(energy - energy.T).max(),
        abs((qlo + qhi).sum(axis=0) - charge.sum(axis=0)).max(),
    )
    if t:
        err = max(err, abs((qlo - qhi)[free] + qdiff).max())
    if not np.isfinite(energy).all() or np.min(np.diag(energy)) <= 0:
        raise ArithmeticError("Invalid field energy")
    residual = float(err / np.min(np.diag(energy)))
    if not residual < 1e-7:
        raise ArithmeticError("Charge and interface residual for unequal strips")
    return epsilon_0 * (energy + energy.T) / 2, residual


@_field_cache("asymmetric")
def _asymmetric(width_a, width_b, gap, copper, lower, upper, wall, n, extent):
    unit = min(sum(h for h, _ in s) for s in (lower, upper) if s)
    t = copper / unit
    edges, bounds = _mesh(width_a / unit, width_b / unit, gap / unit, n, extent)
    modes = _modes(edges, False, False)
    faces = _walls(edges, bounds, t)

    def y(plies, vacuum):
        if not plies:
            return modes.admittance(extent, grounded=False)
        if vacuum:
            return modes.admittance(sum(h for h, _ in plies) / unit, grounded=True)
        return modes.grounded_stack([(h / unit, e) for h, e in plies])

    c0, r0 = _solve(y(lower, True), y(upper, True), 1.0, t, *faces)
    cap, r = _solve(y(lower, False), y(upper, False), wall, t, *faces)
    for a in (c0, cap):
        a.flags.writeable = False
    return c0, cap, max(r0, r)


@dataclass(frozen=True)
class Field:
    vacuum: np.ndarray
    cap: np.ndarray
    ind: np.ndarray
    residual: float


def field(stack, piece, n, extent, coating=None):
    """Memoize by physical section, never length, drive, or sweep."""

    def symmetric(w, gap):
        f = _cached(
            stack.kind,
            w,
            gap,
            stack.height_mm,
            stack.thickness_mm,
            stack.er,
            n,
            extent,
            stack.lower,
            stack.upper,
            stack.side_er,
        )
        d = f.diagnostics
        return (
            f.c0_f_m,
            f.c_f_m,
            max(d[k] for k in ("charge_balance_rel", "energy_charge_rel", "interface_residual_rel")),
        )

    core = current()
    a, b = piece.widths_mm
    if isinstance(piece, Pair):
        if a == b:
            vacuum, cap, residual = symmetric(a, piece.gap_mm)
        else:
            vacuum, cap, residual = _asymmetric(
                min(a, b),
                max(a, b),
                piece.gap_mm,
                stack.thickness_mm,
                stack.lower,
                stack.upper,
                stack.wall_er,
                n,
                extent,
            )
            if a > b:
                vacuum, cap = vacuum[::-1, ::-1], cap[::-1, ::-1]
    else:
        # The through channel has no extent. Reuse the other width to avoid
        # inventing properties for an absent line or solving a phantom field.
        first = symmetric(a if piece.lengths[0] else b, None)
        second = symmetric(b, None) if all(piece.lengths) and a != b else first
        vacuum, cap = (np.diag([first[i][0, 0], second[i][0, 0]]) for i in (0, 1))
        residual = max(first[2], second[2])

    if coating is not None and coating.er != 1:
        from .coating import loaded

        cap, err = loaded(stack, piece, coating, n, extent)
        residual = max(residual, err)

    if core is not None:
        return Field(vacuum, cap, core.field.inductance(vacuum, cap), residual)

    for mat in (vacuum, cap):
        if (
            not np.isfinite(mat).all()
            or np.linalg.eigvalsh(mat)[0] <= 0
            or mat[0, 1] > min(mat.diagonal()) * 1e-8
        ):
            raise ArithmeticError("Nonphysical Maxwell matrix")
    ind = np.linalg.inv(vacuum) / (c * c)
    return Field(vacuum, cap, (ind + ind.T) / 2, residual)
