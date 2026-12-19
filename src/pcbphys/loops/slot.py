"""Excess external inductance of a through-crossing rectangular aperture.

The unperturbed line is uniform in x. The two sheet current perturbations
are curls of stream functions. Minimize their free-space magnetic energy
with ground flux excluded from the aperture and the trace free to redistribute.
See docs/loop-physics.md for normalization and the truncation assumptions.
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from scipy.constants import mu_0
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator, cg

from .schema import Slot

# mu0 in nH/mm
MU = mu_0 * 1e6


@lru_cache(maxsize=64)
def _baseline(width, height, neg, pos, order):
    """Chebyshev charges with the Dirichlet Green function for a conducting slit."""
    radius = (neg + pos) / 2
    centre = (pos - neg) / 2
    n = 3 * order
    angles = (np.arange(n) + 0.5) * (np.pi / n)
    basis = np.cos(np.arange(order)[:, None] * angles)
    z = (basis[1] * width / 2 - centre + 1j * height) / radius
    root = np.sqrt(z * z - 1)
    # Inverse Joukowski map to the unit disk. Choose via the stable reciprocal.
    eta = 1 / np.where(np.abs(z + root) > 1, z + root, z - root)
    product = eta[:, None] * eta
    smooth = np.log(np.abs((radius / 2) * (1 - product) / product * (1 - eta[:, None] * eta.conj())))
    direct = np.diag(np.r_[np.log(4 / width), 0.5 / np.arange(1, order)])
    matrix = (basis @ smooth @ basis.T / n**2) + direct
    coeff = np.r_[1, np.linalg.solve(matrix[1:, 1:], -matrix[1:, 0])]
    weights = coeff @ basis / n
    per_mm = float(matrix[0] @ coeff) * MU / (2 * np.pi)
    tail = float(np.max(abs(coeff[-3:])))
    if not (
        np.all(abs(eta) < 1) and np.all(weights > 0) and abs(weights.sum() - 1) < 1e-12 and per_mm > 0
    ):
        raise ArithmeticError("Invalid straight-line reference state")
    return eta, weights, per_mm, tail


def background(spec: Slot, y: np.ndarray, order=32):
    """Cumulative return current G(y), unit current, finite-width reference strip."""
    neg, pos = spec.negative_mm, spec.positive_mm
    eta, wt, inductance, tail = _baseline(spec.width_mm, spec.height_mm, neg, pos, order)
    cosine = (2 * np.asarray(y)[:, None] - (pos - neg)) / (neg + pos)
    theta = np.arccos(np.clip(cosine, -1, 1))

    def primitive(t):
        return t + 2 * np.angle(1 - eta * np.exp(-1j * t))

    g = ((primitive(2 * np.pi - theta) - primitive(theta)) @ wt) / (2 * np.pi)
    g = np.where(y <= -neg, 0.0, np.where(y >= pos, 1.0, g))
    return g, inductance, tail


def screen(spec: Slot):
    """The mesh is designed for one fully crossing hole and separated edges."""
    h, w, neg, pos = spec.height_mm, spec.width_mm, spec.negative_mm, spec.positive_mm
    cut = spec.aperture
    if not (0.05 <= w / h <= 8 and min(neg, pos) - w / 2 >= 2 * h and max(neg, pos) / h <= 300):
        return "unsupported_strip_proportions"
    if cut is None:
        return None
    if not (0.25 <= cut.along_mm / h <= 100 and 0.5 <= cut.across_mm / h <= 150):
        return "unsupported_aperture_proportions"
    lo, hi = cut.offset_mm - cut.across_mm / 2, cut.offset_mm + cut.across_mm / 2
    if lo <= -neg or hi >= pos:
        return "open_or_split_plane"
    if min(-lo, hi) - w / 2 < 0.05 * h:
        return "aperture_not_fully_crossed"
    if min(lo + neg, pos - hi) < 0.25 * h:
        return "narrow_return_neck"
    return None


def _modes(x, symmetric=False):
    """Reuse an axis only when the complete mesh and both boundary types agree."""
    if len(x) <= 384:
        return _cached_modes(np.ascontiguousarray(x, dtype=np.float64).tobytes(), symmetric)
    return _eigenbasis(x, symmetric)


@lru_cache(maxsize=12)
def _cached_modes(axis, symmetric):
    values = _eigenbasis(np.frombuffer(axis, dtype=np.float64), symmetric)
    for array in values:
        array.flags.writeable = False
    return values


def _eigenbasis(x, symmetric):
    """Return MV and V, with V.T M V = I on the active nodes."""
    d = np.diff(x)
    if not np.all(d > 0):
        raise ArithmeticError("Collapsed aperture grid")
    mass = np.diag(np.r_[d, 0] + np.r_[0, d]) / 3 + (np.diag(d, 1) + np.diag(d, -1)) / 6
    stiff = np.diag(np.r_[1 / d, 0] + np.r_[0, 1 / d]) - np.diag(1 / d, 1) - np.diag(1 / d, -1)
    active = slice(0 if symmetric else 1, -1)
    w, v = eigh(stiff[active, active], mass[active, active], driver="gvd", check_finite=False)
    if w[0] <= 0:
        raise ArithmeticError("Unresolved low spatial modes")
    padded = np.pad(v, ((0 if symmetric else 1, 1), (0, 0)))
    return mass[:, active] @ v, np.sqrt(w), padded


def _graded(length: float, knee: float, n: int):
    """Quadratic grading at an edge followed by a geometric tail."""
    first = min(length, knee)
    s = first * (np.arange(n + 1) / n) ** 2
    if first >= length:
        return s
    extra = max(1, math.ceil(n * math.log(length / first) / 2))
    return np.r_[s, np.geomspace(first, length, extra + 1)[1:]]


def _grid(spec, order, extra, limit=None):
    h, w = spec.height_mm, spec.width_mm
    a = spec.aperture.along_mm / 2
    lo = spec.aperture.offset_mm - spec.aperture.across_mm / 2
    hi = spec.aperture.offset_mm + spec.aperture.across_mm / 2
    neg, pos = spec.negative_mm, spec.positive_mm
    span = max(2 * a, hi - lo, 4 * h)
    outer = extra * span
    knee = min(max(a, h), span / 2)
    x = np.r_[a - _graded(a, knee, order)[::-1], a + _graded(outer, knee, order)[1:]]
    if limit and a < limit < x[-1]:
        # A separate trial restricts the perturbation around a known feature.
        near = np.argmin(abs(x - limit))
        if abs(x[near] - limit) < 1e-5 * h:
            x[near] = limit
        else:
            x = np.sort(np.r_[x, limit])
    parts = [-neg - _graded(outer, knee, order)[::-1]]
    for left, right in [(-neg, lo), (lo, -w / 2), (-w / 2, w / 2), (w / 2, hi), (hi, pos)]:
        n = order if left != -w / 2 else max(3, order // 2)
        d = _graded((right - left) / 2, 2 * h, n)
        parts.extend([left + d[1:], right - d[-2::-1]])
    parts.append(pos + _graded(outer, knee, order)[1:])
    y = np.concatenate(parts)
    return x, y, a, lo, hi


def _minimize(op, rhs, precondition):
    dim = (len(rhs),) * 2
    steps = 0

    def count(_):
        nonlocal steps
        steps += 1

    sol, info = cg(
        LinearOperator(dim, matvec=op, dtype=float),
        rhs,
        M=LinearOperator(dim, matvec=precondition, dtype=float),
        rtol=2e-9,
        atol=0,
        maxiter=1500,
        callback=count,
    )
    residual = float(np.linalg.norm(op(sol) - rhs) / max(np.linalg.norm(rhs), 1e-25))
    if info or not residual < 1e-7:
        raise ArithmeticError("Aperture solve did not reach the residual tolerance")
    return sol, steps, residual


def solve_level(spec: Slot, order, extent=3.0, *, fields=False, limit=None, frozen_trace=False):
    """One controlled discretization. Solve half in x by reflection symmetry."""
    if screen(spec):
        raise ValueError("Out-of-domain slot geometry")
    if spec.aperture is None:
        _, lp, tail = background(spec, np.array([0.0]))
        return {
            "excess_nh": 0.0,
            "negative_fraction": None,
            "positive_fraction": None,
            "straight_nh_per_mm": lp,
            "charge_tail": tail,
            "order": order,
            "extent": extent,
            "iterations": 0,
            "residual": 0.0,
            "degrees": 0,
        }
    x, y, a, lo, hi = _grid(spec, order, extent, limit)
    tol = 1e-8 * spec.height_mm
    ax, kx, vx = _modes(x, True)
    by, ky, vy = _modes(y)
    wave = np.hypot(kx[:, None], ky)
    cross = wave * np.exp(-wave * spec.height_mm)
    inside = (y > -spec.negative_mm + tol) & (y < spec.positive_mm - tol)
    y = y[inside]
    by = by[inside]
    trace = abs(y) < spec.width_mm / 2 - tol
    active = x < (min(x[-1], limit) if limit else x[-1]) - tol
    x = x[active]
    ax = ax[active]
    g, lp, tail = background(spec, y)
    ay = by[trace]
    slot = (x[:, None] <= a + tol) & (y[None, :] >= lo - tol) & (y[None, :] <= hi + tol)
    free = ~slot
    ground_count = int(free.sum())
    trace_shape = (len(x), 0 if frozen_trace else int(trace.sum()))
    size = ground_count + math.prod(trace_shape) + 1
    ones = slot.astype(float)

    def operator(ground, signal):
        ga = ax.T @ ground @ by
        if frozen_trace:
            return ax @ (wave * ga) @ by.T, np.empty(trace_shape)
        sa = ax.T @ signal @ ay
        return ax @ (wave * ga + cross * sa) @ by.T, ax @ (cross * ga + wave * sa) @ ay.T

    def project(ground, signal):
        return np.concatenate([ground[free], signal.ravel(), [-ground[slot].sum()]])

    def lift(vec):
        ground = -vec[-1] * ones
        ground[free] = vec[:ground_count]
        return ground, vec[ground_count:-1].reshape(trace_shape)

    def apply(vec):
        return project(*operator(*lift(vec)))

    # Apply a restricted inverse of each uncoupled full sheet. On the full
    # mesh (MV |k| V.T M)^-1 = V |k|^-1 V.T. The slot constant has one dual
    # residual, distributed uniformly over constrained nodes. The transpose
    # averages it back. This keeps the preconditioner symmetric positive
    # definite. The coupled energy operator is unchanged.
    vx, vy = vx[active], vy[inside]
    vs = vy[trace]
    inverse = 1.0 / wave
    nslot = int(slot.sum())
    zero = np.zeros(trace_shape)

    def precondition(residual):
        ground, signal = lift(residual)
        ground[slot] /= nslot

        def invert(sheet, basis):
            return vx @ ((vx.T @ sheet @ basis) * inverse) @ basis.T

        g = invert(ground, vy)
        s = zero if frozen_trace else invert(signal, vs)
        projected = project(g, s)
        projected[-1] /= nslot
        return projected

    # Constant in the slot is a free variable. Its stationarity is the zero
    # net flux condition; fixing it to half the current is generally wrong.
    initial = ones * (g - 0.5)
    rhs = -project(*operator(initial, zero))
    solution, count, residual = _minimize(apply, rhs, precondition)
    ground, signal = lift(solution)
    ground += initial
    qg, qt = operator(ground, signal)
    # Energy form for two faces times two half-domains in x. SI length is mm.
    excess = float(MU * ((ground * qg).sum() + (signal * qt).sum()))
    work = float(MU * (initial * qg).sum())
    fraction = 0.5 + float(solution[-1])
    difference = abs(work - excess) / max(excess, 1e-30)
    if not (excess > 0 and 0 < fraction < 1 and difference < 2e-6):
        raise ArithmeticError("Invalid slot energy, charge balance or return split")
    out = {
        "excess_nh": excess,
        "negative_fraction": fraction,
        "positive_fraction": 1 - fraction,
        "straight_nh_per_mm": lp,
        "charge_tail": tail,
        "order": order,
        "extent": extent,
        "iterations": count,
        "degrees": size,
        "residual": residual,
        "energy_work_relative": difference,
        "max_signal_stream_change": float(abs(signal).max()) if signal.size else 0.0,
    }
    if fields:
        # Restore the prescribed zero perturbation at physical edges and x cutoff.
        last = min(a + extent * max(2 * a, hi - lo, 4 * spec.height_mm), limit or math.inf)
        cumulative = g[None, :] - ground
        y = np.r_[-spec.negative_mm, y, spec.positive_mm]
        perturb = np.zeros_like(ground)
        if not frozen_trace:
            perturb[:, trace] = signal
        full_g = np.r_[0.0, g, 1.0]
        full = np.vstack((np.column_stack((np.zeros(len(x)), cumulative, np.ones(len(x)))), full_g))
        out["field"] = {
            "symmetry": "even_stream_about_slot_x",
            "x_mm": np.r_[x, last].tolist(),
            "y_mm": y.tolist(),
            "baseline_return_cumulative": full_g.tolist(),
            "return_cumulative": full.tolist(),
            "signal_stream_change": np.pad(perturb, ((0, 1), (1, 1))).tolist(),
        }
    return out
