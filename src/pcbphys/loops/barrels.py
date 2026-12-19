"""Uniform vertical barrel group, unit forward current with bonded returns.

Orthogonal angular Galerkin basis on circular boundaries. Analytic logarithmic
interaction blocks, no wire-centre approximation or empirical pH corrections.
This section excludes plane entry/exit, end fringing, pads and capacitance.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.constants import mu_0
from scipy.special import comb

from .schema import Via

FACTOR = mu_0 * 1e6 / (2 * np.pi)


def _wires(spec: Via, aperture=False):
    barrels = [spec.signal, *spec.returns]
    centers = np.array([complex(b.x_mm, b.y_mm) for b in barrels])
    radii = np.array([b.radius_mm for b in barrels], float)
    if aperture:
        if not spec.antipad_radius_mm:
            raise ValueError("An alternative source aperture must be specified")
        radii[0] = spec.antipad_radius_mm
    return centers, radii


def span_mm(spec: Via):
    return _span_screen(spec)[0]


def screen(spec: Via):
    return _span_screen(spec)[1]


def _span_screen(spec):
    """Check both boundaries once using the larger signal radius for clearance."""
    if not spec.returns:
        return max(
            spec.height_mm, 2 * (spec.antipad_radius_mm or spec.signal.radius_mm)
        ), "no_return_conductor"
    return _cached_span(
        spec.height_mm,
        spec.antipad_radius_mm,
        tuple((b.x_mm, b.y_mm, b.radius_mm) for b in [spec.signal, *spec.returns]),
    )


@lru_cache(maxsize=512)
def _cached_span(height, aperture, wires):
    z = np.array([complex(x, y) for x, y, _ in wires])
    r = np.array([v[2] for v in wires])
    smallest = r.min()
    if aperture is not None:
        r[0] = aperture
    dist = abs(z[:, None] - z)
    span = float(max(height, np.max(dist + r[:, None] + r)))
    i, j = np.triu_indices(len(z), 1)
    clearance = dist[i, j] - r[i] - r[j]
    if np.any(clearance <= 0):
        return span, "antipad_intersects_return"
    if np.min(clearance / np.minimum(r[i], r[j])) < 0.1:
        return span, "barrels_too_close"
    if span / smallest > 1e4:
        return span, "unsupported_via_proportions"
    return span, None


def pair_exact_nh(spec: Via, aperture=False):
    """Bipolar coordinates, radius convention identical for unequal cylinders."""
    z, r = _wires(spec, aperture)
    if len(z) != 2:
        raise ValueError("Exactly two cylinders required")
    u = (abs(z[0] - z[1]) ** 2 - r @ r) / (2 * r[0] * r[1])
    if u <= 1:
        raise ValueError("Cylinders must be disjoint")
    return float(FACTOR * spec.height_mm * np.arccosh(u))


@lru_cache(maxsize=32)
def _harmonics(order):
    # Normalized basis [1,sqrt(2) cos n theta,sqrt(2) sin n theta].
    indices = np.arange(1, order + 1)
    m = np.r_[0, indices, indices]
    a = np.r_[1, np.ones(order) / np.sqrt(2), 1j * np.ones(order) / np.sqrt(2)]
    total = m[:, None] + m
    factor = comb(total, m[None, :]) * a[:, None] * a / np.maximum(1, total)
    return m, factor


def _matrix(z, r, order, scale):
    m, factor = _harmonics(order)
    block = len(m)
    op = np.zeros((block * len(z),) * 2)
    for i, zi in enumerate(z):
        a = slice(block * i, block * (i + 1))
        np.fill_diagonal(op[a, a][1:, 1:], 0.5 / m[1:])
        op[block * i, block * i] = np.log(scale / r[i])
        for j in range(i):
            b = slice(block * j, block * (j + 1))
            d = zi - z[j]
            array = np.real(factor * ((-r[i] / d) ** m[:, None]) * ((r[j] / d) ** m[None, :]))
            array[0, 0] = np.log(scale / abs(d))
            op[a, b] = array
            op[b, a] = array.T
    return op


@lru_cache(maxsize=32)
def _angular_samples(order):
    modes = np.arange(1, order + 1)
    count = max(128, 8 * order)
    angles = 2 * np.pi * (np.arange(count) + 0.25) / count
    phase = np.exp(1j * angles)
    return modes, angles, phase, np.exp(-1j * modes[:, None] * angles)


def _boundary(z, r, coeff, scale, volts):
    """Independent pointwise boundary evaluation, including neglected harmonics."""
    order = (coeff.shape[1] - 1) // 2
    modes, angles, phase, angular_basis = _angular_samples(order)
    points = (z - z[0])[:, None] + r[:, None] * phase
    potential = np.zeros(points.shape)
    q = (coeff[:, 1 : order + 1] + 1j * coeff[:, order + 1 :]) / np.sqrt(2)
    polynomial = np.zeros((len(z), order + 1), dtype=complex)
    polynomial[:, 1:] = q / modes
    for j in range(len(z)):
        distance = points - (z[j] - z[0])
        contribution = coeff[j, 0] * np.log(scale / abs(distance))
        # Horner for the multipole expansion of -log of distance.
        potential += contribution + np.polynomial.polynomial.polyval(r[j] / distance, polynomial[j]).real
    err = abs(potential - volts[:, None])
    density = coeff[:, 0, None] + 2 * (q @ angular_basis).real
    return angles, density, float(err.max())


def solve_level(spec: Via, order, *, fields=False, aperture=False):
    """Constrained minimum energy. Return barrels share potential, not current."""
    span, problem = _span_screen(spec)
    if problem:
        raise ValueError("Out-of-domain via geometry")
    z, r = _wires(spec, aperture)
    scale = 2 * span
    stride = 2 * order + 1
    kernel = _matrix(z, r, order, scale)
    # Stationary density and Lagrange multipliers (constant surface potential).
    op = np.zeros((len(kernel) + 2,) * 2)
    op[:-2, :-2] = kernel
    op[-2, 0] = op[0, -2] = -1
    op[-1, stride:-2:stride] = op[stride:-2:stride, -1] = -1
    rhs = np.zeros(len(op))
    rhs[-2:] = [-1, 1]
    solution = np.linalg.solve(op, rhs)
    coeff = solution[:-2].reshape(len(z), stride)
    voltages = np.full(len(z), solution[-1])
    voltages[0] = solution[-2]
    energy = float(solution[:-2] @ kernel @ solution[:-2])
    if not np.isfinite(energy) or energy <= 0:
        raise ArithmeticError("Nonpositive magnetic energy")
    angles, density, error = _boundary(z, r, coeff, scale, voltages)
    l_nh = FACTOR * spec.height_mm * energy
    balance = float(max(abs(coeff[0, 0] - 1), abs(coeff[:, 0].sum())))
    work = float(abs(energy - (solution[-2] - solution[-1])) / energy)
    residual = float(np.max(abs(op @ solution - rhs)))
    exact = pair_exact_nh(spec, aperture) if len(z) == 2 else None
    if max(balance, work, residual) > 1e-8:
        raise ArithmeticError("Unsatisfied via energy or current constraint")
    result = {
        "section_nh": float(l_nh),
        "section_nh_per_mm": float(l_nh / spec.height_mm),
        "return_fractions": {b.id: -float(v) for b, v in zip(spec.returns, coeff[1:, 0], strict=True)},
        "order": order,
        "balance_abs": balance,
        "residual": residual,
        "energy_work_relative": work,
        "surface_relative": error / energy,
        "wrong_sign_peak": float(max(0.0, -density[0].min(), density[1:].max())),
        "pair_exact_nh": exact,
        "pair_exact_relative": abs(float(l_nh) / exact - 1) if exact is not None else None,
    }
    if fields:
        result["field"] = {
            "angle_deg": np.rad2deg(angles).tolist(),
            "signed_current_per_rad": {
                b.id: (series / (2 * np.pi)).tolist()
                for b, series in zip([spec.signal, *spec.returns], density, strict=True)
            },
        }
    return result
