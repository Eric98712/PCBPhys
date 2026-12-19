"""Victim RC transfer as an affine quotient in far capacitance (pF)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..si.network import modal_network, single_ended
from ..si.time import Grid, _integrate

# Numerical screening only. The analytical chord estimate is in exact arithmetic.
PAD = 5e-12


def closest(base, slope, lo, hi):
    """Minimum |base + slope*C| on a real segment, independently per frequency."""
    point = np.divide(
        -(base * slope.conj()).real,
        np.abs(slope) ** 2,
        out=np.full(base.shape, lo, dtype=float),
        where=slope != 0,
    )
    return np.abs(base + slope * np.clip(point, lo, hi))


@dataclass(frozen=True)
class Transfer:
    freq: np.ndarray
    intercept: np.ndarray
    slope: np.ndarray
    a: np.ndarray
    b: np.ndarray
    determinant_floor: float
    weights: np.ndarray
    n: int

    def response(self, pf):
        return (self.intercept + self.slope * pf) / (self.a + self.b * pf)

    def wave(self, pf, grid: Grid):
        return _integrate(self.response(pf), self.freq, grid, self.n)

    def residual(self, lo, hi):
        """Uniform voltage chord residual per incident volt, both loaded terminals."""
        ends = np.abs((self.a + lo * self.b) * (self.a + hi * self.b))
        middle = closest(self.a, self.b, lo, hi)
        return float((hi - lo) ** 2 / 4 * np.sum(self.weights / (ends * middle)) + PAD)


def make_transfer(lines, job, grid, lo, hi, *, half=False):
    """Assemble from the physical four-port. Keep the joint determinant intact."""
    n = grid.nfft // (2 if half else 1)
    bins = int(grid.bandwidth_hz * grid.dt_s * n)
    f = np.arange(bins + 1) / (grid.dt_s * n)
    s = single_ended(modal_network(lines, f, job.reference_ohm, job.loss))
    rn, rf = s[:, 1, 1], s[:, 3, 3]
    nf, fn = s[:, 1, 3], s[:, 3, 1]
    near, far = s[:, 1, 0], s[:, 3, 0]
    ref, load = job.reference_ohm, job.victim
    omega = 2 * np.pi * f
    y1 = ref * 1j * omega * 1e-12
    yn = ref / load.near.resistance_ohm + y1 * load.near.capacitance_pf
    gn = (1 - yn) / (1 + yn)
    y0 = ref / load.far.resistance_ohm

    # Multiply the joint equation by (1 + y0 + y1*C). Both numerators
    # and their common denominator are now affine in the same real C.
    p = 1 - rn * gn
    q = p * rf + nf * fn * gn
    a = p - q + (p + q) * y0
    b = (p + q) * y1
    scale = np.abs(1 + y0 + y1 * hi)
    # This lower screen covers every C in [lo, hi], not just the endpoints.
    floor = float(np.min(closest(a, b, lo, hi) / scale))
    if not np.isfinite(floor) or floor < 1e-7:
        raise ArithmeticError("Unresolved victim determinant over the requested capacitances")
    u = (1 + gn) * near
    v = (1 + gn) * (nf * far - rf * near)
    alpha = np.stack([u + v + (u - v) * y0, 2 * (p * far + fn * gn * near)])
    beta = np.stack([(u - v) * y1, np.zeros_like(f)])
    # For H=(alpha+beta*C)/(a+b*C), the absolute chord residual is
    # |b*(alpha*b-beta*a)*(C-lo)*(C-hi)/(D(lo)*D(C)*D(hi))|.
    # A real Fourier pair gives a factor 2 and subtracting the pretrigger
    # integral gives another 2. The DC ramp does not depend on C.
    w = np.zeros_like(f)
    w[1:] = 4 * np.exp(-0.5 * (omega[1:] * grid.sigma_s) ** 2) / (omega[1:] * n * grid.dt_s)
    weights = np.max(abs(b * (alpha * b - beta * a)), axis=0) * w
    if not np.all(np.isfinite(weights)) or not np.all(np.isfinite(alpha)):
        raise ArithmeticError("Nonfinite capacitance response")
    return Transfer(f, alpha, beta, a, b, floor, weights, n)
