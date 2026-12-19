"""Rectangular parallel-plate cavity with area-averaged ports and magnetic edges.

Convention exp(+j*w*t). The zero mode is kept as a KCL equation. Expanding
the high spatial modes once per layout avoids a frequency-by-mode tensor.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from math import ceil, pi

import numpy as np
from scipy.constants import epsilon_0, mu_0

from .schema import PdnTask, Plane

ORDER = 5
MAX_LOW_MODES = 2048


class Unsupported(ValueError):
    """The input is well formed but the plane-pair approximation cannot be used."""

    def __init__(self, reason, detail):
        self.reason = reason
        super().__init__(detail)


def sheet(plane: Plane, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Loop series impedance per square and dielectric admittance per square metre."""
    w = 2 * pi * f
    h = 1e-3 * plane.dielectric_mm
    rho = plane.rho_ohm_m
    gamma = np.sqrt(1j * w * mu_0 / rho)
    z = 1j * w * mu_0 * h
    for thickness in plane.copper_um:
        # Diffusion into the conductor from the face adjacent to the gap.
        z += rho * gamma / np.tanh(gamma * (1e-6 * thickness))
    y = w * (1j + plane.tan_delta) * (epsilon_0 * plane.er / h)
    return z, y


def terminations(job: PdnTask, f: np.ndarray) -> np.ndarray:
    y = np.zeros((len(f), len(job.ports)), complex)
    idx = {p.id: i for i, p in enumerate(job.ports)}
    jw = 2j * pi * f
    for part in job.shunts:
        z = part.r_mohm * 1e-3 + jw * (part.l_nh * 1e-9)
        if part.c_nf is not None:
            z += 1 / (jw * (part.c_nf * 1e-9))
        y[:, idx[part.port]] += 1 / z
    return y


def _axis(span, centres, widths, highest):
    n = np.arange(highest + 1)
    basis = np.cos(np.outer(centres / span, pi * n)) * np.sinc(np.outer(widths / (2 * span), n))
    basis[:, 1:] *= np.sqrt(2)
    return basis, (pi * n / span) ** 2


@dataclass(frozen=True)
class Expansion:
    area: float
    nx: int
    ny: int
    pairs: tuple
    low_k2: np.ndarray
    low_weights: np.ndarray
    moments: np.ndarray
    high_diagonal: np.ndarray
    cutoff: float
    first_omitted: float
    omitted_energy: np.ndarray

    def spread(self, z, y):
        """Non-uniform part, plus u with |exact_ij - computed_ij| <= u_i*u_j.

        This estimates spatial truncation and series expansion only. It
        excludes material, geometry, frequency sampling and roundoff errors.
        """
        a = z * y
        ratio = np.abs(a) / self.cutoff
        if ratio.max() >= 0.05 or np.max(np.abs(a)) >= self.first_omitted:
            raise Unsupported("frequency_range", "Rebuild the spatial expansion for this frequency band")
        weights = self.moments[-1][None, :]
        for moment in self.moments[-2::-1]:
            weights = moment - (a / self.cutoff)[:, None] * weights
        if self.low_k2.size:
            resolvent = 1 / (self.low_k2[None, :] + a[:, None])
            weights += np.einsum("fm,mp->fp", resolvent, self.low_weights)
        weights *= z[:, None]
        i, j = self.pairs
        n = len(self.omitted_energy)
        spread = np.empty((len(z), n, n), complex)
        spread[:, i, j] = weights
        spread[:, j, i] = weights

        tail = self.omitted_energy / (self.first_omitted - np.abs(a))[:, None]
        series = self.high_diagonal * (ratio**ORDER / (1 - ratio))[:, None]
        u = np.sqrt(np.abs(z)[:, None] * (tail + series))
        return spread, u


def _moments(px, py, k2, high, cutoff):
    inv = np.divide(1.0, k2, out=np.zeros_like(k2), where=high)
    kernel = inv.copy()
    out = np.empty((ORDER, len(px)))
    for i in range(ORDER):
        out[i] = np.einsum("pn,pn->p", px @ kernel, py)
        if i + 1 < ORDER:
            kernel *= inv
            kernel *= cutoff
    return out


@lru_cache(maxsize=16)
def _expand(size_mm, rectangles, highest, cutoff) -> Expansion:
    a, b = (s * 1e-3 for s in size_mm)
    x, y, w, h = (np.array(rectangles) * 1e-3).T
    nx, ny = (max(1, ceil(highest * (d / max(a, b)))) for d in (a, b))
    px, kx2 = _axis(a, x, w, nx)
    py, ky2 = _axis(b, y, h, ny)
    k2 = kx2[:, None] + ky2[None, :]
    omitted = min(((nx + 1) * pi / a) ** 2, ((ny + 1) * pi / b) ** 2)
    if cutoff >= omitted:
        raise Unsupported("modal_budget", "Increase modes or reduce stop_hz for the dynamic spectrum")
    low = (k2 > 0) & (k2 <= cutoff)
    if np.count_nonzero(low) > MAX_LOW_MODES:
        raise Unsupported("modal_budget", "Too many dynamic modes. Reduce area or stop_hz")
    i, j = np.triu_indices(len(rectangles))
    area = a * b
    mx, my = np.nonzero(low)
    left, right = px[i] * px[j], py[i] * py[j]
    low_weights = (left[:, mx] * right[:, my]).T.copy() / area
    moments = _moments(left, right, k2, k2 > cutoff, cutoff) / area
    # Parseval for normalized, finite rectangular current distributions.
    energy = 1 / (w * h)
    included = (px**2).sum(axis=1) * (py**2).sum(axis=1) / area
    remainder = np.maximum(energy - included, 0) + energy * 1e-13
    low_k2 = k2[low]
    diagonal = np.maximum(moments[0, i == j], 0)
    for array in (i, j, low_k2, low_weights, moments, diagonal, remainder):
        array.flags.writeable = False
    return Expansion(
        area,
        nx,
        ny,
        (i, j),
        low_k2,
        low_weights,
        moments,
        diagonal,
        cutoff,
        omitted,
        remainder,
    )


def prepare(job: PdnTask) -> Expansion:
    p = job.plane
    h = p.dielectric_mm
    if min(p.size_mm) < h * 20 or min(min(port.size_mm) for port in job.ports) < h:
        raise Unsupported(
            "thin_gap", "Require both plane dimensions >= 20 gaps and port dimensions >= one gap"
        )
    stop = np.array([job.sweep.stop_hz])
    z, y = sheet(p, stop)
    if np.sqrt(abs(z[0] * y[0])) * h * 1e-3 > 0.3:
        raise Unsupported("thin_gap", "The electrical gap is too large for this plane-pair model")
    # A power-of-two bucket also reuses the geometry for nearby material corners.
    cutoff = 2.0 ** ceil(np.log2(max(32 * abs(z[0] * y[0]), (pi * 1000 / max(p.size_mm)) ** 2)))
    rectangles = tuple(
        (port.at_mm[0] - p.origin_mm[0], port.at_mm[1] - p.origin_mm[1], *port.size_mm)
        for port in job.ports
    )
    return _expand(tuple(p.size_mm), rectangles, job.settings.modes, cutoff)
