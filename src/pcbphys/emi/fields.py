"""Exact segment integration in the far-zone approximation, exp(+j omega t)."""

import numpy as np
from scipy.special import spherical_jn

from ..bounce.polynomial import split
from ..core import current

C = 299792458.0
ETA = 376.730313668


def periodic_rms(wave, f):
    """Integrate polynomial times exp(-jwt), with no sampling rate or FFT aliases."""
    t = np.array([p.time_ns for p in wave.points])
    order = np.rint(np.asarray(f) * t[-1] * 1e-9)
    # A constant current contributes to DC only. Removing it before
    # integration prevents cancellation noise at small ripple levels.
    polynomial = split(wave, t)
    polynomial[:, 0] -= wave.points[0].current_a
    if core := current():
        return core.transients.spectrum(t, polynomial, order)
    dt = np.diff(t) / t[-1]
    # Coefficients of 1,u,u²,u³ in shifted Legendre polynomials P_l(2u-1).
    legendre = np.array(
        [[1, 0, 0, 0], [0.5, 0.5, 0, 0], [1 / 3, 0.5, 1 / 6, 0], [0.25, 0.45, 0.25, 0.05]]
    )
    a = (polynomial @ legendre) * np.array([1, -1j, -1, 1j]) * dt[:, None]
    result = np.empty(len(order), complex)
    for start in range(0, len(order), 32):
        n = order[start : start + 32, None]
        x = np.pi * n * dt
        phase = np.exp(-1j * np.pi * n * ((t[:-1] + t[1:]) / t[-1]))
        integral = sum(a[:, j] * spherical_jn(j, x) for j in range(4))
        result[start : start + 32] = np.sqrt(2) * (phase * integral).sum(axis=1)
    return result


def phasors(drive, f):
    if drive.kind == "periodic":
        return periodic_rms(drive.waveform, f)
    return np.array([p.rms_a * np.exp(1j * np.deg2rad(p.phase_deg)) for p in drive.values])


def centre(path):
    return (path.min(axis=0) + path.max(axis=0)) / 2


def radiation(path, observer, f):
    """XYZ vector per RMS ampere, in V/m/A. Analytic integral of uniform current."""
    origin = centre(path)
    vector = (observer - origin) * 1e-3
    r = np.linalg.norm(vector)
    direction = vector / r
    k = 2 * np.pi / C * f
    p = (path - origin) * 1e-3
    dl = np.diff(p, axis=0)
    mid = (p[1:] + p[:-1]) / 2
    out = np.empty((len(f), 3), complex)
    for start in range(0, len(f), 128):
        b = k[start : start + 128, None]
        weights = np.exp(1j * b * (mid @ direction)) * np.sinc(b * (dl @ direction) / (2 * np.pi))
        if np.array_equal(path[0], path[-1]):
            weights -= 1
        integral = weights @ dl
        transverse = integral - (integral @ direction)[:, None] * direction
        out[start : start + 128] = -1j * ETA * b * np.exp(-1j * b * r) / (4 * np.pi * r) * transverse
    return out
