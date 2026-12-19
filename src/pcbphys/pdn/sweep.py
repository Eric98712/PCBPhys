"""Frequency sampling and local peak search; never claims a continuous-band proof."""

from __future__ import annotations

from dataclasses import dataclass
from math import ceil, log10, pi

import numpy as np
from scipy.constants import c, epsilon_0

from .cavity import Expansion, Unsupported
from .network import evaluate
from .schema import PdnTask, Probe

MAX_POINTS = 24576


def target(probe: Probe, f: np.ndarray) -> np.ndarray:
    """Return positive target values in milliohms, interpolated log-log."""
    curve = probe.target_mohm
    if curve is None:
        return np.full_like(f, probe.budget_mv / probe.step_a, dtype=float)
    if isinstance(curve, float):
        return np.full_like(f, curve, dtype=float)
    # Subtracting two absolute log frequencies loses digits for closely
    # spaced knots. Work in the relative frequency of the current interval.
    hz = np.array([p.hz for p in curve])
    values = np.array([p.mohm for p in curve])
    x = np.clip(f, hz[0], hz[-1])
    j = np.searchsorted(hz, x).clip(1, len(hz) - 1)
    lo, hi = hz[j - 1], hz[j]
    t = np.log1p((x - lo) / lo) / np.log1p((hi - lo) / lo)
    a, b = values[j - 1], values[j]
    return np.where(x == hi, b, a * np.exp(t * np.log(b / a)))


def _uniform_resonances(job, area):
    """Seed loaded antiresonances of the lossless, equipotential-plane limit.

    Magnetically coupled spatial modes and losses remain in the actual solve.
    This cheap generalized eigenproblem supplies frequencies, never impedances.
    """
    plane = job.plane
    c0 = epsilon_0 * plane.er * area / (plane.dielectric_mm * 1e-3)
    ports = []
    source = 0.0
    for branch in job.shunts:
        if branch.kind == "source":
            if branch.l_nh:
                source += 1e9 / branch.l_nh
        elif not branch.l_nh:
            c0 += branch.c_nf * 1e-9
        else:
            ports.append((1e9 / branch.l_nh, branch.c_nf * 1e-9))
    if not (source or ports):
        return []
    # Inverse-inductance Laplacian in capacitance-normalized node coordinates.
    matrix = np.zeros((len(ports) + 1,) * 2)
    matrix[0, 0] = (source + sum(k for k, _ in ports)) / c0
    for i, (k, cap) in enumerate(ports, 1):
        matrix[i, i] = k / cap
        matrix[0, i] = matrix[i, 0] = -k / (cap * c0) ** 0.5
    try:
        roots = np.linalg.eigvalsh(matrix)
    except np.linalg.LinAlgError as exc:
        raise Unsupported("frequency_seeds", "Could not locate seed resonances") from exc
    if not source:
        roots = roots[1:]  # floating common potential
    return np.sqrt(roots[roots > 0]) / (2 * pi)


def _initial(job: PdnTask, expansion: Expansion) -> np.ndarray:
    sweep = job.sweep
    lo, hi = sweep.start_hz, sweep.stop_hz
    count = max(8, ceil(log10(hi / lo) * sweep.points_per_decade))
    seeds = list(np.geomspace(lo, hi, 1 + count))
    for probe in job.probes:
        if isinstance(probe.target_mohm, list):
            seeds.extend(p.hz for p in probe.target_mohm if lo < p.hz < hi)
    resonances = list(c * np.sqrt(expansion.low_k2 / job.plane.er) / (2 * pi))
    resonances.extend(_uniform_resonances(job, expansion.area))
    for branch in job.shunts:
        if branch.c_nf is not None and branch.l_nh:
            resonances.append(1e9 / (2 * pi * (branch.c_nf * branch.l_nh) ** 0.5))
    seeds.extend(f for f in resonances if lo < f < hi)
    return np.unique(seeds)


@dataclass(frozen=True)
class Samples:
    f: np.ndarray
    z: np.ndarray
    delta: np.ndarray
    goals: np.ndarray

    @property
    def ratio(self):
        return np.abs(self.z) / self.goals

    def merge(self, other: Samples) -> Samples:
        freq = np.r_[self.f, other.f]
        order = freq.argsort()
        z = np.vstack((self.z, other.z))[order]
        delta = np.vstack((self.delta, other.delta))[order]
        goals = np.vstack((self.goals, other.goals))[order]
        return Samples(freq[order], z, delta, goals)


def _peaks(samples: Samples):
    """Find distinct peaks. Exclude flat numerical plateaux."""
    curves = np.column_stack((np.abs(samples.z), samples.ratio))
    here = curves[1:-1]
    left, right = curves[:-2], curves[2:]
    peaks = (here >= left) & (here >= right) & (here > np.minimum(left, right) * (1 + 1e-10))
    indices = np.flatnonzero(peaks.any(axis=1)) + 1
    if len(indices) > 512:
        raise Unsupported("peak_budget", "Split the band to isolate the many local peaks")
    return indices


def _phase_windows(samples):
    """Investigate abrupt phase rotations even when no peak was sampled.

    Near a simple pole 1/Z is approximately affine. Project the origin onto
    that chord and sample the predicted peak and both sides with the full model.
    Nothing is accepted from interpolation alone.
    """
    a, b = samples.z[:-1], samples.z[1:]
    dot = a.real * b.real + a.imag * b.imag
    mag_a, mag_b = np.abs(a), np.abs(b)
    mask = (dot < 0.5 * mag_a * mag_b) & (np.maximum(mag_a, mag_b) > 1e-12)
    row, column = np.nonzero(mask)
    if len(row) == 0:
        return np.empty(0), np.empty(0, dtype=int)
    if len(row) > 2048:
        raise Unsupported("peak_budget", "Too many rapid phase rotations. Split the frequency band")
    d = a[row, column] - b[row, column]
    fraction = np.clip((mag_b[row, column] ** 2 - dot[row, column]) / np.abs(d) ** 2, 0, 1)
    scale = np.abs(b[row, column] / d + fraction)
    left = samples.f[row]
    span = samples.f[row + 1] - left
    center = left + span * fraction
    side = np.maximum(center * 3e-12, span * scale * 0.04)
    points = np.r_[center, center - side, center + side]
    return np.clip(points, samples.f[0], samples.f[-1]), np.unique(row)


def _peak_shoulders(samples):
    """An unchanged bin is not convergence if its immediate neighbours are far below it."""
    curves = np.column_stack((np.abs(samples.z), samples.ratio))
    j = np.arange(curves.shape[1])
    i = curves.argmax(axis=0)
    z = curves[i, j]
    low = np.minimum(curves[np.maximum(0, i - 1), j], curves[np.minimum(len(curves) - 1, i + 1), j])
    return ((z - low) / np.maximum(z, 1e-300)).reshape(2, -1).max(axis=0)


def _between(f, indices, steps):
    if not len(indices):
        return np.empty(0)
    start, stop = np.log(f[indices]), np.log(f[indices + 1])
    raw = np.exp(np.linspace(start, stop, steps + 1)[1:-1]).ravel()
    return np.clip(raw, f[0], f[-1])


def sweep(job: PdnTask, expansion: Expansion, solver):
    port = {p.id: i for i, p in enumerate(job.ports)}
    i = np.array([port[p.observe] for p in job.probes])
    j = np.array([port[p.drive] for p in job.probes])
    checks = {
        "max_scaled_residual": 0.0,
        "reciprocity_error_ohm": 0.0,
        "min_hermitian_eigenvalue_ohm": float("inf"),
    }

    def compute(f):
        blocks = []
        if len(f) > MAX_POINTS:
            raise Unsupported("frequency_budget", "Split the sweep into smaller bands")
        for start in range(0, len(f), 512):
            block = f[start : start + 512]
            response = evaluate(job, expansion, block, solver)
            if not response.accepted:
                raise Unsupported(
                    "passivity_or_residual", "Numerical check failed for a frequency block"
                )
            checks["max_scaled_residual"] = max(checks["max_scaled_residual"], response.residual)
            checks["reciprocity_error_ohm"] = max(
                checks["reciprocity_error_ohm"], response.reciprocity_error_ohm
            )
            checks["min_hermitian_eigenvalue_ohm"] = min(
                checks["min_hermitian_eigenvalue_ohm"], response.minimum_resistance_ohm
            )
            z = response.z_ohm[:, i, j] * 1e3
            delta = response.truncation_ohm[:, i, j] * 1e3
            blocks.append((z, delta))
        goals = np.column_stack([target(p, f) for p in job.probes])
        return Samples(f, *[np.vstack(x) for x in zip(*blocks)], goals)

    samples = compute(_initial(job, expansion))
    checks["base_points"] = len(samples.f)
    initial_peak = np.max(samples.ratio, axis=0)

    def refine(raw):
        nonlocal samples
        if not len(raw):
            return
        new = np.unique(raw)
        old = samples.f[np.searchsorted(samples.f, new, side="left")]
        prev = samples.f[np.maximum(0, np.searchsorted(samples.f, new, side="left") - 1)]
        new = new[(new < old * (1 - 1e-12)) & (new > prev * (1 + 1e-12))]
        if len(new):
            if len(new) + len(samples.f) > MAX_POINTS:
                raise Unsupported("frequency_budget", "Split the sweep into smaller bands")
            samples = samples.merge(compute(new))

    # A global half-step check is important even where the original grid
    # happened to miss the steepest portion of a resonance.
    refine(_between(samples.f, np.arange(len(samples.f) - 1), 2))
    changes = np.full_like(initial_peak, np.inf)
    for iteration in range(8):
        old_peak = np.max(samples.ratio, axis=0)
        old_z = np.max(np.abs(samples.z), axis=0)
        ids = _peaks(samples)
        # Include both end cells for peaks immediately inside a band boundary.
        phase, extra = _phase_windows(samples)
        indices = np.unique(np.r_[0, ids - 1, ids, extra, len(samples.f) - 2])
        refine(np.r_[phase, _between(samples.f, indices, 5)])
        change_z = 1 - old_z / np.maximum(np.max(np.abs(samples.z), axis=0), 1e-300)
        change_r = 1 - old_peak / np.maximum(np.max(samples.ratio, axis=0), 1e-300)
        changes = np.where(old_z > 0, np.maximum(change_z, change_r), 0.0)
        shoulders = _peak_shoulders(samples)
        if iteration >= 2 and np.all(np.maximum(changes, shoulders) <= job.settings.peak_rtol):
            break
    # Bracket sampled threshold crossings; don't interpolate a fake continuous band.
    for _ in range(4):
        state = samples.ratio > 1
        crossings = np.flatnonzero((state[1:] != state[:-1]).any(axis=1))
        if not len(crossings):
            break
        refine(_between(samples.f, crossings, 2))
    checks.update(
        {
            "points": len(samples.f),
            "peak_iterations": iteration + 1,
            "peak_last_change_relative": float(changes.max()),
            "peak_adjacent_drop_relative": float(shoulders.max()),
            "peak_rtol": job.settings.peak_rtol,
            "largest_ratio_increase_over_base": float(
                (np.max(samples.ratio, axis=0) - initial_peak).max()
            ),
            "dynamic_modes": int(expansion.low_k2.size),
            "highest_mode_xy": [expansion.nx, expansion.ny],
            "continuous_band_proof": False,
        }
    )
    return samples, checks, np.maximum(changes, shoulders)
