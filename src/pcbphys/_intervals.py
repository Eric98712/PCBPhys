"""Vectorized evaluation of energy bounds, with independent physical islands."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class VoltageIntervals:
    """Rows are load cases, columns follow the augmented model order.

    The last axis of each interval is [lower, upper]. Sign 0 means unresolved.
    """

    voltage_interval_v: np.ndarray
    voltage_sign: np.ndarray
    voltage_width_within_tolerance: np.ndarray
    power_interval_w: np.ndarray
    power_width_within_tolerance: np.ndarray


def normalize_currents(currents):
    """Scale before squaring. A nonzero current must not silently become zero."""
    scale = np.abs(currents).max(axis=1)
    scale[scale == 0] = 1
    return currents / scale[:, None], scale


def quadratic(x, matrix):
    return np.einsum("ij,ij->i", x, x @ matrix)


def safe_pair(mid, radius):
    if not np.all(np.isfinite(mid)) or not np.all(np.isfinite(radius)) or np.any(radius < 0):
        raise ArithmeticError("Invalid center or radius")
    lower, upper = mid - radius, mid + radius
    if np.any((lower == upper) & (radius > 0)):
        raise ArithmeticError("Nonzero voltage interval below floating-point resolution")
    return np.stack((lower, upper), axis=-1)


def evaluate_intervals(currents, lower, upper, component, absolute, relative):
    n = currents.shape[1]
    if len(currents) * len(component) > 12_000_000:
        raise ValueError("Too many requested voltage intervals. Split the batch into smaller groups")
    with np.errstate(over="raise", invalid="raise", divide="raise", under="raise"):
        center = (lower + upper) * 0.5
        half = (upper - lower) * 0.5
        if np.any(np.diag(half) < 0):
            raise ArithmeticError("Inverted energy diagonal")
        mid = currents @ center[:n]
        radii = np.zeros_like(mid)
        low_w = np.zeros(len(currents))
        high_w = np.zeros(len(currents))
        ids = np.asarray(component)
        for key in np.unique(ids[:n]):
            group = np.flatnonzero(ids[:n] == key)
            columns = np.flatnonzero(ids == key)
            j, scale = normalize_currents(currents[:, group])
            ix = np.ix_(group, group)
            # Use the original power forms, never subtract nearly equal
            # midpoint and radius. Pad at a non-cancelling roundoff scale.
            weight = 8 * (len(group) + 1) * np.finfo(float).eps
            pad = weight * quadratic(np.abs(j), np.abs(upper[ix]) + np.abs(lower[ix]))
            left, right = quadratic(j, lower[ix]) - pad, quadratic(j, upper[ix]) + pad
            if np.any(right < 0) or np.any(left > right):
                raise ArithmeticError("Non-passive or inverted power interval")
            low_w += (np.maximum(0.0, left) * scale) * scale
            high_w += (right * scale) * scale
            if np.any((right > 0) & ((right * scale) * scale == 0)):
                raise ArithmeticError("Power interval below floating-point resolution")
            variance = quadratic(j, half[ix])
            if np.any(variance < -pad):
                raise ArithmeticError("Negative uncertainty energy")
            radius = np.sqrt(np.maximum(variance, 0.0)) * scale
            radii[:, columns] = radius[:, None] * np.sqrt(np.diag(half)[columns])
        voltage = safe_pair(mid, radii)
        sign = (voltage[:, :, 0] > 0).astype(np.int8) - (voltage[:, :, 1] < 0).astype(np.int8)
        mag = np.abs(currents).sum(axis=1)
        resolved = 2 * radii <= absolute * mag[:, None] + relative * np.abs(mid)
        power = np.column_stack((low_w, high_w))
        if not np.isfinite(power).all() or not np.isfinite(voltage).all():
            raise ArithmeticError("Non-finite interval")
        power_ok = high_w - low_w <= (absolute * mag) * mag + relative * (low_w * 0.5 + high_w * 0.5)
        return VoltageIntervals(voltage, sign, resolved, power, power_ok)
