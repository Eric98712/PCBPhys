"""Analytic interval splitting, stationary points and energy balance."""

import numpy as np


def split(wave, knots):
    """Shift and scale each polynomial onto a common partition without resampling."""
    if wave is None:
        return np.zeros((len(knots) - 1, 4))
    t = np.array([s.time_ns for s in wave.points])
    i = np.array([s.current_a for s in wave.points])
    j = np.searchsorted(t, knots[:-1], side="right") - 1
    dt = np.diff(t)[j]
    u, du = (knots[:-1] - t[j]) / dt, np.diff(knots) / dt
    a, delta = i[j], np.diff(i)[j]
    if wave.interpolation == "linear":
        return np.column_stack((a + delta * u, delta * du, np.zeros((len(j), 2))))
    return np.column_stack(
        (
            a + delta * u * u * (3 - 2 * u),
            6 * delta * u * (1 - u) * du,
            3 * delta * (1 - 2 * u) * du**2,
            -2 * delta * du**3,
        )
    )


def extrema(v):
    """Return (min, argmin, max, argmax) on the closed unit interval."""
    y0, c, b, a = np.moveaxis(v, -1, 0)
    qa, qb = 3 * a, 2 * b
    delta = qb * qb - 4 * qa * c
    q = -0.5 * (qb + np.copysign(np.sqrt(np.maximum(delta, 0)), qb))
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        roots = [np.where(qa == 0, -c / qb, q / qa), c / q]
    xy = np.stack([np.zeros_like(a), np.ones_like(a), *roots])
    xy[2:] = np.where((xy[2:] > 0) & (xy[2:] < 1) & (delta >= 0), xy[2:], 0.0)
    xy.sort(axis=0)
    values = ((a * xy + b) * xy + c) * xy + y0
    low = np.take_along_axis(xy, values.argmin(0)[None], axis=0)[0]
    high = np.take_along_axis(xy, values.argmax(0)[None], axis=0)[0]
    return np.stack((values.min(0), low, values.max(0), high), axis=-1)


def reference(r, l, dt, a):
    v = r @ a
    v[:, :, :3] += (l @ a[:, :, 1:]) * np.array([1000.0, 2000.0, 3000.0]) / dt[:, None, None]
    return v, extrema(v)


def balance(r, l, dt, a, v):
    # Integral of I^T V dt in nJ. The Hilbert matrix integrates u^(j+k)
    # exactly. Endpoint magnetic energy also detects a units or sign error.
    w = 1 / (1 + np.add.outer(np.arange(4), np.arange(4)))
    weight = (a @ w) * (dt[:, None, None] * 1e-3)
    work = weight * v
    loss = weight * (r @ a)
    start, stop = a[0, :, 0], a[-1].sum(axis=1)
    change = float((stop @ l @ stop - start @ l @ start) / 2)
    error = abs(work.sum() - loss.sum() - change)
    scale = max(float(np.abs(work).sum() + np.abs(loss).sum()), abs(change), 1e-16)
    return float(error / scale), float(loss.sum()), change
