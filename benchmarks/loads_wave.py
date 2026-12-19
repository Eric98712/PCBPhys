"""Sensitivity of the same-receiver conclusion to mesh and recording duration.

These perturbations have no coverage guarantee. The only uncertain network
entries needed here are S[4,1] and S[4,4], with all other ports matched.
"""

from __future__ import annotations

import numpy as np

from pcbphys.loads.dominance import compare_disk
from pcbphys.loads.network import Reduced


def _matrix(row, name):
    value = np.asarray(row[name])
    return value[..., 0] + 1j * value[..., 1]


def reduced(f, previous, current):
    full = _matrix(current, "s_ri")
    raw = np.stack([full, _matrix(previous, "s_ri"), _matrix(current, "s_cut_ri")])
    if raw.shape != (3, len(f), 4, 4) or not np.isfinite(raw).all():
        raise ValueError("Incomplete three-way launch comparison")
    if np.max(abs(raw[:, :, 3, 3])) >= 1 - 1e-7:
        raise ArithmeticError("Near singular termination at port four")
    return Reduced(f, 50.0, raw[:, :, 3, 3], raw[:, :, 3, 0] / 2, {})


def bounds(net, capacitors):
    """Use the triangle inequality for the direct loaded *complex* voltage error."""
    a, b = net.alpha[0], net.beta[0]
    da = abs(net.alpha[1:] - a).sum(axis=0) + 1e-12
    db = abs(net.beta[1:] - b).sum(axis=0) + 1e-12
    y = net.z * (1e-6 + 2j * np.pi * net.f[None, :] * capacitors[:, None] * 1e-12)
    gamma = (1 - y) / (1 + y)
    denominator = 1 - a * gamma
    d = abs(denominator)
    margin = d - abs(gamma) * da
    if not np.min(margin) > 1e-7:
        raise ArithmeticError("Unresolved perturbed closure margin")
    nominal = abs(b * (1 + gamma) / denominator)
    error = abs(1 + gamma) * (db + abs(b) * abs(gamma) * da / d) / margin
    if not np.isfinite(error).all():
        raise ArithmeticError("Non-finite perturbation estimate")
    # After taking the maximum over frequencies, each entry still corresponds
    # to one fixed capacitance, shared by the two compared designs.
    lo = np.maximum(0, nominal - error).max(axis=1)
    hi = (nominal + error).max(axis=1)
    return lo, hi


def interval_peaks(net, caps):
    """Bound the frequency peak throughout each closed capacitor interval.

    With y=Z0*(1/R+jwC), the voltage is 2*beta/(1-alpha+(1+alpha)*y).
    Use the extremal distance from zero to the complex denominator segment.
    Enlarge the segment by the effect of a complex uncertainty in alpha,
    and the numerator separately by twice the uncertainty in beta.
    """
    caps = np.asarray(caps, dtype=float)
    if (
        caps.ndim != 1
        or not len(caps)
        or caps[0] < 0
        or not np.isfinite(caps).all()
        or not np.all(np.diff(caps) > 0)
    ):
        raise ValueError("Expect finite, increasing capacitor endpoints")
    a, b = net.alpha[0], net.beta[0]
    da, db = (abs(x[1:] - x[0]).sum(axis=0) + 1e-12 for x in (net.alpha, net.beta))
    y = net.z * (1e-6 + 2j * np.pi * net.f[None, :] * caps[:, None] * 1e-12)
    den = (1 - a) + (1 + a) * y
    if len(caps) == 1:
        y, den = np.repeat(y, 2, axis=0), np.repeat(den, 2, axis=0)
    first, last = den[:-1], den[1:]
    step = last - first
    norm = abs(step) ** 2
    fraction = np.divide(-np.real(first * step.conj()), norm, out=np.zeros_like(norm), where=norm > 0)
    distance = abs(first + np.clip(fraction, 0.0, 1.0) * step)
    farthest = np.maximum(abs(first), abs(last))
    slack = da * np.maximum(abs(y[1:] - 1), abs(y[:-1] - 1))
    margin = distance - slack
    if np.min(margin) <= 1e-7 or not np.isfinite(margin).all():
        raise ArithmeticError("Unresolved denominator on a capacitor interval")
    lower = (2 * np.maximum(abs(b) - db, 0) / (farthest + slack)).max(axis=1)
    upper = (2 * (abs(b) + db) / margin).max(axis=1)
    if not np.isfinite(upper).all() or np.any(lower > upper):
        raise ArithmeticError("Invalid loaded interval")
    return np.maximum(0, lower - 1e-12), upper + 1e-12


def continuous(nets, caps):
    (a0, a1), (b0, b1) = (interval_peaks(net, caps) for net in nets)
    lo, hi = b0 - a1, b1 - a0
    n_down, n_up = int((hi < 0).sum()), int((lo > 0).sum())
    direction = "lower" if n_down == len(hi) else "higher" if n_up == len(lo) else None
    return {
        "direction": direction,
        "min_pf": float(caps[0]),
        "max_pf": float(caps[-1]),
        "intervals": len(hi),
        "resolved_lower": n_down,
        "resolved_higher": n_up,
        "unresolved": len(hi) - n_down - n_up,
        "delta_window_v_per_v": [float(lo.min()), float(hi.max())],
        "lower_v_per_v": lo.tolist(),
        "upper_v_per_v": hi.tolist(),
        "scope": "Adjacent closed capacitor intervals with a 1 Mohm shunt. Discrete frequencies, two independent coefficient disks from observed changes. No hardware or continuous-frequency bound.",
    }


def compare(f, caps, cases, keys):
    f, caps = np.asarray(f), np.asarray(caps)
    if f.ndim != 1 or len(f) < 2 or not np.all(np.diff(f) > 0) or f[0] <= 0:
        raise ValueError("Use the sampled positive-frequency grid")
    if caps.ndim != 1 or not len(caps) or caps[0] < 0 or not np.all(np.diff(caps) > 0):
        raise ValueError("Use increasing capacitor values")
    groups = [cases[k] for k in keys]
    if len(groups) != 2 or any(
        [r["mesh"] for r in group] != ["coarse", "medium", "fine"] for group in groups
    ):
        raise ValueError("Need two consistently ordered three-level acquisitions")
    results = {}
    for j in (1, 2):
        name = groups[0][j]["mesh"]
        nets = [reduced(f, g[j - 1], g[j]) for g in groups]
        decision, reasons, diag = compare_disk(*nets, 1.0)
        low, high = (bounds(n, caps) for n in nets)
        lower = high[0] - low[1]
        upper = high[1] - low[0]
        results[name] = {
            "previous": groups[0][j - 1]["mesh"],
            "passive": {"metrics": decision, "reasons": reasons, "diagnostics": diag},
            "continuous_rc": continuous(nets, caps),
            "rc": {
                "resolved_lower": int((upper < 0).sum()),
                "resolved_higher": int((lower > 0).sum()),
                "unresolved": int(((lower <= 0) & (upper >= 0)).sum()),
                "max_delta_upper_v_per_v": float(upper.max()),
                "critical_capacitance_pf": float(caps[upper.argmax()]),
                "lower_v_per_v": lower.tolist(),
                "upper_v_per_v": upper.tolist(),
            },
        }
    return results
