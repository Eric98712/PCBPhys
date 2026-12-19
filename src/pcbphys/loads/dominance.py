"""Sufficient pointwise dominance for the same, possibly unknown, passive one-port.

Do not divide two measured voltages. Cancel the *common* factor (1 + Gamma)
algebraically and bound the remaining factors. Shorts and DC allow equality.
"""

from __future__ import annotations

import numpy as np

from .network import Reduced


def mapping_ceiling(alpha_a, alpha_b, rho):
    """Maximum of |(1-a g)/(1-b g)| on |g| <= rho."""
    margin = 1 - rho * abs(alpha_b)
    if np.min(margin) <= 1e-7:
        raise ArithmeticError("Passive load disk approaches a pole")
    top = abs(1 - rho * rho * alpha_a * alpha_b.conj()) + rho * abs(alpha_b - alpha_a)
    return top / (margin * (1 + rho * abs(alpha_b)))


def _parameters(net, positive, rho):
    a = net.alpha[:, positive]
    b = net.beta[:, positive]
    da = abs(a[1:] - a[:1]).sum(axis=0) + 1e-12
    db = abs(b[1:] - b[:1]).sum(axis=0) + 1e-12
    scale = 1 - rho * abs(a[0])
    if not np.min(scale) > 1e-7:
        raise ArithmeticError("Near pole on passive disk")
    return a[0], abs(b[0]), rho * da / scale, db


def _bound(f, first, second, rho):
    a, x, ea, dx = first
    b, y, eb, dy = second
    unresolved = (x <= dx) | (eb >= 1.0)
    result = {
        "unresolved_points": int(unresolved.sum()),
        "upper_factor": None,
        "critical_frequency_hz": None,
        "nominal_factor": None,
    }
    if unresolved.any():
        return result
    maximum = mapping_ceiling(a, b, rho)
    # Independent coefficient radii from both numerical checks. For each g,
    # |1-a' g| <= |1-a g| (1+ea) and |1-b' g| >= |1-b g| (1-eb).
    upper = maximum * ((y + dy) / (x - dx)) * ((1 + ea) / (1 - eb))
    nominal = maximum * (y / x)
    if not (np.isfinite(upper).all() and np.all(upper >= nominal - 1e-12)):
        raise ArithmeticError("Invalid transfer multiplier")
    i = int(upper.argmax())
    result.update(
        upper_factor=float(upper[i]),
        critical_frequency_hz=float(f[i]),
        nominal_factor=float(nominal.max()),
    )
    return result


def compare_disk(left: Reduced, right: Reduced, rho: float):
    """Direction applies at each checked frequency, including all frequency midpoints."""
    if (
        not np.array_equal(left.f, right.f)
        or left.z != right.z
        or not 0 <= rho <= 1
        or left.alpha.shape != left.beta.shape
        or right.alpha.shape != right.beta.shape
        or left.alpha.shape != right.alpha.shape
        or left.alpha.shape != (3, len(left.f))
    ):
        raise ValueError("Common frequency grid, real reference and receiver are required")
    positive = left.f > 0
    if not np.any(positive):
        raise ValueError("At least one positive frequency is required")
    # No DC connection between these two distinct transmission lines.
    if not np.all(positive) and any(abs(net.beta[:, ~positive]).max() > 1e-10 for net in (left, right)):
        raise ArithmeticError("Unexpected galvanic response between line nets")
    a, b = (_parameters(net, positive, rho) for net in (left, right))
    f = left.f[positive]
    forward = _bound(f, a, b, rho)
    reverse = _bound(f, b, a, rho)
    diagnostics = {
        "positive_points_including_midpoints": len(f),
        "dc_tie": not bool(np.all(positive)),
        "short_allowed": rho == 1.0,
        "candidate_over_baseline": forward,
        "baseline_over_candidate": reverse,
    }
    for name, bound in (("never_higher", forward), ("never_lower", reverse)):
        factor = bound["upper_factor"]
        if factor is not None and factor < 1.0:
            return (
                {
                    "direction": name,
                    "smaller_over_larger_max": factor,
                    "critical_frequency_hz": bound["critical_frequency_hz"],
                },
                [],
                diagnostics,
            )
    return None, ["passive_dominance_unresolved"], diagnostics
