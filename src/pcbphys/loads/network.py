"""Terminate three ports once, then treat the last port analytically.

Voltages are normalized by the open-circuit Thevenin excitation. All ports
have the same *reference* impedance, not necessarily the same termination.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .schema import CapRange, LoadCase, Passive


@dataclass(frozen=True)
class Reduced:
    f: np.ndarray
    z: float
    alpha: np.ndarray
    beta: np.ndarray
    checks: dict


def reduce_ports(f, s, z, case: LoadCase):
    """b_k = beta + alpha a_k for each frequency. Leading axes index mesh variants."""
    f, s = np.asarray(f), np.asarray(s)
    if (
        f.ndim != 1
        or not len(f)
        or f[0] < 0
        or not np.all(np.diff(f) > 0)
        or s.shape[-3:] != (len(f), 4, 4)
        or not all(np.isfinite(v).all() for v in (f, s))
        or not (0 < z < np.inf)
    ):
        raise ValueError("Invalid frequency grid or four-port matrix")
    k, j = (1, 3) if case.receiver == "near2" else (3, 1)
    gamma = np.zeros((len(f), 4), complex)
    gamma[:, 0] = (case.source_ohm - z) / (case.source_ohm + z)
    for port, load in ((2, case.far1), (j, case.other_victim)):
        y = z * (1 / load.r_ohm + 2j * np.pi * f * 1e-12 * load.c_pf)
        gamma[:, port] = (1 - y) / (1 + y)
    launch = z / (case.source_ohm + z)
    if np.any(gamma):
        a = np.eye(4) - s * gamma[:, None, :]
        x = np.linalg.solve(a, s)
        # (I-S Gamma)^(-1) = I + (I-S Gamma)^(-1) S Gamma.
        inv = np.eye(4) + x * gamma[:, None, :]
        scale = np.linalg.norm(a, ord=np.inf, axis=(-2, -1)) * np.linalg.norm(
            inv, ord=np.inf, axis=(-2, -1)
        )
        cond = float(scale.max())
        residual = float(abs(a @ x - s).max())
        if not (cond < 1e8 and residual < 1e-8):
            raise ArithmeticError("Ill-conditioned fixed terminations")
    else:
        x = s
        cond, residual = 1.0, 0.0
    alpha, beta = x[..., k, k], x[..., k, 0] * launch
    if not (np.isfinite(beta).all() and np.max(abs(alpha)) <= 1 + 1e-8):
        raise ArithmeticError("Invalid receiver driving-point reflection")
    return Reduced(f, z, alpha, beta, {"max_fixed_condition_inf": cond, "max_fixed_residual": residual})


def _ri(z):
    return [float(z.real), float(z.imag)]


def _scale(r):
    if not np.isfinite(r) or r <= 1e-7:
        raise ArithmeticError("Receiver termination too close to a pole")
    return float(r)


def _metric(f, h, extra):
    at = int(np.argmax(abs(h)))
    return {
        "peak_v_per_v": float(abs(h[at])),
        "frequency_hz": float(f[at]),
        "transfer_ri": _ri(h[at]),
        **extra(at),
    }


@dataclass(frozen=True)
class RC:
    f: np.ndarray
    n: np.ndarray
    u: np.ndarray
    v: np.ndarray
    field: float

    def window(self, lo, hi):
        """Contain the sampled peak at *every common C*, not just the endpoints.

        Left side uses the largest single-frequency minimum on the original
        grid. Right side includes every frequency midpoint. Widen both by the
        observed mesh and extent perturbations for this network family.
        """
        left = self.u + lo * self.v
        right = self.u + hi * self.v
        low = float(np.max(abs(self.n[::2]) / np.maximum(abs(left[::2]), abs(right[::2]))))
        c = _closest(self.u, self.v, lo, hi)
        high = float(abs(self.n / (self.u + c * self.v)).max())
        safety = float(self.field + 128 * np.finfo(float).eps * max(1.0, high))
        return max(0.0, low - safety), high + safety

    def point(self, c):
        h = self.n / (self.u + c * self.v)
        return _metric(self.f[::2], h[::2], lambda i: {"c_pf": float(c)})


def _closest(u, v, lo, hi):
    """Minimum modulus of u + C v, including DC and zero-length intervals."""
    norm = abs(v) ** 2
    vertex = np.divide(-np.real(u * v.conj()), norm, out=np.zeros_like(norm), where=norm > 0)
    return np.clip(vertex, lo, hi)


def _spread(differences):
    mesh, extent = (float(v.max()) for v in differences)
    return {"mesh_v_per_v": mesh, "extent_v_per_v": extent}


def _finish(net, changes, margin, worst, interleaved):
    increase = max(0.0, float(interleaved.max()) - worst["peak_v_per_v"])
    return {
        **net.checks,
        **changes,
        "closure_margin_lower": margin,
        "midpoint_worst_increase_v_per_v": increase,
        "sensitivity_v_per_v": sum(changes.values()) + increase,
    }


def parallel_rc(net: Reduced, load: CapRange):
    """H(C) = n / (u + C v). C is in pF, resistance in ohms."""
    a, b = net.alpha, net.beta
    y = net.z / load.r_ohm if load.r_ohm is not None else 0.0
    u = 1 - a + (1 + a) * y
    w = net.z * 2j * np.pi * net.f * 1e-12
    v = (1 + a) * w
    n = 2 * b
    lo, hi = load.min_pf, load.max_pf
    witness = _closest(u, v, lo, hi)
    den_min = abs(u + witness * v)
    margin = _scale(np.min(den_min / abs(1 + y + w * hi)))
    # The numerator of the complex difference of two transfers is affine.
    # Its norm is maximal at an endpoint. Bound the denominator factors
    # individually from below at their (possibly different) vertices.
    # Union of 16 closed intervals tightens this bound. These are analytic
    # enclosures on every subinterval, not a 17-point capacitance scan.
    edges = np.linspace(lo, hi, 17 if lo != hi else 2)

    def spread(a, b):
        points = edges[:, None, None]
        den = u[:, a:b] + points * v[:, a:b]
        nd = abs(n[:1, a:b] * den[:, 1:] - n[1:, a:b] * den[:, :1])
        sub = _closest(u[:, a:b], v[:, a:b], points[:-1], points[1:])
        small = abs(u[:, a:b] + sub * v[:, a:b])
        differences = np.maximum(nd[:-1], nd[1:]) / (small[:, 1:] * small[:, :1])
        return differences.max(axis=(0, 2))

    changes = _spread(np.maximum.reduce([spread(i, i + 2048) for i in range(0, len(net.f), 2048)]))
    rc = RC(net.f, n[0], u[0], v[0], sum(changes.values()))
    c = witness[0]
    h = rc.n / (rc.u + c * rc.v)
    worst = _metric(net.f[::2], h[::2], lambda i: {"c_pf": float(c[2 * i])})
    diagnostics = _finish(net, changes, margin, worst, abs(h[1::2]))
    return {"worst": worst, "endpoints": [rc.point(x) for x in dict.fromkeys([lo, hi])]}, diagnostics, rc


def passive_disk(net: Reduced, load: Passive):
    """Map |Gamma| <= rho to a disk by the linear fractional transformation."""
    a, b, rho = net.alpha, net.beta, load.max_reflection
    gap = 1 - rho * abs(a)
    margin = _scale(gap.min())
    delta = (1 + rho) * (abs(b[1:] - b[:1]) + rho * abs(b[1:] * a[:1] - b[:1] * a[1:]))
    changes = _spread(delta / (gap[:1] * gap[1:]))
    a, b = a[0], b[0]
    denom = (1 - rho * abs(a)) * (1 + rho * abs(a))
    centre = (1 + rho**2 * a.conj()) / denom
    radius = rho * abs(1 + a) / denom
    maximum = abs(b) * (abs(centre) + radius)
    i = int(maximum[::2].argmax()) * 2
    if rho == 0 or b[i] == 0 or 1 + a[i] == 0:
        z = 0j
    else:
        # Select the outer point on the image circle, then invert the map.
        # This form avoids subtracting nearly identical points for small rho.
        unit = (centre[i] / abs(centre[i])) * ((1 + a[i]).conj() / abs(1 + a[i]))
        z = rho * (rho * a[i].conj() + unit) / (1 + rho * a[i] * unit)
        if abs(abs(z) - rho) > 1e-7:
            raise ArithmeticError("Unresolved load witness")
        if abs(z):
            z = rho * (z / abs(z))
    h = b[i] * (1 + z) / (1 - a[i] * z)
    if abs(abs(h) - maximum[i]) > 1e-9 * max(1.0, maximum[i]):
        raise ArithmeticError("Receiver witness disagrees with disk maximum")
    worst = {
        "peak_v_per_v": float(maximum[i]),
        "frequency_hz": float(net.f[i]),
        "transfer_ri": _ri(h),
        "reflection_ri": _ri(z),
    }
    diag = _finish(net, changes, margin, worst, maximum[1::2])
    matched = _metric(net.f[::2], b[::2], lambda i: {"reflection_ri": [0.0, 0.0]})
    return {"worst": worst, "matched_receiver": matched}, diag, None
