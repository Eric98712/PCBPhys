"""Independent, zero-thickness reference pairs on infinite ground planes.

No PCBPhys import is used for the reference. Stripline uses a conformal
map. Microstrip uses a Chebyshev expansion of charge and the interface
Green function. Only the comparison path imports the code under test.
All lengths in the public functions are in mm. See docs/si-reference.md.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from hashlib import sha256
from math import ceil, log, pi
from pathlib import Path

import numpy as np
from scipy.constants import c, epsilon_0
from scipy.linalg import solve
from scipy.special import ellipkm1


@dataclass(frozen=True)
class ModalPair:
    """Per-trace modal impedances and effective permittivities, in even, odd order."""

    z_ohm: np.ndarray
    eeff: np.ndarray


def _geometry(width_mm, gap_mm, height_mm, er):
    values = np.asarray([width_mm, gap_mm, height_mm, er], float)
    if not (np.isfinite(values).all() and np.all(values > 0) and er >= 1):
        raise ValueError("Positive finite dimensions and er >= 1 required")
    w, g = width_mm / height_mm, gap_mm / height_mm
    if not (0.03 <= w <= 30 and 0.03 <= g <= 30 and er <= 30):
        raise ValueError("Outside this reference's normalized geometry range")
    return w, g


def _stripline(w, g, er):
    # u = sinh²(πz/2h) maps the top-right quarter to a half-plane.
    # Ground ends at u = -1 (even mode), 0 (odd mode).
    a = pi * g / 4
    b = a + pi * w / 2
    signs = np.array([1.0, -1.0])
    log_k = a - b + np.log1p(signs * np.exp(-2 * a)) - np.log1p(signs * np.exp(-2 * b))
    # scipy.special.ellipkm1(p) = K(m=1-p) with the argument m the squared modulus.
    ratio = ellipkm1(-np.expm1(2 * log_k)) / ellipkm1(np.exp(2 * log_k))
    return ModalPair(ratio / (2 * epsilon_0 * c * np.sqrt(er)), np.full(2, er, dtype=float))


def _kernel(kind, delta, er):
    """Regular part of the dimensionless potential after removing -log(distance)."""
    if kind == "stripline":
        # The r=0 limit is finite. Avoid evaluating 0/0 even transiently.
        ratio = np.divide(
            delta, np.tanh(pi * delta / 4), out=np.full_like(delta, 4 / pi), where=delta != 0
        )
        return np.log(ratio)
    # Reflection images of a charge on the interface with a grounded slab.
    rho = (er - 1) / (er + 1)
    # At the largest contrast admitted here (er=8), sum at least 175 images.
    count = max(1, ceil(log(1e-19) / log(rho))) if rho else 1
    d2 = delta**2
    smooth = np.zeros_like(delta)
    for n in range(count, 0, -1):
        smooth = np.log(d2 + 4.0 * n**2) - rho * smooth
    return smooth * ((1 + rho) / 2)


def _charges(kind, w, g, er, order):
    # The source coordinate is reflected for the left strip, preserving the
    # basis orientation relative to the gap in both even and odd modes.
    nodes = 3 * order
    theta = (np.arange(nodes) + 0.5) * (pi / nodes)
    basis = np.cos(np.outer(np.arange(order), theta)) / nodes
    x = (w + g) / 2 + w / 2 * np.cos(theta)
    cross = x[:, None] + x
    self_reg, other = _kernel(kind, np.array([np.abs(x[:, None] - x), cross]), er)
    other -= np.log(cross)
    # Singular self term integrated analytically, including its constant.
    singular = np.diag(np.r_[log(4 / w), 0.5 / np.arange(1, order)])
    direct = singular + basis @ self_reg @ basis.T
    mirror = basis @ other @ basis.T
    unit = np.zeros(order)
    unit[0] = 1
    q = [solve(direct + sign * mirror, unit, assume_a="pos")[0] for sign in (1, -1)]
    prefactor = 2 * er if kind == "stripline" else er + 1
    return np.array(q) * (pi * epsilon_0 * prefactor)


def spectral_modes(*, kind, width_mm, gap_mm, height_mm, er, order=24):
    """Independent integral equation on the traces only, with 1/sqrt(edge) charge."""
    w, g = _geometry(width_mm, gap_mm, height_mm, er)
    if kind not in {"microstrip", "stripline"} or type(order) is not int or not 4 <= order <= 64:
        raise ValueError("Choose microstrip or stripline and 4 to 64 charge coefficients")
    if not (w <= 4 and g / w >= 0.05 and g <= 5 and er <= 8):
        raise ValueError("Geometry or contrast outside the spectral benchmark domain")
    vacuum = _charges(kind, w, g, 1.0, order)
    dielectric = _charges(kind, w, g, er, order)
    return ModalPair(1 / (c * np.sqrt(vacuum * dielectric)), dielectric / vacuum)


def modes(*, kind, width_mm, gap_mm, height_mm, er):
    """Symmetric lossless pair. h is the distance to one plane, not both."""
    if kind == "stripline":
        w, g = _geometry(width_mm, gap_mm, height_mm, er)
        return _stripline(w, g, er)
    return spectral_modes(kind=kind, width_mm=width_mm, gap_mm=gap_mm, height_mm=height_mm, er=er)


def response(modal, f_hz, length_mm=50.0, reference_ohm=50.0):
    """Sum all repeated reflections, then superpose modal responses.

    Returns complex S[f, out, in] in near1, near2, far1, far2 order. The
    four single-ended ports share one real reference impedance.
    """
    f = np.atleast_1d(np.asarray(f_hz, dtype=float))
    if f.ndim != 1 or not f.size or not np.isfinite(f).all() or np.any(f < 0):
        raise ValueError("A nonempty vector of nonnegative frequencies is required")
    if not (0 <= length_mm < np.inf and 0 < reference_ohm < np.inf):
        raise ValueError("Invalid length or port impedance")
    rho = (modal.z_ohm - reference_ohm) / (modal.z_ohm + reference_ohm)
    flight = (length_mm * 1e-3 / c) * np.sqrt(modal.eeff)
    delay = np.exp(-2j * pi * f[:, None] * flight)
    denominator = 1 - (rho * delay) ** 2
    reflected = rho * (1 - delay**2) / denominator
    passed = delay * (1 - rho**2) / denominator
    result = np.empty((len(f), 4, 4), dtype=complex)
    for i in range(4):
        for j in range(4):
            waves = reflected if i // 2 == j // 2 else passed
            result[:, i, j] = (waves[:, 0] + (-1) ** (i + j) * waves[:, 1]) / 2
    return result


def _mesh_modes(case, resolution, extent):
    from pcbphys.si.section import extract

    extracted = extract(**case, thickness_mm=0.0, resolution=resolution, extent=extent)
    basis = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    air, loaded = [np.diag(basis.T @ matrix @ basis) for matrix in (extracted.c0_f_m, extracted.c_f_m)]
    return ModalPair(1 / (c * np.sqrt(air * loaded)), loaded / air)


def _compare(ref, prediction, f_hz):
    diff = np.abs(response(ref, f_hz) - response(prediction, f_hz))
    return {
        "z_max_rel": float(np.max(np.abs(prediction.z_ohm / ref.z_ohm - 1))),
        "eeff_max_rel": float(np.max(np.abs(prediction.eeff / ref.eeff - 1))),
        "s_max_abs": float(diff.max()),
        "next_max_abs": float(diff[:, 1, 0].max()),
        "fext_max_abs": float(diff[:, 3, 0].max()),
    }


def benchmark():
    from pcbphys.si.analysis import si_code_hash

    f = np.linspace(0, 4e9, 101)
    cases = []
    for kind in ("stripline", "microstrip"):
        for gap in (0.05, 0.2, 0.6):
            case = {"kind": kind, "height_mm": 0.2, "width_mm": 0.2, "er": 4.0, "gap_mm": gap}
            ref = modes(**case)
            spectral = spectral_modes(**case, order=40)
            s = response(ref, f)
            comparisons = []
            for n, extent in ((12, 18.0), (24, 36.0)):
                trial = _mesh_modes(case, n, extent)
                trial_s = response(trial, f)
                comparisons.append(
                    {
                        "resolution": n,
                        "extent_h": extent,
                        "z_ohm": trial.z_ohm.tolist(),
                        "eeff": trial.eeff.tolist(),
                        "peak_next": float(np.max(np.abs(trial_s[:, 1, 0]))),
                        "peak_fext": float(np.max(np.abs(trial_s[:, 3, 0]))),
                        "difference": _compare(ref, trial, f),
                    }
                )
            cases.append(
                {
                    "geometry": case,
                    "reference": "elliptic" if kind == "stripline" else "spectral_order_24",
                    "z_ohm": ref.z_ohm.tolist(),
                    "eeff": ref.eeff.tolist(),
                    "peak_next": float(np.max(np.abs(s[:, 1, 0]))),
                    "peak_fext": float(np.max(np.abs(s[:, 3, 0]))),
                    "spectral_order_40_difference": _compare(ref, spectral, f),
                    "section_comparisons": comparisons,
                }
            )
    return {
        "format": "pcbphys.si.coupled-reference/1",
        "code_sha256": si_code_hash(),
        "benchmark_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "evidence": "Analytic or spectral ideal quasi-TEM references only. No measurements.",
        "scope": "Zero-thickness PEC, lossless, uniform, infinite planes, no end discontinuities",
        "mode_order": ["even", "odd"],
        "port_order": ["near1", "near2", "far1", "far2"],
        "reference_ohm": 50.0,
        "length_mm": 50.0,
        "sweep_hz": {"start": float(f[0]), "stop": float(f[-1]), "points": len(f)},
        "cases": cases,
    }


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1] / "artifacts/si/reference/coupled.json"
    summary = benchmark()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(path)
