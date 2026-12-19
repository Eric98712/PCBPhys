"""Passive multisection lines, exp(+j omega t), equal real reference impedances.

For a mirror pair the same orthogonal even/odd basis diagonalizes every
section. Reciprocally cascaded modal two-ports avoid a growing exp(+gamma l).
"""

from __future__ import annotations

import cmath
from dataclasses import dataclass

import numpy as np
from scipy.constants import c, mu_0

from ..core import current
from .schema import Broadband, Lossless, Segment, Stackup
from .section import Section


def _relaxation(loss: Broadband):
    mid = 1j * loss.reference_hz
    anchor = cmath.log((loss.high_hz + mid) / (loss.low_hz + mid))
    return anchor.real, -loss.tan_delta / anchor.imag


def dielectric_infinity(er: float, loss: Broadband) -> float:
    anchor, strength = _relaxation(loss)
    return er * (1 - strength * anchor)


def _eps_ratio(f: np.ndarray, loss: Broadband) -> np.ndarray:
    """Complex epsilon relative to the specified REAL part at the anchor."""
    anchor, strength = _relaxation(loss)
    return 1 + strength * (np.log((loss.high_hz + 1j * f) / (loss.low_hz + 1j * f)) - anchor)


def _internal(f: np.ndarray, w: float, t: float, loss: Broadband) -> tuple[np.ndarray, float]:
    """Series ohm/m including magnetic diffusion. Return a removable zero limit as well."""
    r_dc = (1 + loss.return_factor) * loss.rho_ohm_m / (w * t)
    tau = mu_0 * (t / loss.faces) ** 2 / loss.rho_ohm_m
    q = 2j * np.pi * f * tau
    x = np.sqrt(q)
    z = np.empty_like(x)
    small = np.abs(q) < 1e-5
    # coth(x) differs from 1 by less than 3e-21 here. Avoid overflow
    # inside complex tanh at large thickness-to-skin-depth ratios.
    deep = x.real >= 24
    middle = ~(small | deep)
    z[small] = 1 + q[small] * (1 / 3 - q[small] / 45)
    z[deep] = x[deep]
    z[middle] = x[middle] / np.tanh(x[middle])
    return r_dc * z, r_dc * tau / 3


def _project(matrix: np.ndarray) -> np.ndarray:
    if matrix.shape == (1, 1):
        return matrix[0].copy()
    if matrix.shape != (2, 2) or not np.allclose(matrix, matrix[::-1, ::-1], rtol=1e-10, atol=0):
        raise ArithmeticError("The modal decomposition requires exact mirror symmetry")
    return matrix[0, 0] + np.array([1.0, -1.0]) * matrix[0, 1]


def _matrix(modes: np.ndarray) -> np.ndarray:
    if modes.size == 1:
        return modes.reshape(1, 1)
    a, b = modes
    return 0.5 * np.array([[a + b, a - b], [a - b, a + b]])


@dataclass(frozen=True)
class Line:
    """Reference-frequency modal C, substrate contribution, external L and dimensions."""

    length_mm: float
    width_mm: float
    thickness_mm: float
    cm: np.ndarray
    sub: np.ndarray
    lm: np.ndarray

    @property
    def z_ohm(self):
        return np.sqrt(self.lm / self.cm)

    @property
    def delay_ps(self):
        return self.length_mm * 1e9 * np.sqrt(self.lm * self.cm)

    @property
    def eeff(self):
        return self.lm * self.cm * c**2


def line_from_section(field: Section, seg: Segment, stackup: Stackup) -> Line:
    if (core := current()) is not None:
        return core.signal.project(field, seg, stackup)
    air, cm, sub = map(_project, (field.c0_f_m, field.c_f_m, field.csub_f_m))
    if not (
        np.all(air > 0)
        and np.all(cm >= air * (1 - 1e-9))
        and np.all(cm <= stackup.max_er * air * (1 + 1e-9))
        and np.all((0 <= sub) & (sub <= cm * (1 + 1e-9)))
    ):
        raise ArithmeticError("Invalid dielectric field or modal energy")
    return Line(seg.length_mm, seg.width_mm, stackup.thickness_mm, cm, sub, 1 / (c**2 * air))


def distributed(line: Line, f: np.ndarray, loss: Lossless | Broadband):
    """Modal series Z and shunt Y per metre. Also supply L(0) and C(0) for reports."""
    omega = 2j * np.pi * f[:, None]
    z = omega * line.lm
    if isinstance(loss, Lossless):
        return z, omega * line.cm, line.lm, line.cm
    delta = _eps_ratio(f, loss)[:, None] - 1
    y = omega * (line.cm + line.sub * delta)
    internal, l_dc = _internal(f, line.width_mm * 1e-3, line.thickness_mm * 1e-3, loss)
    c_dc = line.cm + line.sub * (_eps_ratio(np.array([0.0]), loss)[0].real - 1)
    return z + internal[:, None], y, line.lm + l_dc, c_dc


def rlgc(line: Line, f_hz: np.ndarray, loss: Lossless | Broadband) -> list[dict]:
    """Physical-basis R, L, G, C per metre, including internal impedance if specified."""
    if (core := current()) is not None:
        return core.signal.rlgc(line, f_hz, loss)
    z, y, l0, c0 = distributed(line, f_hz, loss)
    return [
        {
            "frequency_hz": float(f),
            "r_ohm_m": _matrix(z[i].real).tolist(),
            "l_h_m": _matrix(z[i].imag / (2 * np.pi * f) if f else l0).tolist(),
            "g_s_m": _matrix(y[i].real).tolist(),
            "c_f_m": _matrix(y[i].imag / (2 * np.pi * f) if f else c0).tolist(),
        }
        for i, f in enumerate(f_hz)
    ]


def modal_section(line: Line, f: np.ndarray, zref: float, loss: Lossless | Broadband):
    """Return modal reflection and forward transmission, shape [frequency, mode]."""
    z, y, _, _ = distributed(line, f, loss)
    length = line.length_mm * 1e-3
    electrical = np.sqrt(z * y) * length
    # Evaluate exp(-g) sinh(g)/g and exp(-g) cosh(g), finite at DC, even for Rdc > 0.
    a = np.exp(-electrical)
    scale = np.divide(
        -np.expm1(-2 * electrical), 2 * electrical, out=np.ones_like(electrical), where=electrical != 0
    )
    b = (length / zref) * z * scale
    d = (length * zref) * y * scale
    den = 1 + a * a + b + d
    return (b - d) / den, 2 * a / den


def modal_network(
    lines: list[Line], f: np.ndarray, zref: float, loss: Lossless | Broadband, *, lane="sweep"
):
    """Redheffer star product in each independent even/odd mode."""
    if not lines or not np.isfinite(zref) or zref <= 0:
        raise ValueError("Expected at least one section and a real positive reference impedance")
    if (core := current()) is not None:
        return core.signal.modal(lines, f, zref, loss, lane)
    f = np.asarray(f, dtype=float)
    if f.ndim != 1 or not f.size or not np.all(np.isfinite(f) & (f >= 0)):
        raise ValueError("Expected a vector of finite nonnegative frequencies")
    with np.errstate(over="raise", invalid="raise", divide="raise", under="ignore"):
        left, through = modal_section(lines[0], f, zref, loss)
        right = left
        for line in lines[1:]:
            if line.cm.size != left.shape[1]:
                raise ValueError("Inconsistent modal count")
            r, t = modal_section(line, f, zref, loss)
            den = 1 - right * r
            if np.any(np.abs(den) < 1e-12):
                raise ArithmeticError("Near-singular scattering cascade")
            left, through, right = left + through**2 * r / den, through * t / den, r + t**2 * right / den
    if not all(np.isfinite(v).all() for v in (left, through, right)):
        raise ArithmeticError("Nonfinite network")
    return left, through, right


def single_ended(modal: tuple[np.ndarray, np.ndarray, np.ndarray]) -> np.ndarray:
    """Power waves in [near1, (near2), far1, (far2)] order, S[f, out, in]."""
    if (core := current()) is not None:
        return core.signal.single_ended(modal)
    left, through, right = modal
    nf, n = left.shape
    result = np.empty((nf, 2 * n, 2 * n), complex)
    for i, block in enumerate((left, through, through, right)):
        row, col = divmod(i, 2)
        a, b = row * n, col * n
        if n == 1:
            result[:, a, b] = block[:, 0]
        else:
            result[:, a, b] = result[:, a + 1, b + 1] = (block[:, 0] + block[:, 1]) * 0.5
            result[:, a + 1, b] = result[:, a, b + 1] = (block[:, 0] - block[:, 1]) * 0.5
    return result


def inspect_network(s: np.ndarray, lossless: bool) -> dict:
    """Largest singular value, reciprocity and optional energy residual on the sampled grid."""
    if (core := current()) is not None:
        return core.signal.inspect(s, lossless)
    power = s.conj().transpose(0, 2, 1) @ s
    sigma = float(np.sqrt(np.linalg.eigvalsh(power)[:, -1].max()))
    return {
        "max_singular_value": sigma,
        "reciprocity_max_abs": float(np.abs(s - s.transpose(0, 2, 1)).max()),
        "unitarity_max_abs": float(np.abs(power - np.eye(s.shape[1])).max()) if lossless else None,
    }
