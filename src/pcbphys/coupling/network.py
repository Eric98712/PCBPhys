"""Lossless two-line transmission and a reciprocal electric/magnetic decomposition.

exp(+j omega t). V and I are normalized by sqrt(R) and 1/sqrt(R), so
the power wave coordinates on every cut are (v+i)/2 and (v-i)/2.
No assumption of lateral symmetry or common modal basis between cuts.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.constants import c

from ..core import current
from .schema import Pair


@dataclass(frozen=True)
class Modes:
    voltage: np.ndarray  # T
    current: np.ndarray  # T^-T
    seconds: np.ndarray
    l: np.ndarray  # L / R, s/m
    cap: np.ndarray  # C * R, s/m
    length_m: float  # zero for isolated leads


def modes(part, field, zref, max_er, *, uncoupled=False):
    if (core := current()) is not None:
        return core.coupling.modes(part, field, zref, max_er, uncoupled)
    lnorm, cnorm = field.ind / zref, field.cap * zref
    coupled = isinstance(part, Pair)
    if not coupled or uncoupled:
        lnorm, cnorm = np.diag(lnorm), np.diag(cnorm)
        q = np.sqrt(lnorm * cnorm)
        t = np.diag(np.sqrt(lnorm / q))
        u = np.diag(1 / t.diagonal())
        lnorm, cnorm = np.diag(lnorm), np.diag(cnorm)
    else:
        # L = T diag(q) T.T and C = T^-T diag(q) T^-1.
        b = np.linalg.cholesky(lnorm)
        ev, v = np.linalg.eigh(b.T @ cnorm @ b)
        if not np.all(ev > 0):
            raise ArithmeticError("Nonpositive squared slowness")
        q = np.sqrt(ev)
        t = (b @ v) / np.sqrt(q)
        u = np.linalg.inv(t).T
    if not uncoupled and (min(c * q) < 1 - 1e-7 or max(c * q) > np.sqrt(max_er) * (1 + 1e-7)):
        raise ArithmeticError("Effective permittivity outside the physical range")
    return Modes(
        t,
        u,
        q * np.asarray(part.lengths) * 1e-3,
        lnorm,
        cnorm,
        part.length_mm * 1e-3 if coupled else 0.0,
    )


def _inv(a):
    # Small batched inverses dominate the latency of many-section paths.
    aa, ab, ba, bb = a[:, 0, 0], a[:, 0, 1], a[:, 1, 0], a[:, 1, 1]
    det = aa * bb - ab * ba
    scale = np.maximum(np.maximum(abs(aa), abs(bb)), np.maximum(abs(ab), abs(ba)))
    if np.any(abs(det) < 1e-12 * np.maximum(1.0, scale**2)):
        raise ArithmeticError("Ill-conditioned scattering connection")
    adj = np.empty_like(a)
    adj[:, 0, 0], adj[:, 0, 1], adj[:, 1, 0], adj[:, 1, 1] = bb, -ab, -ba, aa
    return adj / det[:, None, None]


def _section(m, omega):
    # For identical/opposite end excitations, solve two 2x2 systems
    # rather than a 4x4 transfer problem. Phasors have unit modulus.
    p = (m.voltage + m.current) * 0.5
    n = (m.voltage - m.current) * 0.5
    phase = np.exp(-1j * omega[:, None] * m.seconds)[:, None, :]
    pe, ne = p * phase, n * phase
    same = (n + pe) @ _inv(p + ne)
    opposite = (n - pe) @ _inv(p - ne)
    r, t = (same + opposite) * 0.5, (same - opposite) * 0.5
    return r, t, t, r


def _join(a, b):
    """Redheffer star product. Keep independently computed reverse responses."""
    aa, ab, ba, bb = a
    cc, cd, dc, dd = b
    inv = _inv(np.eye(2) - bb @ cc)
    x = inv @ ba
    y = inv @ (bb @ cd)
    return aa + ab @ (cc @ x), ab @ (cd + cc @ y), dc @ x, dd + dc @ y


def scattering(chain, frequencies, *, lane="nominal"):
    if (core := current()) is not None:
        return core.coupling.scattering(chain, frequencies, lane)
    omega = 2 * np.pi * np.asarray(frequencies)
    net = _section(chain[0], omega)
    for m in chain[1:]:
        net = _join(net, _section(m, omega))
    s = np.empty((len(omega), 4, 4), complex)
    s[:, :2, :2], s[:, :2, 2:], s[:, 2:, :2], s[:, 2:, 2:] = net
    if not np.isfinite(s).all():
        raise ArithmeticError("Nonfinite four-port response")
    return s


def _waves(m, v, i, omega):
    """Return coefficients and phase lengths of two forward and two reverse waves."""
    a = v @ m.current
    b = i @ m.voltage
    f, r = (a + b) * 0.5, (a - b) * 0.5
    # [frequency, line, local mode and direction]
    volts = np.concatenate((m.voltage * f[:, None, :], m.voltage * r[:, None, :]), axis=-1)
    amps = np.concatenate((m.current * f[:, None, :], -m.current * r[:, None, :]), axis=-1)
    angles = omega[:, None] * np.r_[m.seconds, -m.seconds]
    phase = np.exp(-1j * angles)[:, None, :]
    return volts, amps, angles, (volts * phase).sum(axis=2), (amps * phase).sum(axis=2)


def _launch(s, ports):
    a = np.eye(4)[ports]
    b = s[np.arange(len(ports)), :, ports]
    return a[:, :2] + b[:, :2], a[:, :2] - b[:, :2], a[:, 2:] + b[:, 2:], b[:, 2:] - a[:, 2:]


def decompose(chain, diagonal, frequencies, s, ports):
    """Exact *complex* section contributions at selected port/frequency pairs.

    The test problem has the same diagonal L,C and zero mutual terms.
    Its drive is at the receiving port. Integrate the bilinear, not Hermitian,
    reciprocity identity. Every term includes reflections of the full route.
    """
    if (core := current()) is not None:
        return core.coupling.decompose(chain, diagonal, frequencies, s, ports)
    omega = 2 * np.pi * np.asarray(frequencies)
    v, i, vr, ir = _launch(s, np.zeros(len(ports), dtype=int))
    test = scattering(diagonal, frequencies)
    u, j, ur, jr = _launch(test, ports)
    terms = np.zeros((len(chain), len(ports), 2), complex)
    for n, (m, d) in enumerate(zip(chain, diagonal, strict=True)):
        volts, amps, theta, v, i = _waves(m, v, i, omega)
        aux_v, aux_i, psi, u, j = _waves(d, u, j, omega)
        if not m.length_m:
            continue
        # Integral of exp(-j*k*x) over the unit interval, including k=0.
        half = (theta[:, :, None] + psi[:, None, :]) / 2
        weight = np.exp(-1j * half) * np.sinc(half / np.pi)
        factor = 0.5j * omega * m.length_m

        def integral(main, aux, weight=weight):
            return (weight * main[:, 0, :, None] * aux[:, 1, None, :]).sum(axis=(1, 2))

        terms[n, :, 0] = -factor * m.cap[1, 0] * integral(volts, aux_v)
        terms[n, :, 1] = factor * m.l[1, 0] * integral(amps, aux_i)
    expected = s[np.arange(len(ports)), ports, 0]
    residual = float(abs(terms.sum(axis=(0, 2)) - expected).max())
    boundary = float(max(abs(x - y).max() for x, y in [(v, vr), (i, ir), (u, ur), (j, jr)]))
    if not (residual < 2e-9 and boundary < 1e-8):
        raise ArithmeticError("Distributed attribution does not reconstruct port waves")
    return terms, residual, boundary
