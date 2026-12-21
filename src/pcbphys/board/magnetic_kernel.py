"""Free-space Neumann kernels. All lengths are in mm, inductances in nH."""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.fft import dctn, next_fast_len, rfft2

# mu0/(4 pi) in nH/mm, using nominal mu0 = 4 pi 10^-7 H/m.
MU = 0.1


@lru_cache(maxsize=8)
def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) * 0.5, w * 0.5


def _patch(x, y, h):
    """Mean 1/r between parallel unit squares, including coincident ones.

    In displacement space the two triangle weights are piecewise bilinear.
    Integrate 1, u, v, uv divided by r on their four rectangles, using mixed
    antiderivatives. Combine repeated corner terms before evaluation.
    """
    result = 0.0
    for i, du in ((-1, 1), (0, -2), (1, 1)):
        u = x + i
        a = u * u + h * h
        for j, dv in ((-1, 1), (0, -2), (1, 1)):
            v = y + j
            b = v * v + h * h
            r = np.sqrt(a + v * v)
            # The omitted infinity on an axis always multiplies zero.
            av = np.arcsinh(v / np.sqrt(np.where(a == 0, 1, a)))
            au = np.arcsinh(u / np.sqrt(np.where(b == 0, 1, b)))
            p00 = u * av + v * au - h * np.arctan2(u * v, h * r)
            p10 = 0.5 * (v * r + a * av)
            p01 = 0.5 * (u * r + b * au)
            result += du * dv * (u * v * p00 - v * p10 - u * p01 + r**3 / 3)
    return result


def _volume(x, y, z, a, b, order=16):
    """Average the patch kernel over uniform copper depths (one grid unit)."""
    a, b = max(a, b), min(a, b)
    if a == 0:
        return _patch(x, y, abs(z))
    node, w = _gauss(order)
    # Grade the quadrature toward the contact singularity. For coincident
    # slabs it is at zero displacement, for broadside slabs at the near face.
    t, weights = (node**2 if z == 0 else 1 - node**2), 2 * node * w
    # Difference of two uniform depths: plateau and two linear wings.
    # Split the plateau at zero to isolate the same-plane singularity.
    hw = (a - b) * 0.5
    pieces = []
    if hw > 0:
        pieces.append((hw * t, weights * hw / a))
    if b > 0:
        pieces.append((hw + b * t, weights * (1 - t) * b / a))
    value = np.zeros_like(x, dtype=float)
    for delta, w in pieces:
        if z == 0:
            value += _patch(x[:, None], y[:, None], delta) @ (2 * w)
        else:
            d = np.abs(z + np.concatenate((-delta, delta)))
            value += _patch(x[:, None], y[:, None], d) @ np.tile(w, 2)
    return value


def _green(nx, ny, pitch, distance, ta, tb, stride=1):
    """One quadrant of the pulse-basis kernel, averaged over both volumes.

    Far field: fourth-order expansion in the random displacement between
    two cells. The error is O((cell size / separation)^6). Avoid subtracting
    large antiderivatives there. Work in dimensionless grid coordinates.
    """
    z, a, b = distance / pitch, ta / pitch, tb / pitch
    if max(a, b) > 8:
        raise ValueError("Cell pitch too small for the through-thickness quadrature")
    x2 = (stride * np.arange(nx, dtype=float)[None, :]) ** 2
    v = 1 / 6
    w = (a * a + b * b) / 12
    k = 1 / 15
    m = (a**4 + b**4) / 80 + a * a * b * b / 24
    d2 = 2 * v + w
    d4 = d2**2 + 2 * (k - v * v) + m - w * w
    out = np.empty((ny, nx))
    block = max(1, 131072 // nx)
    for start in range(0, ny, block):
        rows = out[start : start + block]
        y2 = (stride * np.arange(start, start + len(rows), dtype=float)[:, None]) ** 2
        r2 = x2 + y2 + z * z
        near = r2 < (9 * max(1, a, b)) ** 2
        s = 1 / np.where(near, 1, r2)
        cz = z * z * s
        cxy = 1 - cz
        l2 = v * cxy + w * cz
        l4 = 3 * l2**2 + (k - 3 * v * v) * (x2**2 + y2**2) * s**2 + (m - 3 * w * w) * cz**2
        ld = l2 * d2 + cxy * (k - v * v) + cz * (m - w * w)
        rows[:] = np.sqrt(s) * (1 + s * ((3 * l2 - d2) / 2 + s * (35 * l4 - 30 * ld + 3 * d4) / 8))
        j, i = np.nonzero(near)
        if len(i):
            rows[j, i] = _volume(i.astype(float) * stride, (j + start).astype(float) * stride, z, a, b)
    if not np.isfinite(out).all() or out.min() <= 0:
        raise ArithmeticError("Invalid cell interaction kernel")
    return out / pitch


def _pair(a, b, weights, same):
    # Shapes [port, direction, y, x]. Parseval in the real FFT half-plane.
    # Block the contraction to keep temporary arrays independent of board size.
    left, right = a.reshape(len(a), 2, -1), b.reshape(len(b), 2, -1)
    w = weights.ravel()
    out = np.zeros((len(a), len(b)))
    for start in range(0, len(w), 16384):
        t = slice(start, start + 16384)
        u = (left[:, :, t] * w[t]).reshape(len(a), -1)
        v = right[:, :, t].reshape(len(b), -1)
        out += u.real @ v.real.T + u.imag @ v.imag.T
    if same:
        return (out + out.T) / 2
    return out + out.T


def sheets(values, layers, pitch, stride=1):
    """Contract zero-padded, linear convolutions directly into port matrices.

    values[layer, port, axis, row, col] holds the *integral* of K (A mm).
    Off-diagonal layer entries include both interaction directions.
    """
    ny, nx = values.shape[-2:]
    ny, nx = next_fast_len(ny, real=True), next_fast_len(nx, real=True)
    spectra = [rfft2(v, s=(2 * ny, 2 * nx), axes=(-2, -1)) for v in values]
    parts = []
    for i, a in enumerate(layers):
        for j, b in enumerate(layers[i:], i):
            g = _green(
                nx + 1,
                ny + 1,
                pitch,
                abs(a.z_mm - b.z_mm),
                a.thickness_um / 1000,
                b.thickness_um / 1000,
                stride,
            )
            # DCT-I is exactly the real spectrum of the even extension.
            half = dctn(g, type=1, overwrite_x=True)
            half[:, 1:-1] *= 2
            spectrum = np.concatenate((half, half[-2:0:-1])) * (MU / (4 * ny * nx))
            parts.append(([a.id, b.id], _pair(spectra[i], spectra[j], spectrum, i == j)))
    return parts


def _axial(d, za, zb, ra=0.0, rb=0.0):
    """Exact z integral for parallel filaments. Optional far ring correction."""

    def primitive(s):
        r = np.hypot(d, s)
        p = s * np.arcsinh(s / d) - r
        if np.ndim(ra):
            # Average over both circular shells via radial Laplacians of F.
            u, v = ra * ra, rb * rb
            p += -(u + v) / (4 * r) + (u * u + 4 * u * v + v * v) * (2 * s * s - d * d) / (64 * r**5)
        return p

    a, b = za
    c, e = zb
    return primitive(b - c) + primitive(a - e) - primitive(a - c) - primitive(b - e)


def _rings(d, za, zb, ra, rb, order):
    """Averaged z integral between pairs of zero-wall-thickness cylinders."""
    result = np.empty_like(d, dtype=float)
    same = d == 0
    if np.any(same):
        if np.any(ra[same] != rb[same]):
            raise ValueError("Concentric barrels of different radii are unsupported")
        # Remove -2 overlap log(chord). Its exact angular mean uses log(r).
        t, w = _gauss(order)
        s = ra[same, None]
        chord = 2 * s * np.sin(np.pi * t / 2)
        a, b = za[:, same, None], zb[:, same, None]
        overlap = np.maximum(0, np.minimum(a[1], b[1]) - np.maximum(a[0], b[0]))
        result[same] = (_axial(chord, a, b) + 2 * overlap * np.log(chord / s)) @ w
    far = d > 8 * (ra + rb)
    if np.any(far):
        result[far] = _axial(d[far], za[:, far], zb[:, far], ra[far], rb[far])
    close = np.flatnonzero(~(same | far))
    if len(close):
        if np.any(d[close] <= ra[close] + rb[close]):
            raise ValueError("Overlapping plated barrels")
        phi = np.exp(2j * np.pi * np.arange(order) / order)
        for start in range(0, len(close), 128):
            ids = close[start : start + 128]
            left = ra[ids, None, None] * phi[:, None]
            right = rb[ids, None, None] * phi[None, :]
            distance = np.abs(d[ids, None, None] + left - right)
            integral = _axial(distance, za[:, ids, None, None], zb[:, ids, None, None])
            result[ids] = integral.mean(axis=(1, 2))
    return result


def barrels(xy, z, radii, current, order):
    """All axial self and mutual contributions, including adjacent spans of a via."""
    n, p = current.shape
    out = np.zeros((p, p))
    for start in range(0, n, 64):
        stop = min(start + 64, n)
        i, j = np.triu_indices(stop - start, k=start, m=n)
        i += start
        d = np.linalg.norm(xy[i] - xy[j], axis=1)
        m = _rings(d, z[i].T, z[j].T, radii[i], radii[j], order)
        m[i == j] *= 0.5
        out += current[i].T @ (m[:, None] * current[j])
    return MU * (out + out.T)
