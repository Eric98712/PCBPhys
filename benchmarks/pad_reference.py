"""Analytical Gram bounds for off-centre rectangular current sources and voltage averages.

For each terminal i let p_i be 1/area on its rectangle, zero elsewhere. All
sheet edges are insulated and each load b_j = p_plus - p_minus is balanced.
Orthonormal Neumann cosine modes diagonalize -Laplacian on the rectangle.
Writing c_mn,j = <b_j, phi_mn>, the Gram matrix in ohms is

    G = R_sheet sum_{(m,n) != (0,0)} c_mn c_mn^T / lambda_mn .

Truncation to m,n <= N gives G_N <= G in Loewner order. Parseval gives
the *matrix* of remaining spectral mass, not just separate diagonal errors.
Dividing this mass by the smallest omitted eigenvalue bounds G-G_N above.
These are exact-arithmetic truncation bounds. Floating point is not certified.
No mesh, finite-element assembly or solver code is used by this module.
"""

from __future__ import annotations

from math import pi

import numpy as np

LENGTH = 5.7
WIDTH = 3.8
RHO = 1.724e-8
THICKNESS_UM = 35.0
SHEET_OHM = RHO / (THICKNESS_UM * 1e-6)

# All coordinates are x0, y0, x1, y1 in mm. The observation patches are
# nonloading. Their edges need not coincide with any primal mesh edges.
PADS = {
    "A+": (0.18, 0.33, 0.92, 1.18),
    "A-": (4.66, 2.34, 5.41, 3.58),
    "B+": (1.21, 2.65, 2.06, 3.52),
    "B-": (3.97, 0.27, 5.16, 1.23),
    "P": (0.97, 1.21, 1.84, 1.94),
    "Q": (2.91, 2.42, 3.66, 3.31),
}
PORTS = {"A": ("A+", "A-"), "B": ("B+", "B-")}
SENSE = {"pads": ("P", "Q"), "electrodes": ("B-", "A+")}
CASES = {"forward": [1.0, 0.0], "reverse": [-1.0, 0.0], "mixed": [0.75, -1.5], "same": [1.4, 0.8]}


def _moments(bounds, span, n):
    """Normalized cosine coefficients of each one-dimensional uniform density."""
    k = np.arange(n + 1, dtype=float) / span
    a, b = bounds.T
    mean = np.cos(np.outer((a + b) / 2, pi * k)) * np.sinc(np.outer((b - a) / 2, k))
    mean[:, 0] /= np.sqrt(2)
    return mean * np.sqrt(2 / span), (pi * k) ** 2


def _overlap(bounds):
    """L2 inner products of one-dimensional uniform densities, including overlaps."""
    a, b = bounds.T
    common = np.minimum.outer(b, b) - np.maximum.outer(a, a)
    return np.maximum(common, 0.0) / np.outer(b - a, b - a)


def reference(modes=512, *, pads=None, pairs=None):
    """Return two matrices bracketing the continuum Gram in Loewner order, in ohms."""
    if type(modes) is not int or modes <= 0:
        raise ValueError("modes must be a positive integer")
    pads = PADS if pads is None else pads
    pairs = PORTS | SENSE if pairs is None else pairs
    idx = {name: i for i, name in enumerate(pads)}
    delta = np.zeros((len(pairs), len(pads)))
    for i, (pos, neg) in enumerate(pairs.values()):
        delta[i, idx[pos]] += 1
        delta[i, idx[neg]] -= 1
    coords = np.asarray(list(pads.values()), dtype=float)
    if not np.all(
        (coords[:, 2:] > coords[:, :2]) & (coords[:, :2] >= 0) & (coords[:, 2:] <= [LENGTH, WIDTH])
    ):
        raise ValueError("Each rectangle must have positive area and lie inside the sheet")
    xb, yb = coords[:, [0, 2]], coords[:, [1, 3]]
    x, kx2 = _moments(xb, LENGTH, modes)
    y, ky2 = _moments(yb, WIDTH, modes)
    lam = kx2[:, None] + ky2
    lam[0, 0] = np.inf  # Gauge term, absent for every balanced load.
    i, j = np.triu_indices(len(pads))
    entries = np.sum(((x[i] * x[j]) @ (1 / lam)) * (y[i] * y[j]), axis=1)
    gram = np.empty((len(pads), len(pads)))
    gram[i, j] = gram[j, i] = entries
    omitted_mass = _overlap(xb) * _overlap(yb) - (x @ x.T) * (y @ y.T)
    min_missing = (pi * (modes + 1) / max(LENGTH, WIDTH)) ** 2
    lo = SHEET_OHM * (delta @ gram @ delta.T)
    tail = (SHEET_OHM / min_missing) * (delta @ omitted_mass @ delta.T)
    return lo, lo + tail


def task(edge_mm=0.72, levels=2):
    """Explicit job with the same sources and observations as the default reference."""
    base = {"layer": "Cu", "net": "GND"}

    def region(x, y, u, v):
        return {**base, "outline_mm": [[x, y], [u, y], [u, v], [x, v]]}

    return {
        "name": "Off-centre rectangular drives and nonloading area probes",
        "format": "pcbphys.dc/1",
        "layers": [{"id": "Cu", "z_mm": 0, "thickness_um": THICKNESS_UM}],
        "material": {"rho20_ohm_m": RHO, "source": "Uniform sheet cosine-series benchmark"},
        "copper": [region(0, 0, LENGTH, WIDTH)],
        "contacts": [
            {"id": name, "mode": "uniform", **region(*PADS[name])}
            for pair in PORTS.values()
            for name in pair
        ],
        "ports": [{"id": name, "positive": a, "negative": b} for name, (a, b) in PORTS.items()],
        "probes": [{"id": name, **region(*PADS[name])} for name in ("P", "Q")],
        "observations": [{"id": name, "positive": a, "negative": b} for name, (a, b) in SENSE.items()],
        "cases": [
            {"id": name, "currents_a": dict(zip(PORTS, current))} for name, current in CASES.items()
        ],
        "settings": {"max_edge_mm": edge_mm, "levels": levels},
    }


if __name__ == "__main__":
    lo, hi = reference()
    print("Columns:", list(PORTS | SENSE))
    print("Truncated Gram (microohm):\n", lo * 1e6)
    print("Upper bound on omitted spectral norm (microohm):", np.linalg.eigvalsh(hi - lo)[-1] * 1e6)
