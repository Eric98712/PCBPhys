"""Independent rectangular-wire integration, barrel quadrature and CAD parity checks."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

from pcbphys import board
from pcbphys.board.magnetic_kernel import barrels, sheets
from pcbphys.board.magnetic_sparse import interactions, merge
from pcbphys.core import backend
from pcbphys.schema import Layer

EX = Path(__file__).resolve().parents[1] / "examples/board"
CASES = ("magnetic-via", "magnetic", "magnetic-six")


def wire(length, width, thickness, dy=0.0, dz=0.0, order=48):
    """Uniform straight rectangular conductors of equal cross section.

    Integrate the full longitudinal coordinates analytically first. Integrate
    the remaining two triangular probability densities directly, without a
    cell kernel, FFT, FE mesh or length subdivision. A squared radial Duffy
    map resolves the logarithm at zero transverse separation.
    """
    nodes, weights = roots_legendre(order)
    t, q = np.meshgrid((nodes + 1) / 2, (nodes + 1) / 2)
    jac = np.outer(weights, weights) / 4 * 2 * t**3
    total = 0.0
    for u, v in ((t**2, t**2 * q), (t**2 * q, t**2)):
        w = jac * (1 - u) * (1 - v)
        for sy in (-1, 1):
            for sz in (-1, 1):
                r = np.hypot(dy + sy * width * u, dz + sz * thickness * v)
                term = length * np.arcsinh(length / r) - np.hypot(length, r) + r
                total += np.sum(w * term)
    return float(0.2 * total)


def cylindrical(length, radius):
    """Independent same-cylinder mean, using the full length and one angular integral."""

    def integrand(theta):
        rho = 2 * radius * np.sin(theta / 2)
        return length * np.arcsinh(length / rho) - np.hypot(length, rho) + rho

    return 0.2 / np.pi * quad(integrand, 0, np.pi, epsabs=1e-12, epsrel=1e-12)[0]


def reference():
    # Two broadside strips, one adjacent strip. Each is 20 x 0.4 x 0.035 mm.
    length, width, thick, pitch = 20.0, 0.4, 0.035, 0.1
    layers = [Layer(id=name, z_mm=z, thickness_um=35) for name, z in [("A", 0), ("B", 0.2)]]
    values = np.zeros((2, 3, 2, 14, 200))
    values[0, 0, 0, :4] = values[0, 1, 0, 10:] = values[1, 2, 0, :4] = pitch**2 / width
    m = sum(a for _, a in sheets(values, layers, pitch))
    analytic = [wire(length, width, thick, dy, dz) for dy, dz in [(0, 0), (1, 0), (0, 0.2)]]
    xy = np.zeros((2, 2))
    z = np.array([[0.0, 0.3], [0.3, 1.6]])
    barrel = barrels(xy, z, np.full(2, 0.16), np.ones((2, 1)), 32)[0, 0]
    actual = [*m[0], barrel]
    analytic.append(cylindrical(1.6, 0.16))
    error = np.max(np.abs(np.array(actual) / analytic - 1))

    # Check signed interlayer summation, including empty space and interpolation parity.
    rng = np.random.default_rng(4145)
    charges = [
        merge(rng.integers(0, 120, (100, 2)), 0.1 * rng.standard_normal((100, 2, 2))) for _ in layers
    ]
    dense, _, _ = interactions(charges, layers, pitch, force_depth=0)
    sparse, _, _ = interactions(charges, layers, pitch, force_depth=2)
    sparse_delta = max(
        float(np.max(np.abs(a - b))) for (_, a), (_, b) in zip(dense, sparse, strict=True)
    )
    if not (error < 2e-6 and sparse_delta < 5e-6):
        raise ArithmeticError("Magnetic integral or multilevel comparison failed")
    return {
        "order": ["strip_self", "coplanar_mutual", "broadside_mutual", "split_barrel"],
        "independent_nh": analytic,
        "computed_nh": list(map(float, actual)),
        "max_relative_error": float(error),
        "sparse_max_abs_nh": sparse_delta,
    }


def cases():
    results = {}
    for name in CASES:
        report = board.solve_file(EX / f"{name}.json")
        row = next(iter(report["analyses"].values()))
        if row["status"] != "ok":
            raise ArithmeticError(f"{name} failed: {row['reasons']}")
        r = row["result"]
        results[name] = {
            "board_sha256": row["board_sha256"],
            "status": row["status"],
            "verdict": row["verdict"],
            "layers": len(report["board"]["layer_order"]),
            "partial_nh": r["partial_nh"],
            "mode_nh": r["mode_matrix"]["partial_nh"],
            "axial_nh": r["contributions"]["axial_nh"],
            "dc_resistance_ohm": r["dc_resistance_ohm"],
            "max_change_nh": float(np.max(r["mode_matrix"]["change_nh"])),
            "projection": r["quality"]["grid"]["projection"],
        }
    return results


def run(core):
    with backend(None):
        original = cases()
    with core.activate():
        compiled = cases()
    return {
        "scope": "board_partial_inductance_frozen_dc",
        "hardware_validation": "not_established",
        "backend": core.identity,
        "integrals": reference(),
        "python": original,
        "cpp17": compiled,
    }
