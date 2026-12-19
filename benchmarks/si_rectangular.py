"""Independent finite-thickness P1 triangle electrostatics for three test geometries.

Optional dependency scikit-fem. No layer eigenfunctions or assembled operators
are shared with the SI package. Benchmarks use matched finite outer boundaries.
"""

from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.constants import c, epsilon_0
from scipy.sparse.linalg import splu

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "artifacts/si/reference/rectangular.json"


def _near(length, n):
    return length * np.linspace(0, 1, n + 1) ** 2


def _far(extent, n):
    return np.concatenate([_near(1, n), np.geomspace(1, extent, 2 * n + 1)[1:]])


def finite_element(case, n, extent=24.0):
    from skfem import Basis, ElementTriP1, MeshTri, asm
    from skfem.models.poisson import laplace

    h = case["height_mm"]
    w, t = case["width_mm"] / h, case["thickness_mm"] / h
    g, strip = case["gap_mm"], case["kind"] == "stripline"
    er = case["er"]
    a = 0.0 if g is None else g / (2 * h)
    b = a + w / 2 if g is None else a + w
    # Common normalized domain. P1 triangles exactly align to all interfaces.
    gap = a - _near(a, n)[::-1] if g is not None else np.array([0.0])
    middle = np.linspace(a, b, 2 * n + 1)
    trace = a + (b - a) * (0.5 - 0.5 * np.cos(np.pi * (middle - a) / (b - a)))
    x = np.r_[gap[:-1], trace[:-1], b + _far(extent, n)]
    y = np.r_[
        1 - _near(1, n)[::-1][:-1],
        1 + t * (0.5 - 0.5 * np.cos(np.linspace(0, np.pi, n + 1)))[:-1],
        1 + t + (_near(1, n) if strip else _far(extent, n)),
    ]
    mesh = MeshTri.init_tensor(x, y)
    basis = Basis(mesh, ElementTriP1())
    xpos, ypos = basis.doflocs
    electrode = (xpos >= a - 1e-10) & (xpos <= b + 1e-10) & (ypos >= 1 - 1e-10) & (ypos <= 1 + t + 1e-10)
    grounded = ypos == 0
    if strip:
        grounded |= ypos == y[-1]
    full = asm(laplace, basis).tocsr()
    if strip:
        substrate = full
    else:
        below = mesh.elements_satisfying(lambda v: v[1] < 1.0)
        substrate = asm(laplace, basis.with_elements(below)).tocsr()
    weighted = full + (er - 1) * substrate
    f = epsilon_0 * (2 if g is None else 1)
    modes = []
    for odd in [False] if g is None else [False, True]:
        free = ~(grounded | electrode | ((xpos == 0) & odd))
        result = []
        for k in (full, weighted):
            pot = electrode.astype(float)
            rhs = -(k @ pot)[free]
            pot[free] = splu(k[free][:, free].tocsc()).solve(rhs)
            flux = k @ pot
            q = flux[electrode].sum()
            if q <= 0 or np.max(abs(flux[free])) / q > 1e-8 or abs(flux.sum()) / q > 1e-8:
                raise ArithmeticError("P1 equilibrium failure")
            result.append(float(q * f))
        vacuum, loaded = result
        modes.append(
            [
                1 / (c * np.sqrt(vacuum * loaded)),
                loaded / vacuum,
                er * f * (pot @ (substrate @ pot)) / loaded,
            ]
        )
    return np.array(modes), int(basis.N)


def benchmark():
    import skfem

    from pcbphys.si.analysis import si_code_hash
    from pcbphys.si.section import extract

    records = []
    for kind, gap, wt in (("microstrip", None, 0.4), ("microstrip", 0.3, 0.4), ("stripline", 0.2, 0.2)):
        case = {
            "kind": kind,
            "height_mm": 0.2,
            "width_mm": wt,
            "gap_mm": gap,
            "er": 4.2,
            "thickness_mm": 0.035,
        }
        extent = 24.0
        field = extract(**case, resolution=16, extent=extent)
        q = np.ones((1, 1)) if gap is None else np.array([[1, 1], [1, -1]]) / np.sqrt(2)
        air, bulk, sub = [np.diag(q.T @ a @ q) for a in (field.c0_f_m, field.c_f_m, field.csub_f_m)]
        pred = np.column_stack([1 / (c * np.sqrt(air * bulk)), bulk / air, sub / bulk])
        row = {"geometry": case, "extent_h": extent, "si": pred.tolist(), "triangles": []}
        for n in (8, 16, 32):
            independent, nodes = finite_element(case, n, extent)
            row["triangles"].append(
                {
                    "n": n,
                    "nodes": nodes,
                    "reference": independent.tolist(),
                    "relative_difference": (pred / independent - 1).tolist(),
                }
            )
        records.append(row)
    return {
        "format": "pcbphys.si.rectangular/1",
        "code_sha256": si_code_hash(),
        "benchmark_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "columns": ["z_ohm", "effective_er", "substrate_participation"],
        "modes": "single or [even, odd]",
        "scikit_fem": skfem.__version__,
        "scope": "Two discretizations of the same ideal PEC field problem, not physical measurements.",
        "records": records,
    }


if __name__ == "__main__":
    data = benchmark()
    DEST.parent.mkdir(parents=True, exist_ok=True)
    DEST.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for rec in data["records"]:
        print(
            rec["geometry"],
            [float(np.max(abs(np.array(r["relative_difference"])))) for r in rec["triangles"]],
        )
