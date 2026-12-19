"""Independent, interface-conforming P2 triangle electrostatics of the four/six-layer coupons.

The reference solves for both potentials throughout the plane. No PCBPhys parser,
matrix, mode transfer recursion, capacitance or mesh is used by triangles().
"""

from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.constants import c, epsilon_0
from scipy.sparse.linalg import splu

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "artifacts/multilayer/reference/triangles.json"
# width, gap, plies from the trace outward on each side, side permittivity.
CASES = {
    "buried-4": (0.24, 0.76, ((0.20, 4.2),), ((0.20, 4.2),), 4.2),
    "buried-6": (0.24, 0.76, ((0.30, 4.4),), ((0.18, 3.7),), 3.7),
    "buried-6-wide": (0.24, 1.16, ((0.30, 4.4),), ((0.18, 3.7),), 3.7),
    "surface-4": (0.40, 0.60, ((0.20, 4.2),), (), None),
    "surface-6": (0.40, 0.60, ((0.16, 4.1),), (), None),
    "laminate": (0.24, 0.36, ((0.12, 3.4), (0.18, 4.5)), ((0.10, 4.0), (0.08, 3.8)), 3.85),
    "coated-core": (0.40, 0.35, ((0.04, 3.6), (0.16, 4.4)), (), None),
}
# Match the distributed SI tasks, including the air box over the surface pair.
EXTENT = 48.0
RESOLUTION = 12
REFINEMENTS = (5, 9, 15, 24)
T = 0.035
LENGTH_MM = 50.0


def _near(s, n):
    return s * np.linspace(0, 1, n + 1) ** 2


def _far(h, n):
    return np.r_[_near(h, n)[:-1], h * np.geomspace(1, EXTENT, 2 * n + 1)]


def _stack(plies, n):
    # Zero starts at the trace face. Mesh lines hit all material interfaces.
    values = [0.0]
    for i, (h, _) in enumerate(plies):
        values.extend(values[-1] + (_near(h, n)[1:] if not i else np.linspace(0, h, n + 1)[1:]))
    return np.asarray(values)


def triangles(case, n):
    from skfem import Basis, BilinearForm, ElementTriP2, MeshTri, asm
    from skfem.helpers import dot, grad
    from skfem.models.poisson import laplace

    width, gap, lower, upper, side = case
    unit = min([sum(h for h, _ in seq) for seq in (lower, upper) if seq])
    a = gap / 2
    b = a + width
    x = np.r_[
        a - _near(a, n)[::-1][:-1],
        a + width * (0.5 - 0.5 * np.cos(np.linspace(0, np.pi, 2 * n + 1)))[:-1],
        b + _far(unit, n),
    ]
    y = np.r_[
        -_stack(lower, n)[::-1][:-1],
        T * (0.5 - 0.5 * np.cos(np.linspace(0, np.pi, n + 1)))[:-1],
        T + (_stack(upper, n) if upper else _far(unit, n)),
    ]
    mesh = MeshTri.init_tensor(x, y)
    basis = Basis(mesh, ElementTriP2())
    xx, yy = basis.doflocs
    metal = (xx >= a - 1e-11) & (xx <= b + 1e-11) & (yy >= -1e-11) & (yy <= T + 1e-11)
    ground = yy <= y[0] + 1e-11
    if upper:
        ground |= yy >= y[-1] - 1e-11
    centroids = mesh.p[1, mesh.t].mean(axis=0)
    eps = np.full(len(centroids), side or 1.0, dtype=float)
    for d, plies in ((-centroids, lower), (centroids - T, upper)):
        start = 0.0
        for h, er in plies:
            eps[(d > start) & (d < start + h)] = er
            start += h

    @BilinearForm
    def dielectric(u, v, w):
        return w.eps * dot(grad(u), grad(v))

    air = asm(laplace, basis).tocsr()
    bulk = asm(dielectric, basis, eps=eps[:, None]).tocsr()
    result = []
    for odd in [False, True]:
        free = ~(metal | ground | ((xx < 1e-11) & odd))
        charge = []
        for matrix in (air, bulk):
            pot = metal.astype(float)
            rhs = -(matrix @ pot)[free]
            pot[free] = splu(matrix[free][:, free].tocsc()).solve(rhs)
            flux = matrix @ pot
            q = flux[metal].sum()
            if q <= 0 or max(abs(flux.sum()), np.max(abs(flux[free])), abs(q - pot @ flux)) / q > 1e-8:
                raise ArithmeticError("Charge equilibrium failed")
            charge.append(q * epsilon_0)
        c0, cs = charge
        result.append([1 / (c * np.sqrt(c0 * cs)), LENGTH_MM * 1e9 * np.sqrt(cs / c0) / c])
    return np.asarray(result), int(basis.N)


def predicted(case):
    from pcbphys.si.section import extract

    width, gap, lower, upper, side = case
    field = extract(
        kind="stripline" if upper else "microstrip",
        width_mm=width,
        gap_mm=gap,
        height_mm=sum(h for h, _ in lower),
        er=lower[0][1],
        thickness_mm=T,
        lower_plies=lower,
        upper_plies=upper,
        side_er=side,
        resolution=RESOLUTION,
        extent=EXTENT,
    )
    q = np.array([[1.0, 1.0], [1.0, -1.0]]) / np.sqrt(2)
    air, bulk = [np.diag(q.T @ matrix @ q) for matrix in (field.c0_f_m, field.c_f_m)]
    return np.column_stack([1 / (c * np.sqrt(air * bulk)), LENGTH_MM * 1e9 * np.sqrt(bulk / air) / c])


def benchmark():
    import skfem

    from pcbphys.si.analysis import si_code_hash

    records = {}
    for name, case in CASES.items():
        fast = predicted(case)
        refs = []
        for n in REFINEMENTS:
            values, dofs = triangles(case, n)
            refs.append(
                {
                    "n": n,
                    "dofs": dofs,
                    "values": values.tolist(),
                    "relative": (fast / values - 1).tolist(),
                }
            )
        records[name] = {"geometry": case, "fast": fast.tolist(), "triangles": refs}
    return {
        "format": "pcbphys.multilayer.triangles/1",
        "code_sha256": si_code_hash(),
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "scikit_fem": skfem.__version__,
        "length_mm": LENGTH_MM,
        "thickness_mm": T,
        "extent_h": EXTENT,
        "resolution": RESOLUTION,
        "columns": ["z_ohm", "delay_ps"],
        "rows": ["even", "odd"],
        "scope": "Ideal PEC cross sections. Independent P2 triangles with the same insulated outer boundary. No measurements.",
        "records": records,
    }


if __name__ == "__main__":
    data = benchmark()
    DEST.parent.mkdir(parents=True, exist_ok=True)
    DEST.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n", encoding="utf8", newline="\n")
    for name, row in data["records"].items():
        print(name, [float(np.max(abs(np.array(r["relative"])))) for r in row["triangles"]])
