"""Full-width electrostatic P2 check of the *extracted* public microstrip windows.

Keep the original isolated geometry and two separate hypothetical perturbations.
No symmetry-plane boundary condition, SI mesh, fitted effective dielectric,
transmission line transfer function or numerical value from a device is used.
"""

from __future__ import annotations

from itertools import pairwise
from pathlib import Path

import numpy as np
from scipy.constants import c, epsilon_0
from scipy.sparse.linalg import splu
from tools.multilayer_replay import REF, read, sha, signed, write

from pcbphys.contract import digest

N = (6, 10, 16)
COATING_MM = 0.015
COATING_ER = 3.4
EXTENT = 48.0
TRIALS = ("bare", "guard", "coated")


def groups(report):
    sections = {}
    for name, data in sorted(report["demos"].items()):
        for idx, row in enumerate(data["windows"], 1):
            if row["status"] != "ok":
                continue
            if row["stackup"]["kind"] != "microstrip":
                raise ValueError("This check only covers the surface windows in this demo set")
            geo = {key: row[key] for key in ("width_mm", "gap_mm", "guard_mm", "stackup")}
            key = digest(geo)
            r = sections.setdefault(
                key, {"input": geo, "windows": [], "fast_z_ohm": row["z_quasistatic_ohm"]}
            )
            r["windows"].append(f"{name}#{idx}")
            np.testing.assert_allclose(r["fast_z_ohm"], row["z_quasistatic_ohm"], rtol=0, atol=1e-10)
    return sections


def _graded(a, b, n):
    return a + (b - a) * (0.5 - 0.5 * np.cos(np.linspace(0, np.pi, n + 1)))


def _corner(a, b, n):
    """Resolve the singular corner at a, also when b is to the left of a."""
    return a + (b - a) * np.linspace(0, 1, n + 1) ** 2.8


def _axis(parts):
    if any(abs(x[-1] - y[0]) > 1e-11 for x, y in pairwise(parts)):
        raise ValueError("Nonconforming segment")
    return np.concatenate([*(s[:-1] for s in parts), [parts[-1][-1]]])


def _mesh(spec, n):
    """Conform to conductor corners, ply interfaces and both hypothetical additions."""
    from skfem import MeshTri

    stack = spec["stackup"]
    t = stack["thickness_mm"]
    h = stack["height_mm"]
    g = spec["gap_mm"]
    w = spec["width_mm"]
    clear = spec["guard_mm"]
    d = COATING_MM
    outer = (g / 2 + w) if g is not None else w / 2
    if not (t > d and h > d and clear > h and (g is None or g > 2 * d)):
        raise ValueError("Incompatible section for coating study")
    parts = []
    if g is not None:
        parts.extend(
            [
                _graded(0, g / 2 - d, n),
                _corner(g / 2, g / 2 - d, n)[::-1],
                _corner(g / 2, g / 2 + w / 2, n),
                _corner(outer, outer - w / 2, n)[::-1],
            ]
        )
    else:
        parts.append(_corner(outer, 0, n)[::-1])
    # Resolve the side of the trace as well as the beginning of the side ground.
    parts.extend(
        [
            _corner(outer, outer + d, n),
            outer + np.geomspace(d, clear / 2, 2 * n + 1),
            _corner(outer + clear, outer + clear / 2, n)[::-1],
            outer + clear + np.r_[_corner(0, h, n)[:-1], np.geomspace(h, EXTENT * h - clear, 2 * n + 1)],
        ]
    )
    x = _axis(parts)
    down = np.cumsum([0.0, *[p["height_mm"] for p in stack["lower_plies"]]])
    low = _axis([_corner(a, b, 2 * n) if a == 0 else _graded(a, b, n) for a, b in pairwise(down)])
    up = _axis(
        [
            _corner(0, d, n),
            _corner(t, d, n)[::-1],
            _corner(t, t + d, n),
            t + np.geomspace(d, EXTENT * h, 4 * n + 1),
        ]
    )
    z = np.r_[-low[:0:-1], up]
    x = np.r_[-x[:0:-1], x]
    if min(np.diff(x).min(), np.diff(z).min()) < 1e-9 or abs(low[-1] - h) > 1e-12:
        raise ArithmeticError("Degenerate mesh")
    mesh = MeshTri.init_tensor(x, z)
    # Reflect the diagonal of the rectangular cells on the negative-x half
    # so the nominally symmetric capacitance matrix is symmetric to roundoff.
    cells = mesh.t.copy()
    left = mesh.p[0, cells].mean(axis=0) < 0
    right = cells[:, ~left]
    flip = np.arange(x.size * z.size).reshape(x.size, z.size)[::-1, :].ravel()
    if not np.allclose(mesh.p[:, flip], np.array([[-1], [1]]) * mesh.p, atol=1e-13, rtol=0):
        raise ArithmeticError("Unexpected tensor mesh ordering")
    cells[:, left] = flip[right]
    return MeshTri(mesh.p, cells), outer


def _capacitors(basis, metal, ground, eps):
    from skfem import BilinearForm, asm
    from skfem.helpers import dot, grad

    @BilinearForm
    def form(u, v, w):
        return w.er * dot(grad(u), grad(v))

    if np.max(metal.sum(axis=1) + ground.astype(int)) > 1 or not np.all(metal.any(axis=0)):
        raise ArithmeticError("Missing or overlapping terminals")
    active = ~(metal.any(axis=1) | ground)
    mat = asm(form, basis, er=eps[:, None]).tocsr()
    potential = metal.astype(float)
    rhs = -(mat @ potential)[active]
    potential[active] = splu(mat[active][:, active].tocsc()).solve(rhs)
    charge = mat @ potential
    capacitance = metal.T @ charge
    scale = np.max(np.abs(capacitance))
    err = (
        max(
            abs(charge.sum(axis=0)).max(),
            abs(charge[active]).max(),
            abs(capacitance - potential.T @ charge).max(),
            abs(capacitance - capacitance.T).max(),
            abs(capacitance - capacitance[::-1, ::-1]).max(),
        )
        / scale
    )
    if not np.isfinite(err) or err > 1e-7 or np.linalg.eigvalsh(capacitance)[0] <= 0:
        raise ArithmeticError("Electrode charge, energy or mirror symmetry failed")
    return {"pf_per_m": (capacitance * epsilon_0 * 1e12).tolist(), "residual": float(err)}


def solve_fields(spec, n):
    from skfem import Basis, ElementTriP2

    mesh, b = _mesh(spec, n)
    basis = Basis(mesh, ElementTriP2())
    x, y = basis.doflocs
    t = spec["stackup"]["thickness_mm"]
    w = spec["width_mm"]
    d = COATING_MM
    tol = 1e-10
    level = (y >= -tol) & (y <= t + tol)
    centers = [0.0] if spec["gap_mm"] is None else [-b + w / 2, b - w / 2]
    electrodes = np.column_stack([level & (abs(x - xc) <= w / 2 + tol) for xc in centers])
    ground = y <= (y.min() + tol)
    guards = level & (abs(x) >= b + spec["guard_mm"] - tol)
    xx, yy = mesh.p[:, mesh.t].mean(axis=1)
    unit = np.ones(len(yy))
    bare = unit.copy()
    start = 0
    for ply in spec["stackup"]["lower_plies"]:
        end = start + ply["height_mm"]
        bare[(-yy > start) & (-yy < end)] = ply["er"]
        start = end
    coated = bare.copy()
    cover = (yy > 0) & (yy < d)
    for xc in centers:
        cover |= (yy > 0) & (yy < t + d) & (abs(xx - xc) < w / 2 + d)
    coated[cover] = COATING_ER
    return {
        "n": n,
        "dofs": int(basis.N),
        "plates": {
            name: _capacitors(basis, electrodes, g, e)
            for name, g, e in [
                ("vacuum", ground, unit),
                ("bare", ground, bare),
                ("coated", ground, coated),
                ("guard_vacuum", ground | guards, unit),
                ("guard", ground | guards, bare),
            ]
        },
    }


def mode_values(level):
    plates = level["plates"]
    results = {}
    for name in TRIALS:
        a, b = [
            np.array(plates[k]["pf_per_m"]) * 1e-12
            for k in ("guard_vacuum" if name == "guard" else "vacuum", name)
        ]
        q = np.array([[1.0]]) if len(a) == 1 else np.array([[1.0, 1.0], [1.0, -1.0]]) / np.sqrt(2)
        air, bulk = [np.diag(q.T @ m @ q) for m in (a, b)]
        if np.min(bulk / air) < 1 or np.min(air) <= 0:
            raise ArithmeticError("Invalid effective permittivity")
        results[name] = {
            "z_ohm": (1 / (c * np.sqrt(air * bulk))).tolist(),
            "delay_ps_per_mm": (np.sqrt(bulk / air) * 1e9 / c).tolist(),
        }
    return results


def summary(records):
    def maximum(arr):
        return float(np.max(abs(np.asarray(arr))))

    rows = {}
    for key, r in records.items():
        fine, prior = [mode_values(level) for level in r["levels"][-1:-3:-1]]
        bare = np.array(fine["bare"]["z_ohm"])
        fast = np.array(r["fast_z_ohm"])
        rows[key] = {
            "max_bare_z_relative": maximum(fast / bare - 1),
            "max_final_grid_z_relative": max(
                maximum(np.array(fine[k]["z_ohm"]) / prior[k]["z_ohm"] - 1) for k in TRIALS
            ),
            **{
                f"max_{k}_z_relative": maximum(np.array(fine[k]["z_ohm"]) / bare - 1)
                for k in ("guard", "coated")
            },
            **{
                f"max_{k}_delta_grid_change_ohm": maximum(
                    (np.array(fine[k]["z_ohm"]) - bare)
                    - (np.array(prior[k]["z_ohm"]) - prior["bare"]["z_ohm"])
                )
                for k in ("guard", "coated")
            },
        }
    return {
        "unique_sections": len(records),
        "accepted_windows": sum(len(d["windows"]) for d in records.values()),
        **{k: max(v[k] for v in rows.values()) for k in next(iter(rows.values()))},
    }


def benchmark():
    import skfem

    report = read(REF / "windows.json")
    records = groups(report)
    for i, r in enumerate(records.values(), 1):
        levels = []
        for n in N:
            row = solve_fields(r["input"], n)
            row["modes"] = mode_values(row)
            levels.append(row)
        r["levels"] = levels
        print("External window section", i, "of", len(records), r["windows"][0], flush=True)
    return signed(
        {
            "format": "pcbphys.multilayer.window-fields/1",
            "script_sha256": sha(Path(__file__)),
            "windows_sha256": report["result_sha256"],
            "scope": "Full-width PEC sections in a 48H insulated box, no launches. Same nominal geometry and two separate hypothetical perturbations. No actual coating or side metal inferred.",
            "hardware_validation": "not_established",
            "assumptions": {
                "coating_mm": COATING_MM,
                "coating_er": COATING_ER,
                "coating_profile": "Rectangular conformal film on the top, sidewalls and exposed substrate",
                "guard": "Symmetric grounded copper beyond guard_mm on the signal layer. No coating.",
                "extent_h": EXTENT,
            },
            "scikit_fem": skfem.__version__,
            "records": records,
            "summary": summary(records),
        }
    )


if __name__ == "__main__":
    record = benchmark()
    write(REF / "window-fields.json", record)
    print(record["summary"])
