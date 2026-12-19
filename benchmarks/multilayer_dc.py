"""Independent axial-via check. Only the dimension schedule and final scores are shared.

On each sheet prescribe 1 V at a time to rim and contact electrodes, solve a
P2 Dirichlet problem in the remaining copper and retain the small terminal
admittance matrix. Connect sheets with circular resistive barrels only after
eliminating all sheet interiors. No KiCad parser, mesh or solver is imported
from PCBPhys. Repeated inner sheets and reflected outer ends share one field solve.
"""

from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import splu
from scipy.spatial import Delaunay

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "artifacts/multilayer"
OUTPUT = BASE / "reference/dc.json"
RHO = 1.724e-5  # ohm mm
THICKNESS = 0.035
RIM, BORE = 0.17, 0.15
Z = {4: (0.0, 0.235, 0.47, 1.565), 6: (0.0, 0.195, 0.41, 0.745, 1.37, 1.565)}
SIZES = (32, 64, 128, 192)
# The 6 mm KiCad fill has a two-chord rounded corner from the 0.148 mm minimum width.
OUTLINE = np.array(
    [
        [-2.978326, -2.978326],
        [-2.926, -3],
        [2.926, -3],
        [2.978326, -2.978326],
        [3, -2.926],
        [3, 2.926],
        [2.978326, 2.978326],
        [2.926, 3],
        [-2.926, 3],
        [-2.978326, 2.978326],
        [-3, 2.926],
        [-3, -2.926],
    ]
)
TAP = np.array([[-0.3, -2.5], [0.3, -2.5], [0.3, -2.0], [-0.3, -2.0]])


def _sha(path):
    return sha256(path.read_bytes()).hexdigest()


def _area(ring):
    x, y = ring.T
    return abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1))) * 0.5


def _edge_points(ring, h):
    parts = []
    for a, b in zip(ring, np.roll(ring, -1, axis=0), strict=True):
        length = np.linalg.norm(a - b)
        parts.append(np.linspace(a, b, int(np.ceil(length / h)), endpoint=False))
    return np.vstack(parts)


def _circle(x, r, n):
    theta = np.arange(n) * 2 * np.pi / n
    return np.column_stack([x + r * np.cos(theta), r * np.sin(theta)])


def _loops(kind, n, h):
    if kind == "annulus":
        return _circle(0, 0.6, 2 * n), [_circle(0, RIM, n)]
    if kind == "lead":
        a = _circle(0, 0.6, n)[n // 4 : 3 * n // 4 + 1]
        b = _circle(5, 0.6, n)[np.arange(-n // 4, n // 4 + 1)]
        x = np.linspace(0, 5, int(np.ceil(5 / h)) + 1)[1:-1]
        lower = np.column_stack([x, np.full_like(x, -0.6)])
        upper = np.column_stack([x[::-1], np.full_like(x, 0.6)])
        return np.vstack([a, lower, b, upper]), [_circle(0, 0.2, n), _circle(5, RIM, n)]
    if kind == "plane":
        return _edge_points(OUTLINE, h), [
            _circle(-1, RIM, n),
            _circle(1, RIM, n),
            _edge_points(TAP, h / 3),
        ]
    raise ValueError("Unknown sheet")


def mesh(kind, n):
    """Delaunay with explicit simple loops and topology/area checks on all cutouts."""
    from skfem import MeshTri

    h = 6 / n
    outer, holes = _loops(kind, n, h)
    x0, y0 = outer.min(axis=0)
    x1, y1 = outer.max(axis=0)
    y, x = np.meshgrid(np.arange(y0 + h * 0.45, y1, h * np.sqrt(3) / 2), np.arange(x0 + h * 0.45, x1, h))
    x[:, ::2] += h / 2
    x, y = x.ravel(), y.ravel()
    if kind == "plane":
        keep = np.ones(len(x), dtype=bool)
        for a, b in zip(OUTLINE, np.roll(OUTLINE, -1, axis=0), strict=True):
            dx, dy = b - a
            keep &= dx * (y - a[1]) - dy * (x - a[0]) > h * 0.31 * np.hypot(dx, dy)
        keep &= (abs(x) > 0.3 + h * 0.3) | (y < -2.5 - h * 0.3) | (y > -2 + h * 0.3)
        for xpart in (-1, 1):
            keep &= np.hypot(x - xpart, y) > RIM + h * 0.32
    elif kind == "lead":
        keep = np.hypot(x - np.clip(x, 0, 5), y) < 0.6 - h * 0.31
        keep &= (np.hypot(x, y) > 0.2 + h * 0.32) & (np.hypot(x - 5, y) > RIM + h * 0.32)
    else:
        keep = (np.hypot(x, y) < 0.6 - h * 0.31) & (np.hypot(x, y) > RIM + h * 0.32)
    points = np.vstack([outer, *holes, np.column_stack([x[keep], y[keep]])])
    boundaries = []
    start = 0
    for ring in [outer, *holes]:
        idx = np.arange(start, start + len(ring))
        boundaries.append(idx)
        start += len(ring)
    tri = Delaunay(points).simplices
    inside = np.ones(len(tri), bool)
    for idx in boundaries[1:]:
        inside &= ~np.all((tri >= idx[0]) & (tri <= idx[-1]), axis=1)
    tri = tri[inside]
    mesh = MeshTri(points.T.copy(), tri.T.copy())
    facets = mesh.facets[:, mesh.boundary_facets()].T
    actual = {tuple(k) for k in np.sort(facets, axis=1)}
    expected = {
        tuple(sorted(k)) for group in boundaries for k in zip(group, np.roll(group, -1), strict=True)
    }
    if actual != expected or mesh.nvertices != len(points):
        raise ArithmeticError("Boundary reconstruction failed")
    u, v = (points[tri[:, i]] - points[tri[:, 0]] for i in (1, 2))
    area = float(np.sum(abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])) / 2)
    if abs(area - _area(outer) + sum(map(_area, holes))) > 1e-9:
        raise ArithmeticError("Missing copper or contact void")
    electrodes = boundaries if kind == "annulus" else boundaries[1:]
    groups = [mesh.boundary_facets()[np.isin(facets, group).all(axis=1)] for group in electrodes]
    return mesh, groups, area


def condense(kind, n):
    from skfem import Basis, ElementTriP2, asm
    from skfem.models.poisson import laplace

    domain, electrodes, area = mesh(kind, n)
    basis = Basis(domain, ElementTriP2())
    stiffness = asm(laplace, basis).tocsr() * (THICKNESS / RHO)
    u = np.zeros((basis.N, len(electrodes)))
    for i, edge in enumerate(electrodes):
        u[basis.get_dofs(facets=edge).all(), i] = 1.0
    free = u.sum(axis=1) == 0
    rhs = -(stiffness @ u)[free]
    solve = splu(stiffness[free][:, free].tocsc())
    u[free] = solve.solve(rhs)
    flux = stiffness @ u
    admittance = u.T @ flux
    current_scale = np.max(abs(admittance))
    residual = float(np.max(abs(flux[free])) / current_scale)
    if residual > 1e-9 or np.max(abs(u.sum(axis=1) - 1)) > 1e-9:
        raise ArithmeticError("Sheet field residual")
    if np.max(abs(admittance.sum(axis=1))) > 1e-8 * current_scale:
        raise ArithmeticError("Unbalanced electrode currents")
    # Remove roundoff while imposing reciprocity and the nullspace exactly.
    admittance = (admittance + admittance.T) / 2
    np.fill_diagonal(admittance, 0)
    np.fill_diagonal(admittance, -admittance.sum(axis=1))
    probe = (basis.probes(np.array([[2.0], [0.0]])) @ u)[0].tolist() if kind == "lead" else None
    return {
        "dofs": int(basis.N),
        "residual": residual,
        "area_mm2": area,
        "admittance_s": admittance.tolist(),
        "probe": probe,
    }


def assemble(sheets, n):
    """Source, sink, inner taps, left rims from top to bottom, then right rims."""
    y = np.zeros((3 * n, 3 * n))

    def add(ids, block):
        y[np.ix_(ids, ids)] += block

    a, b = list(range(n, 2 * n)), list(range(2 * n, 3 * n))
    lead = np.array(sheets["lead"]["admittance_s"])
    inner = np.array(sheets["plane"]["admittance_s"])
    add([0, a[0]], lead)
    add([1, b[-1]], lead)
    for i in range(1, n - 1):
        add([a[i], b[i], i + 1], inner)
    resistance = RHO * np.diff(Z[n]) / (np.pi * (RIM**2 - BORE**2))
    for ids in (a, b):
        for j, r in enumerate(resistance):
            add(ids[j : j + 2], np.array([[1.0, -1.0], [-1.0, 1.0]]) / r)
    # Ground the shared source. Each column extracts 1 A at its own terminal.
    inj = np.zeros((len(y), n - 1))
    inj[0] = 1
    inj[1:n] = -np.eye(n - 1)
    voltage = np.zeros_like(inj)
    voltage[1:] = np.linalg.solve(y[1:, 1:], inj[1:])
    z = -voltage[1:n]
    weights = np.asarray(sheets["lead"]["probe"])
    h = weights @ (voltage[[0, a[0]]] - voltage[[1, b[-1]]])
    via = np.vstack([-np.diff(voltage[ids], axis=0) / resistance[:, None] for ids in (a, b)])
    residual = float(np.max(abs(y @ voltage - inj)))
    if residual > 1e-9 or np.linalg.eigvalsh(z)[0] <= 0:
        raise ArithmeticError("Invalid connected network")
    return {
        "z_ohm": z.tolist(),
        "sense_ohm": h.tolist(),
        "via_a_per_a": via.tolist(),
        "max_kcl_a": residual,
    }


def compared(n, result):
    file = BASE / f"supply-{n}.json"
    fast = json.loads(file.read_bytes())
    if (
        [row["z_mm"] for row in fast["specification"]["layers"]] != list(Z[n])
        or not all(row["model"] == "axial" for row in fast["links"])
        or fast["status"] != "ok"
        or [p["id"] for p in fast["ports"]] != ["through", *[f"tap{i}" for i in range(1, n - 1)]]
        or [r["id"] for r in fast["links"]] != ["V1"] * (n - 1) + ["V2"] * (n - 1)
    ):
        raise ValueError("Expected axial coupon ports and layers")
    diff_z = np.asarray(fast["z_ohm"]) - result["z_ohm"]
    diff_h = np.asarray(fast["h_ohm"][0]) - result["sense_ohm"]
    diff_i = np.array([row["a_per_a"] for row in fast["links"]]) - result["via_a_per_a"]
    return {
        "result_sha256": fast["result_sha256"],
        "through_difference_ohm": float(diff_z[0, 0]),
        "max_z_difference_ohm": float(np.max(abs(diff_z))),
        "max_z_relative": float(np.max(abs(diff_z / result["z_ohm"]))),
        "max_sense_difference_ohm": float(np.max(abs(diff_h))),
        "max_sense_relative": float(np.max(abs(diff_h / result["sense_ohm"]))),
        "max_current_difference_a_per_a": float(np.max(abs(diff_i))),
    }


def reduced(sheets):
    analytical = RHO / (2 * np.pi * THICKNESS) * np.log(0.6 / RIM)
    ring = 1 / sheets["annulus"]["admittance_s"][0][0]
    results = {}
    for n in Z:
        r = assemble(sheets, n)
        results[str(n)] = {**r, "comparison": compared(n, r)}
    return {
        "sheets": sheets,
        "annulus_ohm": ring,
        "annulus_exact_ohm": float(analytical),
        "annulus_relative": float(ring / analytical - 1),
        "boards": results,
    }


def summary(levels):
    fine, prev = (levels[str(n)]["boards"] for n in SIZES[-1:-3:-1])
    return {
        "levels": len(levels),
        "fine_ring_relative": abs(levels[str(SIZES[-1])]["annulus_relative"]),
        "max_refinement_z_ohm": max(
            float(np.max(abs(np.asarray(fine[key]["z_ohm"]) - prev[key]["z_ohm"]))) for key in fine
        ),
        "max_refinement_sense_ohm": max(
            float(np.max(abs(np.asarray(fine[key]["sense_ohm"]) - prev[key]["sense_ohm"])))
            for key in fine
        ),
        **{
            k: max(fine[key]["comparison"][k] for key in fine)
            for k in fine["4"]["comparison"]
            if k.startswith("max_")
        },
    }


def benchmark():
    import scipy
    import skfem

    levels = {}
    for n in SIZES:
        sheets = {kind: condense(kind, n) for kind in ("annulus", "lead", "plane")}
        levels[str(n)] = reduced(sheets)
    return {
        "format": "pcbphys.multilayer.dc-check/1",
        "script_sha256": _sha(Path(__file__)),
        "scipy": scipy.__version__,
        "scikit_fem": skfem.__version__,
        "levels": levels,
        "summary": summary(levels),
        "scope": "Independent coupon sheet P2 fields and port reduction, ideal contacts and equipotential plated via rims. Axial model only. No thermal model or measurements.",
    }


if __name__ == "__main__":
    data = benchmark()
    OUTPUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf8", newline="\n")
    print(data["summary"])
