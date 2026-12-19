"""Independent C0 copper volume solve with top-only, equipotential current contacts.

The 3-D trial space is P1(triangle) x P1(depth) on every prism. A complete
discrete Neumann eigenbasis of the depth pencil block-diagonalizes the bulk.
Contact reactions are the only coupling between the modes. The full bulk
is retained, including the copper directly under the top electrodes.

This is a research cross-check for one frozen board, not a KiCad importer.
No PCBPhys mesh, stiffness matrix or probe implementation is imported here.
"""

from __future__ import annotations

import gc
import hashlib
import json
import os
import platform
from itertools import pairwise
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import gmsh
import numpy as np
import scipy
import sexpdata
import shapely as sh
import skfem
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, gmres, splu
from skfem import Basis, ElementTriP1, MeshTri, asm
from skfem.models.poisson import laplace, mass

ROOT = Path(__file__).resolve().parents[2]
DESIGN = ROOT / "examples/return_coupon"
BOARD = DESIGN / "return_coupon.kicad_pcb"
SPEC = DESIGN / "return_coupon.json"
SHEET_REPORT = ROOT / "artifacts/return_coupon.json"
THICKNESS = 0.035  # mm
RHO = 1.724e-5  # ohm mm
PADS = ("STAR", "POWER", "ANALOG", "REMOTE", "ADC", "LOCAL")
CASES = {
    "power_only": [0.1, 0.0],
    "analog_only": [0.0, 0.1],
    "opposed": [0.1, -0.1],
    "balanced": [0.1, 0.1],
}


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _children(item, key):
    return [c for c in item if isinstance(c, list) and str(c[0]) == key]


def _child(item, key):
    (value,) = _children(item, key)
    return value[1:]


def geometry():
    """Read exactly the nine F.Cu segments and six square pads of revision C0."""
    board = sexpdata.loads(BOARD.read_text(encoding="utf-8"))
    tracks = []
    for line in _children(board, "segment"):
        if _child(line, "layer") != ["F.Cu"] or _child(line, "net") != [1]:
            raise ValueError("Unexpected track on C0")
        start, end = _child(line, "start"), _child(line, "end")
        (width,) = _child(line, "width")
        tracks.append(sh.LineString([start, end]).buffer(width / 2, quad_segs=32))
    lands = {}
    for part in _children(board, "footprint"):
        pad = [None, *_child(part, "pad")]
        (ref,) = [c[2] for c in _children(part, "property") if c[1] == "Reference"]
        x, y = _child(part, "at")
        w, h = _child(pad, "size")
        if _child(pad, "at") != [0, 0] or str(pad[3]) != "rect" or _child(pad, "net")[0] != 1:
            raise ValueError("Unexpected pad on C0")
        lands[PADS[int(ref[2:]) - 1]] = sh.box(x - w / 2, y - h / 2, x + w / 2, y + h / 2)
    if (
        len(tracks) != 9
        or set(lands) != set(PADS)
        or any(_children(board, kind) for kind in ("via", "zone", "arc"))
    ):
        raise ValueError("The reference only supports the frozen C0 coupon")
    copper = sh.union_all([*tracks, *lands.values()])
    if copper.geom_type != "Polygon" or len(copper.interiors) or not copper.is_valid:
        raise ValueError("C0 must be one simply connected polygon")
    return copper, lands


def _facets(copper, lands):
    """Subdivide at pad boundaries. Every integration triangle lies in one face."""
    outlines = sh.union_all([copper.boundary, *[p.boundary for p in lands.values()]])
    faces = sh.get_parts(sh.polygonize(sh.get_parts(outlines)))
    if abs(sum(p.area for p in faces) - copper.area) > 1e-8:
        raise ValueError("Unexpected subdivision on C0")
    return faces


def _size(x, y, bulk, contact):
    # Only the left edge of each right-hand force pad adjoins free copper.
    # STAR is surrounded by copper on all four sides.
    d = min(
        abs(max(abs(x - 105), abs(y - 77)) - 1.5),
        max(abs(x - 149.5), abs(abs(y - 77) - 7) - 1.5),
    )
    # Neck/arm reentrant corners and the pickoff roots need independent grading.
    u = abs(abs(y - 77) - 0.5)
    v = abs(abs(y - 77) - 3.0)
    corner = min(
        max(abs(abs(x - 125) - 4.04), u),
        max(abs(x - 143), v),
        max(abs(abs(x - 141) - 0.2), v),
        max(abs(abs(x - 114) - 0.2), abs(y - 74)),
    )
    return min(bulk, contact + 0.36 * d, 0.055 * bulk + 0.24 * corner)


def triangulate(copper, lands, bulk, contact):
    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.model.add("C0")
        for key, value in {
            "General.Terminal": 0,
            "General.NumThreads": 1,
            "Mesh.MaxNumThreads2D": 1,
            "Mesh.Algorithm": 6,
            "Mesh.MeshSizeExtendFromBoundary": 0,
            "Mesh.MeshSizeFromPoints": 0,
            "Mesh.MeshSizeFromCurvature": 0,
        }.items():
            gmsh.option.setNumber(key, value)
        geo = gmsh.model.geo
        points, edges = {}, {}

        def loop(ring):
            ids = []
            for xy in ring.coords:
                if xy not in points:
                    points[xy] = geo.addPoint(*xy, 0)
                ids.append(points[xy])
            lines = []
            for a, b in pairwise(ids):
                if (a, b) not in edges:
                    edges[a, b] = geo.addLine(a, b)
                    edges[b, a] = -edges[a, b]
                lines.append(edges[a, b])
            return geo.addCurveLoop(lines)

        tags = {}
        for face in _facets(copper, lands):
            face = sh.orient_polygons(face)
            title = next((n for n, p in lands.items() if p.covers(face.representative_point())), None)
            surface = geo.addPlaneSurface([loop(face.exterior), *map(loop, face.interiors)])
            tags[surface] = title
        geo.synchronize()
        gmsh.model.mesh.setSizeCallback(lambda dim, tag, x, y, z, lc: _size(x, y, bulk, contact))
        gmsh.model.mesh.generate(2)
        node_ids, coords, _ = gmsh.model.mesh.getNodes()
        order = node_ids.argsort()
        xy = coords.reshape(-1, 3)[order, :2].copy()
        pieces, labels = [], []
        for tag, name in tags.items():
            kind, _, vertices = gmsh.model.mesh.getElements(dim=2, tag=tag)
            if list(kind) != [2]:
                raise ValueError("Only linear triangles supported")
            cells = np.searchsorted(node_ids[order], vertices[0]).reshape(-1, 3)
            pieces.append(cells)
            labels.extend([name] * len(cells))
        tri, zones = np.vstack(pieces), np.asarray(labels, dtype=object)
    finally:
        gmsh.finalize()
    u, v = (xy[tri[:, i]] - xy[tri[:, 0]] for i in [1, 2])
    areas = np.abs(u[:, 0] * v[:, 1] - v[:, 0] * u[:, 1]) * 0.5
    if min(areas) <= 0 or abs(areas.sum() - copper.area) > 1e-8:
        raise ValueError("Invalid triangulation area")
    for name, land in lands.items():
        if abs(areas[zones == name].sum() - land.area) > 1e-9:
            raise ValueError("Missing pad triangle")
    return xy, tri, zones, areas


def _lu(a):
    return splu(a.tocsc(), permc_spec="COLAMD", diag_pivot_thresh=0.0)


def _depth(nz):
    """Consistent 1-D FEM matrices. Quadratic grading resolves the top edge singularity."""
    z = THICKNESS * np.linspace(0.0, 1.0, nz + 1) ** 2
    m = np.zeros((len(z), len(z)))
    k = np.zeros_like(m)
    for i, dz in enumerate(np.diff(z)):
        block = np.s_[i : i + 2, i : i + 2]
        m[block] += dz * np.array([[2, 1], [1, 2]]) / 6
        k[block] += np.array([[1, -1], [-1, 1]]) / dz
    lam, phi = eigh(k, m)
    phi[:, 0], lam[0] = 1 / np.sqrt(THICKNESS), 0.0
    np.testing.assert_allclose(phi.T @ m @ phi, np.eye(len(z)), atol=1e-10)
    return z, m, k, lam, phi


def _constraint(n, groups):
    """Expand free-node potentials and two terminal voltages. STAR has zero voltage."""
    contact = np.concatenate(groups)
    free = np.setdiff1d(np.arange(n), contact)
    if len(np.unique(contact)) != len(contact):
        raise ValueError("Distinct contacts must not share nodes")
    rows = np.r_[free, groups[1], groups[2]]
    cols = np.r_[
        np.arange(len(free)), np.full(len(groups[1]), len(free)), np.full(len(groups[2]), len(free) + 1)
    ]
    lift = csr_matrix((np.ones(len(cols)), (rows, cols)), shape=(n, len(free) + 2))
    rhs = np.zeros((lift.shape[1], 2))
    rhs[-2:] = np.eye(2)
    return lift, rhs, contact, free


def _max(a):
    return float(np.max(np.abs(a)))


def _probe(xy, tri, zones, areas):
    """Integrate linear top-facet traces over each area by vertex quadrature."""
    weights = []
    for pad in PADS[3:]:
        selected = zones == pad
        w = np.repeat(areas[selected] / (3 * areas[selected].sum()), 3)
        weights.append(np.bincount(tri[selected].ravel(), weights=w, minlength=len(xy)))
    remote, adc, local = weights
    return np.array([adc - remote, adc - local])


def _terminals(reactions, groups, free):
    totals = np.array([reactions[g].sum(axis=0) for g in groups])
    expected = np.array([[-1, -1], [1, 0], [0, 1]])
    return {
        "currents_a_per_unit_a": totals.tolist(),
        "max_terminal_error_a": _max(totals - expected),
        "max_free_top_residual_a": _max(reactions[free]),
    }


def _output(z, h, checks):
    return {
        "z_ohm": z.tolist(),
        "h_ohm": h.tolist(),
        "observations_uv": {key: (1e6 * (h @ current)).tolist() for key, current in CASES.items()},
        "checks": checks,
    }


def _solve(k, m, groups, probe, nz, *, compare_direct=False):
    """Apply the exact discrete modal reduction and recover every depth plane."""
    n = k.shape[0]
    lift, rhs, contact, free = _constraint(n, groups)
    ks = k * (THICKNESS / RHO)
    solve_plane = _lu(lift.T @ ks @ lift).solve
    sheet = lift @ solve_plane(rhs)
    q0 = ks @ sheet
    z_sheet = sheet[[g[0] for g in groups[1:]]]
    sheet_checks = _terminals(q0, groups, free)
    sheet_checks["max_power_mismatch_relative"] = _max(sheet.T @ q0 - z_sheet) / _max(z_sheet)
    depth, mz, kz, lam, phi = _depth(nz)
    # For mode j>0 the projected volume problem is SPD even with insulated sides.
    blocks = [_lu(k + v * m) for v in lam[1:]]
    weights = RHO * phi[0, 1:] ** 2
    if np.min(weights) <= 0:
        raise ValueError("Degenerate thickness modes")

    def scatter(q):
        r = np.zeros((n, *q.shape[1:]))
        r[contact] = q
        return r

    def response(q):
        r = scatter(q)
        return sum(w * factor.solve(r) for w, factor in zip(weights, blocks))

    def action(q):
        # Re-equilibrate the mean plane after lifting the top-only correction.
        # S = Ks - Ks L (L^T Ks L)^-1 L^T Ks annihilates constant pad voltages.
        g = scatter(response(q)[contact])
        v = g - lift @ solve_plane(lift.T @ (ks @ g))
        return q + (ks @ v)[contact]

    operator = LinearOperator((len(contact), len(contact)), action, dtype=float)
    currents, iterations = [], []
    for drive in q0[contact].T:
        log = []
        q, info = gmres(
            operator,
            drive,
            x0=drive,
            restart=45,
            maxiter=12,
            rtol=3e-11,
            atol=1e-14,
            callback=log.append,
            callback_type="pr_norm",
        )
        if info:
            raise ArithmeticError(f"GMRES failed, last residual {log[-1]}")
        currents.append(q)
        iterations.append(len(log))
    q = np.column_stack(currents)
    fields = np.zeros((nz + 1, n, 2))
    for j, (factor, w) in enumerate(zip(blocks, weights), start=1):
        value = w * factor.solve(scatter(q))
        fields += (phi[:, j] / phi[0, j])[:, None, None] * value
    g = scatter(fields[0, contact])
    mean = lift @ solve_plane(rhs + lift.T @ (ks @ g)) - g
    fields += mean
    blocks.clear()
    top = fields[0]
    z = top[[g[0] for g in groups[1:]]]
    # Reassemble each weak-form nodal reaction in physical z coordinates, not
    # the transformed basis. Check bottom, interior and unloaded top separately.
    values = fields.transpose(1, 0, 2).reshape(n, -1)
    grad = (k @ values).reshape(n, nz + 1, 2).transpose(1, 0, 2)
    residual = np.einsum("ij,jkl->ikl", mz, grad) / RHO
    # Difference form avoids cancellation of the almost constant mean component.
    dz = np.diff(depth)
    jump = np.diff(fields, axis=0)
    source = m @ jump.transpose(1, 0, 2).reshape(n, -1)
    flux = source.reshape(n, nz, 2).transpose(1, 0, 2) / (dz[:, None, None] * RHO)
    residual[1:] += flux
    residual[:-1] -= flux
    checks = _terminals(residual[0], groups, free)
    checks["max_interior_and_bottom_residual_a"] = _max(residual[1:])
    checks["max_reaction_mismatch_a"] = _max(residual[0, contact] - q)
    checks["max_nonuniform_contact_v"] = max(_max(top[c] - top[c[0]]) for c in groups)
    checks["max_reciprocity_error_ohm"] = _max(z - z.T)
    longitudinal = np.einsum("ina,ij,jnb->ab", fields, mz, grad) / RHO
    normal = np.einsum("ina,inb->ab", jump, flux)
    gram = longitudinal + normal
    checks["max_power_mismatch_relative"] = _max(gram - z) / _max(z)
    checks["normal_loss_matrix_w_per_a2"] = normal.tolist()
    if compare_direct:
        from scipy.sparse import kron

        system = (kron(mz, k) + kron(kz, m)).tocsr() / RHO
        lifting, b, _, _ = _constraint(system.shape[0], groups)
        direct = lifting @ _lu(lifting.T @ system @ lifting).solve(b)
        checks["max_direct_prism_difference_v"] = _max(fields.reshape(-1, 2) - direct)
        np.testing.assert_allclose(fields.reshape(-1, 2), direct, rtol=1e-9, atol=1e-13)
    if (
        max(
            checks["max_terminal_error_a"],
            checks["max_free_top_residual_a"],
            checks["max_interior_and_bottom_residual_a"],
            checks["max_reaction_mismatch_a"],
            checks["max_power_mismatch_relative"],
            checks["max_reciprocity_error_ohm"],
            checks["max_nonuniform_contact_v"],
            sheet_checks["max_terminal_error_a"],
            sheet_checks["max_power_mismatch_relative"],
        )
        > 1e-7
    ):
        raise ArithmeticError(f"Conservation check failed {checks}")
    return {
        "depth_mm": depth.tolist(),
        "gmres_iterations": iterations,
        "paired_sheet": _output(z_sheet, probe @ sheet, sheet_checks),
        "solid": _output(z, probe @ top, checks),
        "solid_minus_paired_sheet_z_uohm": ((z - z_sheet) * 1e6).tolist(),
        "solid_minus_paired_sheet_h_uohm": ((probe @ (top - sheet)) * 1e6).tolist(),
        "top_minus_bottom_h_uohm": ((probe @ (fields[0] - fields[-1])) * 1e6).tolist(),
    }


def _direct_check():
    """Cross-check vertical elimination against one monolithic 3-D sparse solve."""
    x, y = np.linspace(0, 0.3, 21), np.linspace(0, 0.09, 7)
    mesh = MeshTri.init_tensor(x, y)
    basis = Basis(mesh, ElementTriP1())
    a, b = mesh.p
    groups = [
        np.flatnonzero((a < 0.05) & (b > 0.02)),
        np.flatnonzero((a > 0.23) & (b < 0.04)),
        np.flatnonzero((a > 0.21) & (b > 0.06)),
    ]
    nz = 5
    result = _solve(
        asm(laplace, basis),
        asm(mass, basis),
        groups,
        np.empty((0, len(a))),
        nz,
        compare_direct=True,
    )
    return {
        "geometry": "0.3 x 0.09 x 0.035 mm, three asymmetric top contacts",
        "volume_nodes": len(a) * (nz + 1),
        "checks": result["solid"]["checks"],
    }


def _case_delta(h1, h2):
    return {key: (1e6 * ((h1 - h2) @ amps)).tolist() for key, amps in CASES.items()}


def run(copper, lands, bulk, contact, nz):
    xy, tri, zones, areas = triangulate(copper, lands, bulk, contact)
    print(f"bulk={bulk} mm contact={contact} mm nz={nz}, {len(xy)} plane nodes", flush=True)
    mesh = MeshTri(xy.T.copy(), tri.T.copy(), sort_t=False, validate=False)
    basis = Basis(mesh, ElementTriP1())
    groups = [np.unique(tri[zones == name]) for name in PADS[:3]]
    probe = _probe(xy, tri, zones, areas)
    k, m = asm(laplace, basis), asm(mass, basis)
    del basis, mesh
    result = _solve(k, m, groups, probe, nz)
    if nz == 8:
        shallow = _solve(k, m, groups, probe, 4)
        result["same_plane_depth_check"] = {
            "coarser": shallow,
            "delta_z_uohm": (
                (np.asarray(result["solid"]["z_ohm"]) - np.asarray(shallow["solid"]["z_ohm"])) * 1e6
            ).tolist(),
            "delta_uv": _case_delta(
                np.asarray(result["solid"]["h_ohm"]), np.asarray(shallow["solid"]["h_ohm"])
            ),
        }
    result["mesh"] = {
        "bulk_target_mm": bulk,
        "force_transition_target_mm": contact,
        "xy_nodes": len(xy),
        "triangles": len(tri),
        "force_nodes": [len(g) for g in groups],
        "volume_nodes": len(xy) * (nz + 1),
        "prisms": len(tri) * nz,
        "integrated_area_mm2": float(areas.sum()),
        "pad_area_mm2": {p: float(areas[zones == p].sum()) for p in PADS},
        "xy_and_triangles_sha256": hashlib.sha256(
            xy.astype("<f8").tobytes() + tri.astype("<i8").tobytes()
        ).hexdigest(),
    }
    result["solid_minus_paired_sheet_uv"] = _case_delta(
        np.asarray(result["solid"]["h_ohm"]), np.asarray(result["paired_sheet"]["h_ohm"])
    )
    print("  solid uV", result["solid"]["observations_uv"], flush=True)
    print("  delta Z uOhm", result["solid_minus_paired_sheet_z_uohm"], flush=True)
    return result


def main():
    board_hash = _sha(BOARD)
    task = json.loads(SPEC.read_bytes())
    sheet = json.loads(SHEET_REPORT.read_bytes())
    if board_hash != sheet["provenance"]["kicad_sha256"]:
        raise ValueError("Reference sheet report was not computed on this board")
    if (
        task["temperature_c"] != 20
        or task["layers"][0]["thickness_um"] != 35
        or not np.isclose(task["material"]["rho20_ohm_m"] * 1e3, RHO, rtol=1e-12, atol=0)
    ):
        raise ValueError("The reference assumes uniform 35 um copper at 20 C")
    if [p["id"] for p in sheet["ports"]] != ["power", "analog"] or [
        p["id"] for p in sheet["observations"]
    ] != ["remote", "local"]:
        raise ValueError("Unexpected port or probe order")
    copper, lands = geometry()
    ref = np.asarray(sheet["h_ohm"])
    answer = {
        "scope": "Top-contact DC calculation for C0 only. No fabrication or measurements.",
        "environment": {
            "python": platform.python_version(),
            "gmsh": gmsh.__version__,
            "scikit_fem": skfem.__version__,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": sh.__version__,
            "threads": 1,
        },
        "files_sha256": {
            "board": board_hash,
            "spec": _sha(SPEC),
            "script": _sha(Path(__file__)),
            "sheet_report": _sha(SHEET_REPORT),
        },
        "copper_area_mm2": copper.area,
        "pads_mm": {key: land.bounds for key, land in lands.items()},
        "thickness_mm": THICKNESS,
        "rho_ohm_m": RHO * 1e-3,
        "ports": ["POWER-STAR", "ANALOG-STAR"],
        "observations": ["ADC-REMOTE", "ADC-LOCAL"],
        "cases_a": CASES,
        "sheet_report": {
            "z_ohm": sheet["z_ohm"],
            "h_ohm": sheet["h_ohm"],
            "observations_uv": {key: (1e6 * (ref @ amps)).tolist() for key, amps in CASES.items()},
        },
        "direct_modal_check": _direct_check(),
        "levels": [],
    }
    previous = None
    for step in ((0.35, 0.014, 4), (0.20, 0.007, 8), (0.14, 0.0035, 12), (0.105, 0.00175, 16)):
        result = run(copper, lands, *step)
        h = np.asarray(result["solid"]["h_ohm"])
        result["solid_minus_main_sheet_uv"] = _case_delta(h, ref)
        if previous is not None:
            result["solid_minus_previous_uv"] = _case_delta(h, previous)
        answer["levels"].append(result)
        previous = h
        gc.collect()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(answer, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
