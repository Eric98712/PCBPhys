"""Quadratic in-plane C0 top-contact check on independently graded Gmsh meshes.

All responses are obtained from the frozen design. No stored numerical results
enter this run. Geometry and complete through-thickness modal reduction are
shared with c0_solid. The triangles, function space, areas, terminal constraints,
probe weights and convergence study are prepared here.
"""

from __future__ import annotations

import gc
import hashlib
import json
import os
import platform
from importlib.metadata import version
from itertools import pairwise
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import gmsh
import numpy as np
import shapely as sh
from skfem import Basis, ElementTriP2, MeshTri, asm
from skfem.models.poisson import laplace, mass

if __package__:
    from . import c0_solid as solid
else:
    import c0_solid as solid


def _reentrant(copper):
    """For a CCW exterior all negative signed turns are reentrant corners."""
    ring = list(sh.orient_polygons(copper).exterior.coords)[:-1]
    result = []
    for i, (x, y) in enumerate(ring):
        ax, ay = ring[i - 1]
        bx, by = ring[(i + 1) % len(ring)]
        if (x - ax) * (by - y) - (y - ay) * (bx - x) < -1e-12:
            result.append((x, y))
    return result


def _grading(points, lines, corners, bulk, contact, tip, slope):
    """h(r) = tip + slope r^0.72 near concave corners. All distances in mm."""
    fields = gmsh.model.mesh.field
    near = fields.add("Distance")
    fields.setNumbers(near, "PointsList", [points[pt] for pt in corners])
    graded = fields.add("MathEval")
    fields.setString(graded, "F", f"{tip}+{slope}*F{near}^0.72")
    # Distance to the four sides of STAR and the inward faces of the other
    # two driven pads. These are exactly the internal force-pad transitions.
    boundary = fields.add("Distance")
    fields.setNumbers(boundary, "CurvesList", sorted(lines))
    fields.setNumber(boundary, "Sampling", 1001)
    force = fields.add("MathEval")
    fields.setString(force, "F", f"{contact}+0.35*F{boundary}")
    combined = fields.add("Min")
    fields.setNumbers(combined, "FieldsList", [force, graded])
    fields.setAsBackgroundMesh(combined)
    gmsh.option.setNumber("Mesh.MeshSizeMax", bulk)


def triangulate(copper, lands, bulk, contact, tip, slope):
    """Build one conforming surface per distinct integration region."""
    corners = _reentrant(copper)
    if len(corners) != 24:
        raise ValueError("Expected the 24 reentrant vertices of the C0 polygon")
    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.model.add("C0-quadratic")
        for name, val in {
            "General.Terminal": 0,
            "General.NumThreads": 1,
            "Mesh.MaxNumThreads2D": 1,
            "Mesh.Algorithm": 5,
            "Mesh.MeshSizeExtendFromBoundary": 0,
            "Mesh.MeshSizeFromPoints": 0,
            "Mesh.MeshSizeFromCurvature": 0,
        }.items():
            gmsh.option.setNumber(name, val)
        geo = gmsh.model.geo
        surfaces, edges, points, transitions = {}, {}, {}, set()

        def loop(ring):
            curve = []
            for a, b in pairwise(ring.coords):
                for p in (a, b):
                    if p not in points:
                        points[p] = geo.addPoint(*p, 0.0)
                if (a, b) not in edges:
                    line = geo.addLine(points[a], points[b])
                    edges[a, b], edges[b, a] = line, -line
                    segment = sh.LineString([a, b])
                    if any(
                        lands[name].boundary.covers(segment) for name in solid.PADS[:3]
                    ) and not copper.boundary.covers(segment):
                        transitions.add(line)
                curve.append(edges[a, b])
            return geo.addCurveLoop(curve)

        for piece in solid._facets(copper, lands):
            face = sh.orient_polygons(piece)
            tag = geo.addPlaneSurface([loop(face.exterior), *map(loop, face.interiors)])
            surfaces[tag] = next(
                (p for p, g in lands.items() if g.covers(face.representative_point())), ""
            )
        if len(transitions) != 6:
            raise ValueError("Unexpected electrode transition lines")
        geo.synchronize()
        _grading(points, transitions, corners, bulk, contact, tip, slope)
        gmsh.model.mesh.generate(2)
        node_ids, coords, _ = gmsh.model.mesh.getNodes()
        order = np.argsort(node_ids)
        xy = coords.reshape(-1, 3)[order, :2].copy()
        triangles, masks = [], []
        for tag, label in surfaces.items():
            types, _, nodes = gmsh.model.mesh.getElements(2, tag)
            if list(types) != [2]:
                raise ValueError("The pre-P2 mesh must have straight triangular facets")
            tri = np.searchsorted(node_ids[order], nodes[0]).reshape(-1, 3)
            triangles.append(tri)
            masks.extend([label] * len(tri))
        cells = np.vstack(triangles)
        zones = np.asarray(masks)
    finally:
        gmsh.finalize()
    a, b, c = (xy[cells[:, i]] for i in range(3))
    u, v = b - a, c - a
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - v[:, 0] * u[:, 1])
    if np.min(area) <= 0 or abs(area.sum() - copper.area) > 1e-8:
        raise ValueError("C0 mesh lost copper or has a degenerate element")
    for name, pad in lands.items():
        np.testing.assert_allclose(area[zones == name].sum(), pad.area, rtol=1e-11, atol=1e-12)
    edges = np.stack([np.linalg.norm(vec, axis=1) for vec in (u, v, v - u)], axis=1)
    # Record the realized mesh around all 24 tips, not just Gmsh targets.
    corner_ids = np.array([np.argmin(np.sum((xy - p) ** 2, axis=1)) for p in corners])
    np.testing.assert_allclose(xy[corner_ids], corners, rtol=0, atol=1e-10)
    adjacent = np.isin(cells, corner_ids).any(axis=1)
    stats = {
        "bulk_mm": bulk,
        "contact_mm": contact,
        "corner_mm": tip,
        "corner_slope": slope,
        "corners": len(corner_ids),
        "max_corner_triangle_edge_mm": float(edges[adjacent].max()),
        "min_edge_mm": float(edges.min()),
        "max_edge_mm": float(edges.max()),
        "min_shape_quality": float(np.min(4 * np.sqrt(3) * area / np.sum(edges**2, axis=1))),
        "copper_area_mm2": float(area.sum()),
        "vertices": len(xy),
        "triangles": len(cells),
        "mesh_sha256": hashlib.sha256(
            xy.astype("<f8").tobytes() + cells.astype("<i8").tobytes()
        ).hexdigest(),
    }
    return xy, cells, zones, area, stats


def _operators(basis, zones, area, lands):
    """Constrain all six local DOFs, integrate only the three midpoint values."""
    vertices = basis.element_dofs[:3].T
    midpoints = basis.element_dofs[3:].T
    xy = basis.doflocs.T
    np.testing.assert_allclose(
        xy[midpoints], 0.5 * (xy[vertices] + xy[np.roll(vertices, -1, axis=1)]), atol=1e-11, rtol=0
    )
    groups, mean, diagnostics = [], {}, {}
    for name in solid.PADS:
        selected = zones == name
        dofs = np.unique(basis.element_dofs[:, selected])
        x0, y0, x1, y1 = lands[name].bounds
        # Rectangular pads: a coordinate test is independent of element tags.
        inside = np.all((xy >= [x0 - 1e-10, y0 - 1e-10]) & (xy <= [x1 + 1e-10, y1 + 1e-10]), axis=1)
        np.testing.assert_array_equal(dofs, np.flatnonzero(inside))
        # The P2 vertex basis has integral zero. Each edge basis contributes A/3.
        support = midpoints[selected].ravel()
        fraction = np.repeat(area[selected] / (3 * lands[name].area), 3)
        weights = np.bincount(support, weights=fraction, minlength=basis.N)
        # Exact averages of 1,x,y,x²,xy,y² on a normalized centred rectangle.
        u = (xy[support, 0] - (x0 + x1) / 2) / (x1 - x0)
        v = (xy[support, 1] - (y0 + y1) / 2) / (y1 - y0)
        moments = np.array([np.ones_like(u), u, v, u * u, u * v, v * v]) @ fraction
        expected = np.array([1, 0, 0, 1 / 12, 0, 1 / 12])
        np.testing.assert_allclose(moments, expected, atol=2e-11, rtol=0)
        diagnostics[name] = {
            "area_mm2": float(area[selected].sum()),
            "vertices": len(np.unique(vertices[selected])),
            "midpoints": len(np.unique(support)),
            "dofs": len(dofs),
            "max_normalized_moment_error": float(np.max(np.abs(moments - expected))),
        }
        if name in solid.PADS[:3]:
            groups.append(dofs)
        else:
            mean[name] = weights
    probe = np.array([mean["ADC"] - mean[key] for key in ("REMOTE", "LOCAL")])
    return groups, probe, diagnostics


def _direct_check():
    """Small fully assembled P2 x P1 solve, isolated from the C0 meshes."""
    mesh = MeshTri.init_tensor(np.linspace(0, 0.36, 13), np.linspace(0, 0.12, 7))
    basis = Basis(mesh, ElementTriP2(), intorder=4)
    x, y = basis.doflocs
    groups = [
        np.flatnonzero((x <= 0.06001) & (y >= 0.01999)),
        np.flatnonzero((x >= 0.26999) & (y <= 0.04001)),
        np.flatnonzero((x >= 0.23999) & (y >= 0.07999)),
    ]
    nz = 5
    r = solid._solve(
        asm(laplace, basis), asm(mass, basis), groups, np.empty((0, basis.N)), nz, compare_direct=True
    )
    return {
        "shape_mm": [0.36, 0.12, solid.THICKNESS],
        "dofs": int(basis.N) * (nz + 1),
        "checks": r["solid"]["checks"],
    }


def _delta(new, old):
    z, h = (np.array(new[key]) - np.array(old[key]) for key in ("z_ohm", "h_ohm"))
    return {
        "z_uohm": (1e6 * z).tolist(),
        "h_uohm": (1e6 * h).tolist(),
        "observations_nv": {key: (1e9 * (h @ a)).tolist() for key, a in solid.CASES.items()},
    }


def run(copper, lands, bulk, contact, tip, slope, nz, *, depth_check=False):
    xy, tri, zones, area, mesh_stats = triangulate(copper, lands, bulk, contact, tip, slope)
    mesh = MeshTri(xy.T.copy(), tri.T.copy(), sort_t=False, validate=False)
    basis = Basis(mesh, ElementTriP2(), intorder=4)
    groups, probe, diagnostics = _operators(basis, zones, area, lands)
    mesh_stats.update(dofs_xy=int(basis.N), prisms=len(tri) * nz, volume_dofs=int(basis.N) * (nz + 1))
    print(f"{basis.N:,} P2 plane DOFs, {nz} depth intervals, {len(tri):,} triangles", flush=True)
    k, m = asm(laplace, basis), asm(mass, basis)
    np.testing.assert_allclose(m.sum(), copper.area, rtol=1e-12, atol=1e-11)
    del basis, mesh, xy, tri, zones, area
    r = solid._solve(k, m, groups, probe, nz)
    r["mesh"] = mesh_stats
    r["pads"] = diagnostics
    r["solid_minus_paired_sheet"] = _delta(r["solid"], r["paired_sheet"])
    dz = np.array(r["solid_minus_paired_sheet"]["z_uohm"])
    if np.linalg.eigvalsh((dz + dz.T) / 2)[0] < -1e-6:
        raise ArithmeticError("Unexpected loss decrease from relaxing full-depth constraints")
    if depth_check:
        if nz % 2:
            raise ValueError("Use an even number of intervals for the nested depth check")
        shallow = solid._solve(k, m, groups, probe, nz // 2)
        r["same_plane_depth_check"] = {
            "coarse_depth_mm": shallow["depth_mm"],
            "coarse_solid": shallow["solid"],
            "fine_minus_coarse": _delta(r["solid"], shallow["solid"]),
        }
    print("  top-contact uV", r["solid"]["observations_uv"], flush=True)
    print("  top minus sheet Z uOhm", r["solid_minus_paired_sheet_z_uohm"], flush=True)
    return r


def _validate_design():
    """Fail closed on a different KiCad coupon, electrode model or drive convention."""
    if solid._sha(solid.BOARD) != "94d697ed0cb397372f9b1d901751eb0d9cef417409e3e103d18f96efb4c67c57":
        raise ValueError("Use the frozen C0 board file")
    spec = json.loads(solid.SPEC.read_bytes())
    if (
        spec["temperature_c"] != 20
        or spec["layers"][0]["thickness_um"] != solid.THICKNESS * 1000
        or spec["layers"][0]["id"] != "F.Cu"
        or spec["kicad"]["path"] != solid.BOARD.name
        or not np.isclose(spec["material"]["rho20_ohm_m"] * 1e3, solid.RHO, rtol=1e-12, atol=0)
    ):
        raise ValueError("Nominal material, geometry or temperature changed")
    terminals = spec["contacts"] + spec["probes"]
    if terminals != [{"id": name, "pad": f"TP{i}.1"} for i, name in enumerate(solid.PADS, 1)]:
        raise ValueError("C0 references the full pad contact and probe areas")
    ports = [("power", "POWER", "STAR"), ("analog", "ANALOG", "STAR")]
    observations = [("remote", "ADC", "REMOTE"), ("local", "ADC", "LOCAL")]
    for kind, expected in (("ports", ports), ("observations", observations)):
        if [(p["id"], p["positive"], p["negative"]) for p in spec[kind]] != expected:
            raise ValueError("Unexpected terminal definition")
    drives = {key["id"]: key["currents_a"] for key in spec["cases"]}
    for name, values in solid.CASES.items():
        if values != [drives[name].get(port[0], 0.0) for port in ports]:
            raise ValueError("The four named cases have changed")


def main():
    _validate_design()
    files = {
        "board": solid.BOARD,
        "spec": solid.SPEC,
        "script": Path(__file__),
        "c0_solid": Path(solid.__file__),
    }
    digests = {key: solid._sha(value) for key, value in files.items()}
    copper, lands = solid.geometry()
    result = {
        "scope": "C0 nominal DC design. Top contacts, no hardware data. No main solver output used.",
        "files_sha256": digests,
        "python": platform.python_version(),
        "packages": {
            key: version(key) for key in ("gmsh", "numpy", "scipy", "shapely", "scikit-fem", "sexpdata")
        },
        "threads": 1,
        "elements": "Straight-edge P2 triangles x continuous P1 depth",
        "direct_modal_check": _direct_check(),
        "copper_area_mm2": copper.area,
        "pads_mm": {name: pad.bounds for name, pad in lands.items()},
        "thickness_mm": solid.THICKNESS,
        "rho_ohm_m": solid.RHO * 1e-3,
        "ports": ["POWER-STAR", "ANALOG-STAR"],
        "observations": ["ADC-REMOTE", "ADC-LOCAL"],
        "cases_a": solid.CASES,
        "levels": [],
    }
    for level, step in enumerate(
        (
            (0.50, 0.050, 0.00250, 0.46, 4),
            (0.34, 0.027, 0.00065, 0.34, 8),
            (0.275, 0.020, 0.00017, 0.25, 8),
            (0.225, 0.015, 0.000052, 0.19, 8),
        )
    ):
        current = run(copper, lands, *step, depth_check=level == 1)
        if level:
            previous = result["levels"][-1]
            for key in ("solid", "paired_sheet"):
                current[f"{key}_minus_previous"] = _delta(current[key], previous[key])
        result["levels"].append(current)
        gc.collect()
    # Isolate resolution at the six electrode transitions. The other Gmsh
    # sizing parameters match level 2, but the plane is regenerated globally.
    reference = result["levels"][1]
    contact_refined = run(copper, lands, 0.34, 0.006, 0.00065, 0.34, 8)
    result["contact_refinement"] = {
        "reference_level_one_based": 2,
        "fine": contact_refined,
        "solid_minus_reference": _delta(contact_refined["solid"], reference["solid"]),
        "paired_sheet_minus_reference": _delta(
            contact_refined["paired_sheet"], reference["paired_sheet"]
        ),
        "paired_z_increment_change_uohm": (
            np.asarray(contact_refined["solid_minus_paired_sheet_z_uohm"])
            - np.asarray(reference["solid_minus_paired_sheet_z_uohm"])
        ).tolist(),
    }
    if digests != {key: solid._sha(value) for key, value in files.items()}:
        raise RuntimeError("A design or program file changed during the run")
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
