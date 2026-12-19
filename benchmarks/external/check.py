"""Optional independent DC checks. Run with 'pypeec' or 'skfem' in a separate venv."""

from __future__ import annotations

import argparse
import gc
import json
import logging
import platform
import tarfile
from importlib import resources
from importlib.metadata import version
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
THICKNESS_M = 35e-6
RHO = 1.724e-8
DRIVE = 1e-3
AREAS = {"strip": 120.0, "constriction": 100.0, "side_notch": 108.0, "slot": 102.0}
PROBES = ((3, 2), (17, 4))


def void(name, x, y):
    """Cut-outs, independently transcribed in mm. All grid faces align with corners."""
    if name == "strip":
        return np.zeros(x.shape, dtype=bool)
    if name == "constriction":
        return (x > 8) & (x < 12) & ((y < 2.5) | (y > 3.5))
    if name == "side_notch":
        return (x > 6.5) & (x < 9.5) & (y > 2)
    if name == "slot":
        return (x > 7) & (x < 13) & (y > 1) & (y < 4)
    raise ValueError(name)


def measure(name, h, area, elements, current, sink, loss, probes):
    if not np.isclose(area, AREAS[name], rtol=1e-10, atol=1e-10):
        raise ArithmeticError("Cut-out area mismatch")
    if not (current > 0 and sink < 0):
        raise ArithmeticError("Unexpected terminal polarity")
    current_error = abs((current + sink) / current)
    power_error = abs(loss / (current * DRIVE) - 1)
    if (
        not np.isfinite([current_error, power_error, *probes]).all()
        or max(current_error, power_error) >= 1e-7
    ):
        raise ArithmeticError(f"Conservation failed: {current_error=}, {power_error=}")
    return {
        "step_mm": h,
        "area_mm2": float(area),
        "elements": int(elements),
        "drive_ohm": float(DRIVE / current),
        "transfer_ohm": float((probes[0] - probes[1]) / current),
        "source_a": float(current),
        "sink_a": float(sink),
        "loss_w": float(loss),
        "current_error_rel": float(current_error),
        "power_error_rel": float(power_error),
    }


def _tet_solve(mesh, left, right):
    from skfem import Basis, ElementTetP1, asm, condense, solve
    from skfem.models.poisson import laplace

    basis = Basis(mesh, ElementTetP1(), intorder=1)
    area = float(np.sum(basis.dx) / THICKNESS_M * 1e6)
    lhs = asm(laplace, basis) / RHO
    boundary = np.zeros(basis.N)
    boundary[left] = DRIVE
    v = solve(*condense(lhs, np.zeros(basis.N), x=boundary, D=np.r_[left, right]))
    reactions = lhs @ v
    # Integrate the actual element gradients, separately from the reaction flux.
    loss = np.sum(np.sum(basis.interpolate(v).grad ** 2, axis=0) * basis.dx) / RHO
    return area, reactions[left].sum(), reactions[right].sum(), loss, v


def skfem_volume(name, h):
    """Solve the extruded body using SI units and a two-interval thickness mesh."""
    from skfem import MeshTet

    x = np.linspace(0, 0.020, round(20 / h) + 1)
    y = np.linspace(0, 0.006, round(6 / h) + 1)
    mesh = MeshTet.init_tensor(x, y, np.linspace(0, THICKNESS_M, 3))
    xyz = mesh.p[:, mesh.t].mean(axis=1) * 1000
    mesh = mesh.remove_elements(np.flatnonzero(void(name, xyz[0], xyz[1])))
    left = np.flatnonzero(mesh.p[0] == x[0])
    right = np.flatnonzero(mesh.p[0] == x[-1])
    area, current, sink, loss, v = _tet_solve(mesh, left, right)
    samples = []
    for px, py in PROBES:
        matches = np.isclose(mesh.p[0], px / 1000) & np.isclose(mesh.p[1], py / 1000) & (mesh.p[2] == 0)
        samples.append(v[matches].item())
    return measure(name, h, area, mesh.nelements, current, sink, loss, samples)


def surface_contacts(gap_t, n):
    """Stress the sheet assumption by applying electrodes only on the upper surface."""
    from skfem import MeshTet

    width = 20 * THICKNESS_M
    # In units of t: contacts [-4,0] and [g,g+4]. Grade the mesh toward
    # the two terminal lips (x=0 and x=g) and the top surface (z=0).
    s = np.linspace(0, 1, n + 1) ** 2
    x = np.unique(
        np.r_[
            -np.linspace(1, 4, 3 * n + 1),
            -s,
            s,
            np.linspace(1, gap_t - 1, (gap_t - 2) * n + 1),
            gap_t - s,
            gap_t + s,
            gap_t + np.linspace(1, 4, 3 * n + 1),
        ]
    )
    x *= THICKNESS_M
    mesh = MeshTet.init_tensor(x, np.linspace(0, width, 3), -s[::-1] * THICKNESS_M)
    top = mesh.p[2] == 0
    left = np.flatnonzero(top & (mesh.p[0] <= 0))
    right = np.flatnonzero(top & (mesh.p[0] >= gap_t * THICKNESS_M))
    area, current, sink, loss, _ = _tet_solve(mesh, left, right)
    if not np.isclose(area, (gap_t + 8) * THICKNESS_M * width * 1e6):
        raise ArithmeticError("Surface coupon area mismatch")
    delta_i = abs((current + sink) / current)
    delta_p = abs(loss / (DRIVE * current) - 1)
    if not np.isfinite([delta_i, delta_p]).all() or max(delta_i, delta_p) >= 1e-7:
        raise ArithmeticError("Surface contact balance failed")
    r_sheet = RHO * gap_t / width
    r_body = DRIVE / current
    if not r_body > r_sheet:
        raise ArithmeticError("Expected extra spreading resistance at surface contacts")
    return {
        "gap_over_t": gap_t,
        "gap_mm": gap_t * THICKNESS_M * 1e3,
        "thickness_intervals": n,
        "elements": int(mesh.nelements),
        "sheet_ohm": float(r_sheet),
        "body_ohm": float(r_body),
        "body_minus_sheet_pct_of_sheet": float(100 * (r_body / r_sheet - 1)),
        "current_error_rel": float(delta_i),
        "power_error_rel": float(delta_p),
    }


def peec_options():
    """Read the pinned package's own defaults. No files are extracted or downloaded."""
    import yaml

    archive = resources.files("pypeec.data").joinpath("examples.tar.xz")
    with archive.open("rb") as stream, tarfile.open(fileobj=stream, mode="r:xz") as data:
        config = next(m for m in data if m.name.lstrip("./") == "config/tolerance.yaml")
        settings = yaml.safe_load(data.extractfile(config))
    settings["dense_options"]["fft_options"]["scipy_worker"] = 1
    solver = settings["solver_options"]
    solver["power_options"]["stop"] = False
    solver["direct_options"].update(rel_tol=1e-9, abs_tol=1e-13)
    solver["status_options"].update(ignore_res=False, rel_tol=1e-7, abs_tol=1e-11)
    return settings


def peec_voxel(name, h):
    """0 Hz. Sources apply Dirichlet voltages at physical faces via half cells."""
    import pypeec

    nx, ny = round(20 / h), round(6 / h)
    j, i = np.indices((ny, nx))
    keep = ~void(name, (i + 0.5) * h, (j + 0.5) * h)
    nums = i + j * nx
    domains = {
        "left": nums[:, 0].tolist(),
        "right": nums[:, -1].tolist(),
        "body": nums[keep & (i > 0) & (i < nx - 1)].tolist(),
    }
    geometry = {
        "mesh_type": "voxel",
        "data_voxelize": {
            "param": {"n": [nx, ny, 1], "d": [h * 1e-3, h * 1e-3, THICKNESS_M], "c": [0.0, 0.0, 0.0]},
            "domain_index": domains,
        },
        "data_point": {"check_cloud": True, "filter_cloud": True, "pts_cloud": []},
        "data_resampling": {"use_reduce": False, "use_resample": False, "resampling_factor": [1, 1, 1]},
        "data_conflict": {"resolve_rules": True, "resolve_random": False, "conflict_rules": []},
        "data_integrity": {
            "check_integrity": True,
            "domain_connected": {
                "Cu": {"domain_group": [["left"], ["body"], ["right"]], "connected": True}
            },
            "domain_adjacent": {"ends": {"domain_group": [["left"], ["right"]], "connected": False}},
        },
    }
    # In the lumped voltage model the solver multiplies each Z by the voxel count.
    half = RHO / (2 * THICKNESS_M)
    values = {"left": DRIVE, "right": 0.0}
    sources = {
        k: {"V_re": volts, "V_im": 0.0, "Z_re": half / ny, "Z_im": 0.0} for k, volts in values.items()
    }
    material = {"Cu": {"rho_re": RHO, "rho_im": 0.0}}
    problem = {
        "material_def": {
            "Cu": {
                "domain_list": list(domains),
                "material_type": "electric",
                "orientation_type": "isotropic",
                "var_type": "lumped",
            }
        },
        "source_def": {
            k: {"domain_list": [k], "source_type": "voltage", "var_type": "lumped"} for k in values
        },
        "material_val": material,
        "source_val": sources,
        "sweep_solver": {
            "dc": {"init": None, "param": {"freq": 0.0, "material_val": material, "source_val": sources}}
        },
    }
    voxel = pypeec.run_mesher_data(geometry)
    output = pypeec.run_solver_data(voxel, problem, peec_options())
    result = output["data_sweep"]["dc"]
    if not output["status"] or result["freq"] != 0:
        raise ArithmeticError(f"PyPEEC did not converge: {result['solver_status']!r}")
    potentials = result["field_values"]["V_c"]["var"]
    if np.max(np.abs(potentials.imag)) > 1e-11:
        raise ArithmeticError("Unexpected quadrature voltage at DC")
    v = np.full((ny, nx), np.nan)
    v.ravel()[output["data_init"]["idx_vc"]] = potentials.real
    if not np.array_equal(keep, np.isfinite(v)):
        raise ArithmeticError("Unexpected active voxel indices")
    probes = []
    for px, py in PROBES:
        x, y = round(px / h), round(py / h)
        probes.append(v[y - 1 : y + 1, x - 1 : x + 1].mean())
    source = result["source_values"]
    loss = result["integral_total"]["P_electric"].real
    loss += (np.sum((DRIVE - v[:, 0]) ** 2) + np.sum(v[:, -1] ** 2)) / half
    count = int(keep.sum())
    return measure(
        name, h, count * h * h, count, source["left"]["I"].real, source["right"]["I"].real, loss, probes
    )


def run(method):
    reference = json.loads((HERE.parents[1] / "artifacts/crosscheck.json").read_bytes())
    fn = {"skfem": skfem_volume, "pypeec": peec_voxel}[method]
    package = {"skfem": "scikit-fem", "pypeec": "pypeec"}[method]
    out = {
        "solver": package,
        "python": platform.python_version(),
        "version": version(package),
        "numpy": version("numpy"),
        "scipy": version("scipy"),
        "scope": "Independent implementation, common isothermal conduction problem. No hardware data.",
        "rho_ohm_m": RHO,
        "thickness_m": THICKNESS_M,
        "drive_v": DRIVE,
        "fixtures": {},
    }
    for name in AREAS:
        series = []
        for h in (0.5, 0.25, 0.125, 0.0625):
            gc.collect()
            solution = fn(name, h)
            series.append(solution)
            reference_at_h = (
                next(x for x in reference["fixtures"][name]["fvm"] if x["step_mm"] == h)
                if h <= 0.25
                else None
            )
            if method == "pypeec" and reference_at_h:
                for key in ("drive_ohm", "transfer_ohm"):
                    discrepancy = abs(solution[key] / reference_at_h[key] - 1)
                    solution[f"vs_fvm_rel_{key}"] = discrepancy
                    if discrepancy > 1e-7:
                        raise ArithmeticError("Mismatch with equal-step finite volumes")
            print(f"{method} {name} h={h}: {solution['drive_ohm'] * 1e3:.9f} mOhm", flush=True)
        final = series[-1]
        if name == "strip" and not np.isclose(
            final["drive_ohm"], RHO / THICKNESS_M * 20 / 6, rtol=1e-8, atol=0
        ):
            raise ArithmeticError("Failed analytic strip check")
        deltas = {
            key: 100 * (final[key] / reference["fixtures"][name]["fem"][-1][key] - 1)
            for key in ("drive_ohm", "transfer_ohm")
        }
        target = reference["fixtures"][name]["fem"][-1]
        out["fixtures"][name] = {
            "series": series,
            "vs_pcbphys_fine_pct": deltas,
            "pcbphys_fine": {k: target[k] for k in ("max_edge_mm", "drive_ohm", "transfer_ohm")},
        }
        if max(abs(x) for x in deltas.values()) > 0.5:
            raise ArithmeticError("Deviation from PCBPhys over 0.5% on this fixture")
    if method == "skfem":
        out["surface_contacts"] = [
            surface_contacts(gap, n) for gap in (2, 10, 40) for n in (4, 8, 16, 32)
        ]
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verbose", action="store_true", help="Keep external solver debug logs")
    parser.add_argument("method", choices=["skfem", "pypeec"])
    args = parser.parse_args()
    if not args.verbose:
        logging.disable(logging.INFO)
    method = args.method
    result = run(method)
    (HERE / (method + ".json")).write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
