"""Cylindrical 3D DC verification, independent of the PCBPhys mesh and assembly.

Continuous Fourier modes around the via times a conforming P1 finite element
space in r,z. All lengths below are mm, conductivity is S/mm, I = 1 A.
"""

from __future__ import annotations

import argparse
import json
import platform
from dataclasses import dataclass
from math import log, pi
from pathlib import Path

import numpy as np
import scipy
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

RHO = 1.724e-8  # ohm m
SIGMA = 1 / (1000 * RHO)
BORE = 0.250
WALL = 0.025
LAND = 0.600
FOIL = 0.035
RIM = BORE + WALL
HEIGHTS = (1.565, 0.165)
APERTURES = (90, 45)
MAX_MODE = 128


def _axis(a, b, n, grading):
    x = np.linspace(0, 1, n + 1)
    if grading == "left":
        x = x**2
    elif grading == "right":
        x = 1 - (1 - x) ** 2
    elif grading == "both":
        x = np.where(x <= 0.5, 2 * x**2, 1 - 2 * (1 - x) ** 2)
    values = a + (b - a) * x
    values[0], values[-1] = a, b
    return values


def _mesh(h, refine, kind):
    """Use a C-shaped section with an air/FR4 opening between the two lands."""
    n, m = 4 * refine, 16 * refine
    rw = _axis(BORE, RIM, n, "right")
    rl = _axis(RIM, LAND, m, "left")
    if kind == "barrel":
        radius, height = rw, _axis(0, h, m, None)
    elif kind == "sheet":
        radius, height = rl, _axis(0, FOIL, n, None)
    else:
        radius = np.r_[rw, rl[1:]]
        height = np.r_[
            _axis(0, FOIL, n, "right"), _axis(FOIL, h, m, "both")[1:], _axis(h, h + FOIL, n, "left")[1:]
        ]
    rr, zz = np.meshgrid(radius, height)
    indices = np.arange(rr.size).reshape(rr.shape)
    corners = np.stack([indices[:-1, :-1], indices[:-1, 1:], indices[1:, 1:], indices[1:, :-1]], axis=-1)
    if kind == "via":
        in_gap = (rr[:-1, :-1] >= RIM) & (zz[:-1, :-1] >= FOIL) & (zz[:-1, :-1] < h)
        corners = corners[~in_gap]
    quads = corners.reshape(-1, 4)
    # Mirror the diagonal across the mid-plane to avoid a preferred end.
    top = zz.ravel()[quads[:, 0]] >= height[-1] / 2
    quads[top] = quads[top][:, [1, 2, 3, 0]]
    raw = np.vstack([quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])
    used, inverse = np.unique(raw.ravel(), return_inverse=True)
    return np.column_stack([rr.ravel()[used], zz.ravel()[used]]), inverse.reshape(-1, 3)


def _gauss():
    """Seven-point triangle rule, weights sum to one (degree five)."""
    yield np.array([1 / 3, 1 / 3, 1 / 3]), 0.225
    for a, w in [(0.470142064105115, 0.132394152788506), (0.101286507323456, 0.125939180544827)]:
        for i in range(3):
            yield np.roll([1 - 2 * a, a, a], i), w


@dataclass
class Section:
    xy: np.ndarray
    triangles: np.ndarray
    grad: np.ndarray
    radial_area: np.ndarray
    mass_local: np.ndarray
    k: scipy.sparse.csc_matrix
    m: scipy.sparse.csc_matrix


def assemble(h: float, refine: int, kind="via"):
    xy, tri = _mesh(h, refine, kind)
    points = xy[tri]
    jac = points[:, 1:] - points[:, 0:1]
    area = np.linalg.det(jac) * 0.5
    if np.any(area <= 0):
        raise ArithmeticError("Invalid r,z orientation")
    # jac times a physical gradient equals the differences at nodes 1,2.
    grad = np.linalg.inv(jac) @ np.array([[-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]])
    radius = points[:, :, 0]
    radial_area = area * radius.mean(axis=1)
    stiff = (grad.transpose(0, 2, 1) @ grad) * radial_area[:, None, None]
    mass = np.zeros_like(stiff)
    for shape, weight in _gauss():
        mass += (weight * area / (radius @ shape))[:, None, None] * np.outer(shape, shape)

    def matrix(block):
        row, col = np.repeat(tri, 3, axis=1), np.tile(tri, (1, 3))
        return coo_matrix(
            (SIGMA * block.ravel(), (row.ravel(), col.ravel())), shape=(len(xy), len(xy))
        ).tocsc()

    return Section(xy, tri, grad, radial_area, mass, matrix(stiff), matrix(mass))


def _pad_load(section, upper):
    r, z = section.xy.T
    face = np.flatnonzero((r == LAND) & ((z >= z.max() - FOIL - 1e-12) if upper else (z <= FOIL)))
    face = face[np.argsort(z[face])]
    load = np.zeros_like(r)
    half = np.diff(z[face]) / (2 * FOIL)
    load[face[:-1]] += half
    load[face[1:]] += half
    if not np.isclose(load.sum(), 1, atol=1e-13, rtol=0):
        raise ArithmeticError("Incorrect side-face area")
    return load


def _energy(section, volts, mode):
    """Integrate the field energy directly from the local gradients and values."""
    u = volts[section.triangles]
    slope = np.einsum("tji,ti->tj", section.grad, u - u[:, :1])
    meridional = section.radial_area @ np.sum(slope * slope, axis=1)
    azimuthal = mode**2 * np.einsum("ti,tij,tj->", u, section.mass_local, u)
    return float(SIGMA * (2 * pi if mode == 0 else pi) * (meridional + azimuthal))


def _axial_integral(section, volts, height):
    """Integrate sigma * r * dV/dz across a barrel cut, per radian.

    This follows the downward current convention. The P1 gradient is constant
    inside each cut triangle. Angular integration is performed by the caller.
    """
    points = section.xy[section.triangles]
    z = points[:, :, 1]
    if np.min(np.abs(z - height)) < 1e-12:
        raise ValueError("Cut coincides with a horizontal mesh edge")
    crossing = (z.min(axis=1) < height) & (z.max(axis=1) > height)
    a = points[crossing]
    b = a[:, [1, 2, 0]]
    hits = (a[:, :, 1] < height) != (b[:, :, 1] < height)
    start, end = a[hits], b[hits]
    fraction = (height - start[:, 1]) / (end[:, 1] - start[:, 1])
    radius = (start[:, 0] + fraction * (end[:, 0] - start[:, 0])).reshape(-1, 2)
    weights = 0.5 * abs(radius[:, 1] ** 2 - radius[:, 0] ** 2)
    if not np.isclose(weights.sum(), 0.5 * (RIM**2 - BORE**2), rtol=1e-11, atol=0):
        raise ArithmeticError("Cut does not span exactly one via wall")
    local = volts[section.triangles[crossing]]
    slope = np.sum(section.grad[crossing, 1] * (local - local[:, :1]), axis=1)
    return float(SIGMA * (slope @ weights))


def _check_power(w, direct, norm):
    error = abs(w - direct) / norm
    if not np.isfinite(error) or error > 1e-7:
        raise ArithmeticError(f"Power imbalance {error}")
    return float(error)


def _dirichlet(section, upper, lower):
    """Impose 1 V and 0 V on all nodes of two exposed terminal surfaces."""
    stiff = 2 * pi * section.k
    fixed = upper | lower
    v = upper.astype(float)
    g = stiff[~fixed][:, ~fixed]
    v[~fixed] = splu(g.tocsc()).solve(-(stiff @ v)[~fixed])
    i = stiff @ v
    source = i[upper].sum()
    balance = abs(source + i[lower].sum()) / source
    if not 0 <= balance < 1e-7 or source <= 0:
        raise ArithmeticError("Incorrect total current")
    err = _check_power(_energy(section, v, 0), source, source)
    return float(1 / source), float(balance), err


def _sinc(modes, degrees):
    return np.sinc(modes * degrees / 360)


def sheet_r(degrees, n_modes):
    """Analytic resistance of one thin annulus with an equipotential inner rim."""
    log_ratio = log(LAND / RIM)
    modes = np.arange(1, n_modes + 1, dtype=float)
    return float(
        (0.5 * log_ratio + np.sum(_sinc(modes, degrees) ** 2 * np.tanh(modes * log_ratio) / modes))
        / (pi * SIGMA * FOIL)
    )


def barrel_r(h):
    return h / (SIGMA * pi * (RIM**2 - BORE**2))


def _analytic_checks(refine):
    axial = assemble(HEIGHTS[0], refine, "barrel")
    z = axial.xy[:, 1]
    r1, balance1, p1 = _dirichlet(axial, z == z.max(), z == 0)
    film = assemble(HEIGHTS[0], refine, "sheet")
    r = film.xy[:, 0]
    r2, balance2, p2 = _dirichlet(film, r == LAND, r == RIM)
    radial = sheet_r(360, 0)
    # k=3 has a known radial solution, proportional to sinh(3 ln(r/RIM)).
    load = _pad_load(film, False)
    free = r != RIM
    a = pi * (film.k + 9 * film.m)
    v = np.zeros_like(r)
    v[free] = splu(a[free][:, free].tocsc()).solve(load[free])
    r3 = float(load @ v)
    mode3 = float(np.tanh(3 * log(LAND / RIM)) / (3 * pi * SIGMA * FOIL))
    return {
        "refine": refine,
        "barrel_ohm": r1,
        "barrel_rel_error": r1 / barrel_r(HEIGHTS[0]) - 1,
        "radial_ohm": r2,
        "radial_rel_error": r2 / radial - 1,
        "mode3_ohm": r3,
        "mode3_rel_error": r3 / mode3 - 1,
        "max_relative_current_imbalance": max(balance1, balance2),
        "max_relative_power_imbalance": max(p1, p2, _check_power(_energy(film, v, 3), r3, r3)),
    }


def via(h, refine, max_mode):
    """Solve two sector orientations with the same matrices, retaining every azimuthal mode."""
    section = assemble(h, refine)
    upper, lower = _pad_load(section, True), _pad_load(section, False)
    ideal, imbalance, pe = _dirichlet(section, upper > 0, lower > 0)
    r, z = section.xy.T
    # z coordinates are graded near the inside of the upper foil, choose z=h+FOIL/4.
    corner = np.argmin((r - RIM) ** 2 + (z - (h + FOIL / 4)) ** 2)
    if not np.allclose(section.xy[corner], [RIM, h + FOIL / 4], rtol=0, atol=1e-14):
        raise ArithmeticError("Missing rim sample point")
    uniform = upper - lower
    v0 = np.zeros_like(r)
    v0[1:] = splu((2 * pi * section.k)[1:, 1:].tocsc()).solve(uniform[1:])
    zero = float(uniform @ v0)
    cut_height = h - 0.025
    cut_current = 2 * pi * _axial_integral(section, v0, cut_height)
    cosine_moment = np.zeros(2)
    pe = max(pe, _check_power(_energy(section, v0, 0), zero, zero))
    residual = float(np.max(np.abs(2 * pi * (section.k @ v0) - uniform)))
    # Sign +1 gives sectors on the same side, (-1)^k gives diametrically opposite sectors.
    impedances = np.zeros((max_mode + 1, 2))
    rim = np.zeros_like(impedances)
    impedances[0, :] = zero
    loads = np.column_stack([upper - lower, upper + lower])
    for k in range(1, max_mode + 1):
        if k % 8 == 0:
            # Both the 90° and 45° sector moments vanish exactly.
            continue
        matrix = pi * (section.k + (k * k) * section.m)
        solutions = splu(matrix.tocsc()).solve(loads)
        residual = max(residual, float(np.max(np.abs(matrix @ solutions - loads))))
        for j in range(2):
            if k == 1:
                cosine_moment[j] = pi * _axial_integral(section, solutions[:, j], cut_height)
            raw = float(loads[:, j] @ solutions[:, j])
            pe = max(pe, _check_power(_energy(section, solutions[:, j], k), raw, raw))
            if j == 0 or k % 2:
                impedances[k, j] = raw
                rim[k, j] = solutions[corner, j]
        if not k % 2:
            impedances[k, 1] = impedances[k, 0]
    if residual > 1e-7:
        raise ArithmeticError(f"Modal residual {residual}")
    axis_2d = barrel_r(h) + 2 * sheet_r(360, 0)
    series = []
    for degrees in APERTURES:
        factors = _sinc(np.arange(max_mode + 1), degrees)
        # Scalar difference at azimuths 0 and pi is twice the sum of odd modes.
        coeffs = 2 * factors * (np.arange(max_mode + 1) % 2)
        delta = coeffs @ rim
        for idx, orientation in enumerate(("same", "opposite")):
            levels = {}
            for cap in (8, 16, 32, 64, 128):
                if cap <= max_mode:
                    resistance = float(factors[: cap + 1] ** 2 @ impedances[: cap + 1, idx])
                    levels[str(cap)] = resistance
            solid = levels[str(max_mode)]
            thin = barrel_r(h) + 2 * sheet_r(degrees, 65536)
            series.append(
                {
                    "aperture_deg": degrees,
                    "orientation": orientation,
                    "solid_ohm": solid,
                    "thin_ohm": thin,
                    "relative_increase": solid / thin - 1,
                    "axial_current_cosine_moment": float(cosine_moment[idx] * factors[1] / cut_current),
                    "angular_sequence_ohm": levels,
                    "rim_near_minus_far_v_per_a": float(delta[idx]),
                }
            )
    return {
        "height_mm": h,
        "refine": refine,
        "nodes_per_mode": len(r),
        "cut_z_mm": cut_height,
        "cut_downward_a": cut_current,
        "triangles_per_mode": len(section.triangles),
        "max_mode": max_mode,
        "max_modal_residual_a": residual,
        "max_energy_relative_error": pe,
        "ideal_total_current_imbalance_rel": imbalance,
        "axis_ideal_ohm": ideal,
        "axis_uniform_ohm": zero,
        "axis_thin_ohm": axis_2d,
        "axis_ideal_relative_increase": ideal / axis_2d - 1,
        "axis_uniform_relative_increase": zero / axis_2d - 1,
        "sectors": series,
    }


def run():
    analytic = []
    records = []
    for n in (1, 2, 4, 8):
        checks = _analytic_checks(n)
        analytic.append(checks)
        if abs(checks["barrel_rel_error"]) > 1e-8:
            raise ArithmeticError("Disagreement with constant-section axial resistance")
        print("analytic", n, checks, flush=True)
        for h in HEIGHTS:
            record = via(h, n, MAX_MODE)
            records.append(record)
            print(
                f"h={h:g} mm  x{n}  N={record['nodes_per_mode']}  "
                f"axis {record['axis_ideal_ohm'] * 1e6:.5f} uOhm, "
                f"sector {[round(d['solid_ohm'] * 1e6, 5) for d in record['sectors']]}",
                flush=True,
            )
    if max(abs(analytic[-1][k]) for k in ("radial_rel_error", "mode3_rel_error")) > 1e-4:
        raise ArithmeticError("Analytic annulus tolerance exceeded")
    checks = []
    for h in HEIGHTS:
        old, new = [d for d in records if d["height_mm"] == h][-2:]
        spatial = [abs(new["axis_ideal_ohm"] / old["axis_ideal_ohm"] - 1)]
        modes = []
        for previous, current in zip(old["sectors"], new["sectors"]):
            spatial.append(abs(current["solid_ohm"] / previous["solid_ohm"] - 1))
            angular = current["angular_sequence_ohm"]
            modes.append(abs(angular["128"] / angular["64"] - 1))
        if max(spatial + modes) > 5e-4 or abs(new["cut_downward_a"] - 1) > 5e-4:
            raise ArithmeticError("Final grid or mode convergence tolerance exceeded")
        checks.append(
            {
                "height_mm": h,
                "max_final_mesh_change_rel": max(spatial),
                "max_final_mode_change_rel": max(modes),
            }
        )
    return {
        "scope": "Independent numerical comparison only. No physical measurements.",
        "versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "geometry": {
            "rho_ohm_m": RHO,
            "bore_radius_mm": BORE,
            "wall_mm": WALL,
            "foil_mm": FOIL,
            "land_radius_mm": LAND,
            "rim_sample_offset_from_foil_inner_face_mm": FOIL / 4,
        },
        "analytic": analytic,
        "convergence": checks,
        "cases": records,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--output", type=Path, default=Path(__file__).with_name("results.json"))
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n", encoding="utf-8")
