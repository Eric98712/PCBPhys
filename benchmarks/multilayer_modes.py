"""Independent, port-free Maxwell eigenmodes of the buried straight fixtures.

We seek E=(e_x,e_y,i beta p) exp(-i beta z) at a given real frequency.
e uses second-order Nedelec elements, p continuous P2. The resulting pencil
is solved directly for beta squared. No quasi-static field, incident wave,
time truncation or launch impedance is used by the eigensolver.
"""

from __future__ import annotations

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import skfem as sk
from scipy.constants import c
from scipy.sparse import bmat
from scipy.sparse.linalg import LinearOperator, eigs, splu
from skfem.helpers import curl, dot, grad

from pcbphys.contract import decode, digest

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts/multilayer"
DEST = OUT / "reference/modes.json"
# height from trace to each reference, then relative permittivity. The
# dielectric in the trace thickness is specified separately.
GEOMETRIES = {
    "buried-4": {"lower": [0.20, 4.2], "upper": [0.20, 4.2], "side_er": 4.2},
    "buried-6": {"lower": [0.30, 4.4], "upper": [0.18, 3.7], "side_er": 3.7},
}
WIDTH, GAP, THICK, LENGTH = 0.24, 0.76, 0.035, 50.0
FREQ = np.linspace(1.0, 4.0, 13)
SIDEWALL = 3.0
LEVELS = (6, 10, 16)
PROBES = (0, 6, 12)
SCOUT_WALLS = (1.7, 3, 4, 5, 6, 8, 10)


def _sha(src):
    return sha256(src.read_bytes()).hexdigest()


def _graded(start, end, n):
    return start + (end - start) * np.linspace(0, 1, n + 1) ** 1.9


def _mesh(geo, n, wall, reverse):
    a = GAP / 2
    b = a + WIDTH
    low = geo["lower"][0]
    top = low + THICK
    if n < 4 or n % 2 or wall <= b + GAP / 2:
        raise ValueError("Need an even refinement and a distant sidewall")
    x = np.r_[
        _graded(a, 0, n)[:0:-1],
        _graded(a, a + WIDTH / 2, n)[:-1],
        _graded(b, b - WIDTH / 2, n)[:0:-1],
        _graded(b, b + GAP / 2, n)[:-1],
        b + np.geomspace(GAP / 2, wall - b, n + 1),
    ]
    y = np.r_[
        _graded(low, 0, n)[:0:-1],
        np.linspace(low, top, 1 + n // 2)[:-1],
        _graded(top, top + geo["upper"][0], n),
    ]
    m = sk.MeshTri.init_tensor(x, y)
    if reverse:
        points = m.p.copy()
        points[0] = x[::-1][np.searchsorted(x, points[0])]
        m = sk.MeshTri(points, m.t.copy())
    xx, yy = m.p[:, m.t].mean(axis=1)
    cut = (xx > a) & (xx < b) & (yy > low) & (yy < top)
    mesh = m.remove_elements(np.flatnonzero(cut))
    if cut.sum() != 2 * n * n:
        raise ArithmeticError("Copper rectangle mismatch")
    return mesh


@sk.BilinearForm
def _curl(u, v, w):
    return curl(u) * curl(v)


@sk.BilinearForm
def _mass(u, v, w):
    return w.er * dot(u, v)


@sk.BilinearForm
def _mixed(u, v, w):
    return dot(grad(u), v)


@sk.BilinearForm
def _laplace(u, v, w):
    return dot(grad(u), grad(v))


@sk.BilinearForm
def _weight(u, v, w):
    return w.er * u * v


def _build(geo, n, wall, reverse):
    mesh = _mesh(geo, n, wall, reverse)
    y = mesh.p[1, mesh.t].mean(axis=0)
    bottom, lower = geo["lower"]
    _, upper = geo["upper"]
    er = np.where(y < bottom, lower, np.where(y > bottom + THICK, upper, geo["side_er"]))[:, None]
    transverse = sk.Basis(mesh, sk.ElementTriN2(), intorder=5)
    longitudinal = sk.Basis(mesh, sk.ElementTriP2(), intorder=5)
    mats = (
        sk.asm(_curl, transverse),
        sk.asm(_mass, transverse, er=er),
        sk.asm(_mass, transverse, er=np.ones_like(er)),
        sk.asm(_mixed, longitudinal, transverse),
        sk.asm(_laplace, longitudinal),
        sk.asm(_weight, longitudinal, er=er),
    )
    return mesh, transverse, longitudinal, mats


def _restrict(model, mode):
    mesh, t, s, mats = model
    fac = mesh.boundary_facets()
    if mode == "even":
        # Neumann / magnetic symmetry on x=0 only. Every other face is PEC.
        fac = fac[mesh.p[0, mesh.facets[:, fac]].mean(axis=0) > 1e-10]
    elif mode != "odd":
        raise ValueError("Need even or odd electric-potential symmetry")
    u = t.complement_dofs(t.get_dofs(facets=fac))
    v = s.complement_dofs(s.get_dofs(facets=fac))
    blocks = [
        m[rows, :][:, cols]
        for m, (rows, cols) in zip(mats, [(u, u)] * 3 + [(u, v)] + [(v, v)] * 2, strict=True)
    ]
    return t, u, blocks


def _solve(model, geo, freq):
    """Symmetric row scaling at the shift, then a nonsymmetric Arnoldi solve.

    (K-k0^2 M_e)e + lambda (M e + Bp) = 0, B^T e + (S-k0^2 H)p = 0.
    Recover lambda from the small physical curl of the interpolated field to
    avoid cancellation in the assembled curl-curl matrix near the TEM limit.
    """
    if not 0.1 <= freq <= 5:
        raise ValueError("Mode experiment is restricted to 0.1–5 GHz")
    t, u, (kmat, eps, air, cross, stiff, cap) = model
    k = 2 * np.pi * freq * 1e6 / c
    lower = min(geo["lower"][1], geo["upper"][1], geo["side_er"])
    upper = max(geo["lower"][1], geo["upper"][1], geo["side_er"])
    shift = k * k * 0.97 * (lower + upper) / 2
    m0 = kmat - k * k * eps
    m2 = stiff - k * k * cap
    system = bmat([[m0 + shift * air, shift * cross], [shift * cross.T, shift * m2]], format="csc")
    inv = splu(system)

    def mv(x):
        y = air @ x[: len(u)] + cross @ x[len(u) :]
        return inv.solve(np.r_[-y, np.zeros(m2.shape[0])])

    linear = LinearOperator(system.shape, matvec=mv, dtype=float)
    val, vec = eigs(
        linear,
        k=1,
        which="LM",
        tol=1e-11,
        ncv=9,
        v0=np.random.default_rng(134).normal(size=system.shape[0]),
    )
    if abs(val[0].imag) > 1e-9 * abs(val[0].real) or np.linalg.norm(vec[:, 0].imag) > 1e-8:
        raise ArithmeticError("Expected one propagating lossless mode")
    x = vec[:, 0].real
    e, p = x[: len(u)], x[len(u) :]
    lam = shift + 1 / val[0].real
    d = air @ e + cross @ p
    transverse = m0 @ e + lam * d
    axial = cross.T @ e + m2 @ p
    field = np.zeros(t.N)
    field[u] = e
    curl_energy = float(np.sum(t.interpolate(field).curl ** 2 * t.dx))
    electric = float(e @ (eps @ e))
    denom = float(e @ d)
    if not lam > 0 or not denom > 0 or electric <= 0:
        raise ArithmeticError("No positive mode")
    ray = (k * k * electric - curl_energy) / denom
    er = ray / k**2
    rd = np.linalg.norm(transverse) / (k * k * np.linalg.norm(eps @ e))
    rp = np.linalg.norm(axial) / (np.linalg.norm(air @ e) + np.linalg.norm(stiff @ p))
    rbeta = abs(ray / lam - 1)
    if not (lower - 1e-7 <= er <= upper + 1e-7 and max(rd, rp) < 5e-5 and rbeta < 1e-6):
        raise ArithmeticError(f"Check mode, mesh and algebraic residuals: {er}, {rd}, {rp}, {rbeta}")
    return {
        "frequency_ghz": float(freq),
        "dofs": len(x),
        "effective_er": float(er),
        "phase_delay_ps": float(np.sqrt(er) * LENGTH * 1e9 / c),
        "beta_eigenvalue_per_mm2": float(lam),
        "curl_energy": curl_energy,
        "transverse_dielectric_energy": electric,
        "denominator": denom,
        "residual": [float(rd), float(rp), float(rbeta)],
    }


def simulate(name, n, indices=PROBES, wall=SIDEWALL, reverse=False):
    geo = GEOMETRIES[name]
    m = _build(geo, n, wall, reverse)
    modes = {}
    for kind in ("even", "odd"):
        blocks = _restrict(m, kind)
        modes[kind] = [_solve(blocks, geo, FREQ[i]) for i in indices]
    return {
        "section": name,
        "n": n,
        "sidewall_mm": wall,
        "reflected_diagonal": reverse,
        "modes": modes,
        "skew_ps": skew(modes).tolist(),
    }


def skew(modes):
    return np.subtract(*[[p["phase_delay_ps"] for p in modes[key]] for key in ("even", "odd")])


def nominal_lines():
    # The SI fields are read only for the final comparison.
    records = {}
    for name, geo in GEOMETRIES.items():
        r = decode((OUT / (name + ".json")).read_bytes())
        row = r["sections"][0]
        st = r["geometry"]["resolved_stackup"]
        for key in ("lower", "upper"):
            (ply,) = st[key + "_plies"]
            if [ply["height_mm"], ply["er"]] != geo[key]:
                raise ValueError("Dielectric mismatch")
        if (
            row["width_mm"],
            row["gap_mm"],
            st["thickness_mm"],
            row["length_mm"],
            st["side_er"] or st["er"],
        ) != (WIDTH, GAP, THICK, LENGTH, geo["side_er"]):
            raise ValueError("Trace geometry mismatch")
        records[name] = {"result_sha256": r["result_sha256"], "phase_delay_ps": row["flight_ps"]}
    return records


def summary(records, fast):
    def absmax(a):
        return float(np.max(np.abs(a)))

    def delays(name):
        return np.array(
            [[r["phase_delay_ps"] for r in records[name]["modes"][mode]] for mode in ("even", "odd")]
        )

    fine = delays("6-fine")
    delta = fine[0] - fine[1]
    sample = fine[:, list(PROBES)]
    target = fast["buried-6"]["phase_delay_ps"]
    report = {
        "max_bare4_analytic_error_ps": absmax(delays("4-uniform") - LENGTH * 1e9 * np.sqrt(4.2) / c),
        "fast6_skew_ps": float(target[0] - target[1]),
        "fine6_skew_ps": delta.tolist(),
        "fine6_all_even_earlier": bool(np.all(delta < 0)),
        "max_fast6_skew_difference_ps": absmax(delta - (target[0] - target[1])),
        "max_fast6_relative_delay": absmax(fine / np.asarray(target)[:, None] - 1),
        "max_solver_residuals": np.max(
            [q["residual"] for v in records.values() for mode in v["modes"].values() for q in mode],
            axis=0,
        ).tolist(),
    }
    for key in ("coarse", "medium", "mirror", "wider", "far"):
        other = delays("6-" + key)
        ref = sample if other.shape == sample.shape else fine
        diff = other - ref
        report[key + "_change_ps"] = {"delay": absmax(diff), "skew": absmax(diff[0] - diff[1])}
    report["additional_boundary_checks"] = {}
    for label in ("wider", "far"):
        values = records["6-" + label]["skew_ps"]
        end = values[-1]
        changes = [
            abs(end - records["6-" + label + "-" + suffix]["skew_ps"][-1])
            for suffix in ("medium", "mirror")
        ]
        report["additional_boundary_checks"][label] = {
            "sidewall_mm": records["6-" + label]["sidewall_mm"],
            "skew_ps": values,
            "four_ghz_final_grid_change_ps": changes[0],
            "four_ghz_diagonal_change_ps": changes[1],
            "four_ghz_sign_resolved_by_grid_check": bool(abs(end) > max(changes)),
        }
    report["eigenproblems"] = sum(len(block) for v in records.values() for block in v["modes"].values())
    return report


def cases():
    for label, name, n, ids, wall, reverse in (
        ("4-uniform", "buried-4", LEVELS[1], PROBES, SIDEWALL, False),
        ("6-coarse", "buried-6", LEVELS[0], range(len(FREQ)), SIDEWALL, False),
        ("6-medium", "buried-6", LEVELS[1], range(len(FREQ)), SIDEWALL, False),
        ("6-fine", "buried-6", LEVELS[2], range(len(FREQ)), SIDEWALL, False),
        ("6-mirror", "buried-6", LEVELS[2], PROBES, SIDEWALL, True),
    ):
        yield label, (name, n, ids, wall, reverse)
    # Exploratory sidewall locations prompted by the near-zero result at
    # 5 mm. Keep all exploratory values and repeat at 5 and 8 on finer meshes.
    for w in SCOUT_WALLS:
        yield f"6-scan-{w:g}", ("buried-6", 8, PROBES, w, False)
    for label, w in (("wider", 5.0), ("far", 8.0)):
        for suffix, n, mirror in (
            ("-medium", LEVELS[1], False),
            ("", LEVELS[2], False),
            ("-mirror", LEVELS[2], True),
        ):
            yield "6-" + label + suffix, ("buried-6", n, PROBES, w, mirror)


def benchmark():
    records = {}
    for label, args in cases():
        records[label] = simulate(*args)
        print(label, records[label]["skew_ps"], flush=True)
    fast = nominal_lines()
    body = {
        "format": "pcbphys.multilayer.modes/1",
        "hardware_validation": "not_established",
        "script_sha256": _sha(Path(__file__)),
        "scikit_fem": sk.__version__,
        "scope": "Post hoc spectral phase check only. Infinite uniform PEC guide, one transverse symmetry mode per problem. No launches, losses, waveform, or hardware accuracy claim.",
        "dimensions_mm": {"width": WIDTH, "gap": GAP, "copper": THICK, "length": LENGTH},
        "geometry": GEOMETRIES,
        "fast": fast,
        "summary": summary(records, fast),
        "records": records,
    }
    return {**body, "result_sha256": digest(body)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", type=Path, default=DEST)
    args = parser.parse_args()
    result = benchmark()
    args.o.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n", encoding="utf8")
    print(result["summary"])
