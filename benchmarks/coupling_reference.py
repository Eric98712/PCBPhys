"""Independent P2 triangles and physical-basis 4x4 telegrapher equations.

Use different meshes and basis functions in z. No horizontal modes, scattering
junction, symmetry plane, or fitted transmission-line parameters in the reference.
"""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.constants import c, epsilon_0
from scipy.linalg import expm
from scipy.sparse.linalg import splu

from pcbphys.contract import digest
from pcbphys.coupling import code_hash, solve
from pcbphys.coupling.field import field
from pcbphys.coupling.schema import Pair
from pcbphys.si.schema import Stackup

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "artifacts/coupling/reference"
LEVELS = (4, 8, 12, 18, 24)
EXTENT = 96.0
# All plies start at the copper surface.
SURFACE = (((0.20, 4.2),), (), 1.0)
INNER = (((0.30, 4.4),), ((0.18, 3.7),), 3.7)
LAMINATE = (((0.12, 3.4), (0.18, 4.5)), ((0.10, 4.0), (0.08, 3.8)), 3.85)
CASES = {
    "short": (0.4, 0.24, 0.27, 0.035, *SURFACE),
    "wide": (0.4, 0.24, 0.67, 0.035, *SURFACE),
    "step": (0.2, 0.32, 0.42, 0.035, *SURFACE),
    "mirror": (0.4, 0.4, 0.30, 0.035, *SURFACE),
    "buried": (0.24, 0.4, 0.30, 0.035, *INNER),
    "laminate": (0.22, 0.42, 0.33, 0.035, *LAMINATE),
    "sheet": (0.26, 0.51, 0.20, 0.0, *SURFACE),
}


def _margin(h, n, extent):
    return np.r_[h * np.linspace(0, 1, n + 1)[:-1] ** 2, h * np.geomspace(1, extent, 3 * n + 1)]


def _plies(plies, n):
    p = [0.0]
    for h, _ in plies:
        p.extend(p[-1] + h * np.linspace(0, 1, n + 1)[1:] ** 2)
    return np.asarray(p)


def triangles(case, n, extent=EXTENT):
    """Two scalar Dirichlet problems on the complete cross section."""
    from skfem import Basis, BilinearForm, ElementTriP2, MeshTri, asm
    from skfem.helpers import dot, grad
    from skfem.models.poisson import laplace

    a, b, gap, t, lo, hi, side = case
    h = min(sum(v for v, _ in seq) for seq in (lo, hi) if seq)

    def both(span, m):
        return span * (1.0 - np.cos(np.linspace(0.0, np.pi, m + 1))) / 2

    x = np.r_[
        -_margin(h, n, extent)[:0:-1],
        both(a, 2 * n)[:-1],
        a + both(gap, 2 * n)[:-1],
        a + gap + both(b, 2 * n)[:-1],
        a + gap + b + _margin(h, n, extent),
    ]
    y = np.r_[
        -_plies(lo, n)[:0:-1],
        both(t, n)[:-1] if t else [],
        t + (_plies(hi, n) if hi else _margin(h, n, extent)),
    ]
    mesh = MeshTri.init_tensor(x, y)
    basis = Basis(mesh, ElementTriP2())
    xx, yy = basis.doflocs
    metal = (yy >= -1e-11) & (yy <= t + 1e-11)
    mask1 = metal & (xx >= -1e-11) & (xx <= a + 1e-11)
    mask2 = metal & (xx >= a + gap - 1e-11) & (xx <= a + gap + b + 1e-11)
    ground = yy <= y[0] + 1e-11
    if hi:
        ground |= yy >= y[-1] - 1e-11
    free = ~(mask1 | mask2 | ground)
    center = mesh.p[1, mesh.t].mean(axis=0)
    eps = np.full(len(center), float(side))
    for d, plies in ((-center, lo), (center - t, hi)):
        start = 0.0
        for thick, er in plies:
            eps[(d > start) & (d < start + thick)] = er
            start += thick

    @BilinearForm
    def dielectric(u, v, w):
        return w.epsilon * dot(grad(u), grad(v))

    records = []
    residual = 0.0
    for matrix in (asm(laplace, basis).tocsr(), asm(dielectric, basis, epsilon=eps[:, None]).tocsr()):
        v = np.column_stack((mask1, mask2)).astype(float)
        rhs = -(matrix @ v)[free]
        v[free] = splu(matrix[free][:, free].tocsc(), permc_spec="MMD_AT_PLUS_A").solve(rhs)
        flux = matrix @ v
        q = np.stack([flux[mask].sum(axis=0) for mask in (mask1, mask2)])
        residual = max(
            residual,
            float(
                max(
                    abs(q - v.T @ flux).max(),
                    abs(flux[free]).max(),
                    abs(flux.sum(axis=0)).max(),
                    abs(q - q.T).max(),
                )
                / np.min(q.diagonal())
            ),
        )
        if np.linalg.eigvalsh(q)[0] <= 0 or residual > 1e-8:
            raise ArithmeticError("Reference charge or potential failure")
        records.append(q * epsilon_0)
    return records[0], records[1], int(basis.N), residual


def fast(case, n=12, extent=EXTENT):
    w1, w2, g, t, lo, hi, wall = case

    def seq(rows):
        return [{"height_mm": h, "er": e} for h, e in rows]

    stack = Stackup(
        kind="stripline" if hi else "microstrip",
        height_mm=sum(h for h, _ in lo),
        er=lo[0][1],
        thickness_mm=t,
        lower_plies=seq(lo),
        upper_plies=seq(hi) if hi else None,
        side_er=wall if hi else None,
    )
    p = Pair(kind="pair", widths_mm=[w1, w2], gap_mm=g, length_mm=12)
    return field(stack, p, n, extent)


def record_fields():
    from skfem import __version__

    data = {}
    for key, case in CASES.items():
        refs = []
        for n in LEVELS:
            air, bulk, dofs, err = triangles(case, n)
            refs.append(
                {
                    "n": n,
                    "dofs": dofs,
                    "residual": err,
                    "vacuum_f_m": air.tolist(),
                    "c_f_m": bulk.tolist(),
                }
            )
            print(key, n, dofs, flush=True)
        data[key] = {"case": case, "levels": refs}
    return signed(
        {
            "format": "pcbphys.coupling.p2/1",
            "scikit_fem": __version__,
            "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "extent_h": EXTENT,
            "cases": data,
        }
    )


def signed(body):
    return {**body, "result_sha256": digest(body)}


def _blocks(section, z0):
    spec = section["geometry"]
    lengths = spec.get("lengths_mm", [spec.get("length_mm")] * 2)
    dx = np.asarray(lengths) * 1e-3
    a = np.asarray(section["l_h_m"]) * dx / z0
    b = np.asarray(section["c_f_m"]) * dx * z0
    return np.block([[np.zeros((2, 2)), a], [b, np.zeros((2, 2))]])


def direct(sections, z0, frequencies, *, diagonal=False):
    """Map left state to right state by exponentiation. Solve all 4 incident ports."""
    blocks = [_blocks(p, z0) for p in sections]
    if diagonal:
        blocks = [h * np.tile(np.eye(2), (2, 2)) for h in blocks]
    omega = -2j * np.pi * np.asarray(frequencies)
    a = np.eye(4)[:2]
    b = np.eye(4)[2:]
    left = np.vstack((a, a))
    right = np.vstack((b, -b))
    unknown_left = np.vstack((a, -a))
    unknown_right = np.vstack((b, b))
    out = []
    for k in omega:
        transfer = np.eye(4)
        for h in blocks:
            transfer = expm(k * h) @ transfer
        out.append(np.linalg.solve(transfer @ unknown_left - unknown_right, right - transfer @ left))
    return np.asarray(out)


def integrated(report, port, hz, n=24):
    """Independent physical-basis propagation and Gauss integration at the peak."""
    ref = report["reference_ohm"]
    sections = report["sections"]

    def state(s, index):
        return np.r_[np.eye(4)[:2, index] + s[:2, index], np.eye(4)[:2, index] - s[:2, index]]

    x = state(direct(sections, ref, [hz])[0], 0)
    y = state(direct(sections, ref, [hz], diagonal=True)[0], port)
    omega = 2j * np.pi * hz
    coords, w = np.polynomial.legendre.leggauss(n)
    result = {}
    for section in sections:
        h = _blocks(section, ref)
        d = h * np.tile(np.eye(2), (2, 2))
        if section["geometry"]["kind"] == "pair":
            terms = np.zeros(2, complex)
            for r, weight in zip((1 + coords) / 2, w / 2, strict=True):
                v = expm(-omega * h * r) @ x
                u = expm(-omega * d * r) @ y
                terms += weight * omega / 2 * np.array([-h[3, 0] * u[1] * v[0], h[1, 2] * u[3] * v[2]])
            result[section["index"]] = terms
        x = expm(-omega * h) @ x
        y = expm(-omega * d) @ y
    return result


def benchmark(records, examples):
    checks = {}
    for key, case in CASES.items():
        actual = records["cases"][key]
        if digest(actual["case"]) != digest(case):
            raise ValueError("Reference geometry mismatch")
        ref = fast(case)
        refined = fast(case, 18)

        def differences(row, ref=ref):
            a, b = np.array(row["vacuum_f_m"]), np.array(row["c_f_m"])
            ind = np.linalg.inv(a) / c**2
            ref_cap = ref.cap
            return {
                "max_c_rel": float(abs((ref_cap - b) / b).max()),
                "max_l_rel": float(abs((ref.ind - ind) / ind).max()),
                "mutual_c_rel": float(abs(ref_cap[0, 1] / b[0, 1] - 1)),
                "mutual_l_rel": float(abs(ref.ind[0, 1] / ind[0, 1] - 1)),
            }

        checks[key] = [differences(r) for r in actual["levels"]]
        prior, fine = actual["levels"][-2:]
        ca, cb = (np.asarray(row["c_f_m"]) for row in (prior, fine))
        la, lb = (np.linalg.inv(row["vacuum_f_m"]) / c**2 for row in (prior, fine))
        checks[key][-1].update(
            last_p2_cm_change_rel=float(abs(ca[0, 1] / cb[0, 1] - 1)),
            last_p2_lm_change_rel=float(abs(la[0, 1] / lb[0, 1] - 1)),
            fast_cm_change_rel=float(abs(ref.cap[0, 1] / refined.cap[0, 1] - 1)),
            fast_lm_change_rel=float(abs(ref.ind[0, 1] / refined.ind[0, 1] - 1)),
        )
    circuits = {}
    for name, r in examples.items():
        if not r.get("sweep"):
            continue
        s = r["sweep"]
        ref = direct(r["sections"], r["reference_ohm"], s["frequency_hz"])
        z = np.array(s["s_real"]) + 1j * np.array(s["s_imag"])
        worst = 0.0
        for port, label in ((1, "next"), (3, "fext")):
            hz = r["metrics"][label]["frequency_hz"]
            integrals = integrated(r, port, hz)
            for row in r["intervals"]:
                terms = np.array([complex(*row[label][k]) for k in ("electric_ri", "magnetic_ri")])
                worst = max(worst, float(abs(integrals[row["index"]] - terms).max()))
        circuits[name] = {
            "points": len(z),
            "max_s_abs": float(abs(ref - z).max()),
            "term_difference_abs": worst,
        }
    summary = {
        k: max(t[-1][k] for t in checks.values())
        for k in ("max_c_rel", "max_l_rel", "mutual_c_rel", "mutual_l_rel")
    }
    summary.update(
        max_s_abs=max(r["max_s_abs"] for r in circuits.values()),
        term_difference_abs=max(r["term_difference_abs"] for r in circuits.values()),
    )
    return signed(
        {
            "format": "pcbphys.coupling.reference/1",
            "code_sha256": code_hash(),
            "p2_sha256": records["result_sha256"],
            "fields": checks,
            "networks": circuits,
            "summary": summary,
        }
    )


if __name__ == "__main__":
    import json

    from tools.si_replay import write

    data = record_fields()
    write(DEST / "p2.json", data)
    folder = ROOT / "examples/coupling"
    reports = {
        p.stem: solve(json.loads(p.read_bytes()), base_dir=folder) for p in sorted(folder.glob("*.json"))
    }
    comparison = benchmark(data, reports)
    write(DEST / "direct.json", comparison)
    print(comparison["summary"])
