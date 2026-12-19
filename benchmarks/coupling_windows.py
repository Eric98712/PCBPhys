"""Independent P2 triangles on public unequal-width windows, with a mask what-if.

The added rectangular conformal dielectric is a hypothetical perturbation,
not a measured mask profile and not present in nominal PCBPhys input.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.constants import c, epsilon_0
from scipy.sparse.linalg import splu
from tools.coupling_replay import REF, read, sha, signed, write

from benchmarks.coupling_reference import EXTENT, _margin, _plies
from pcbphys.contract import digest
from pcbphys.coupling import code_hash, solve

LEVELS = (5, 9, 14)
COAT = 0.015
COAT_ER = 3.4


def fields(task, n):
    from skfem import Basis, BilinearForm, ElementTriP2, MeshTri, asm
    from skfem.helpers import dot, grad

    stack = task["stackup"]
    (p,) = task["sections"]
    a, b = p["widths_mm"]
    gap = p["gap_mm"]
    h, t = stack["height_mm"], stack["thickness_mm"]
    plies = [(d["height_mm"], d["er"]) for d in stack["lower_plies"]]
    d = COAT
    if stack["kind"] != "microstrip" or min(gap / 2, t, h) <= d:
        raise ValueError("Use this reference only on the seven surface windows")

    def grade(lo, hi):
        return lo + (hi - lo) * (np.linspace(0, 1, n + 1) ** 2.5)

    def both(lo, hi):
        center = (lo + hi) / 2
        return np.r_[grade(lo, center)[:-1], grade(hi, center)[::-1]]

    end = a + gap + b
    x = np.r_[
        -_margin(h, n, EXTENT)[:n:-1],
        -np.geomspace(h, d, n + 1)[:-1],
        grade(0, -d)[:0:-1],
        both(0, a)[:-1],
        grade(a, a + d)[:-1],
        both(a + d, a + gap - d)[:-1],
        grade(a + gap, a + gap - d)[:0:-1],
        both(a + gap, end)[:-1],
        grade(end, end + d)[:-1],
        end + np.geomspace(d, h, n + 1)[:-1],
        end + _margin(h, n, EXTENT)[n:],
    ]
    y = np.r_[
        -_plies(plies, 2 * n)[:0:-1],
        grade(0, d)[:-1],
        grade(t, d)[:0:-1],
        grade(t, t + d)[:-1],
        t + np.geomspace(d, h, n + 1)[:-1],
        t + _margin(h, n, EXTENT)[n:],
    ]
    if min(np.diff(x).min(), np.diff(y).min()) <= 0:
        raise ArithmeticError("Non-conforming P2 mesh")
    mesh = MeshTri.init_tensor(x, y)
    basis = Basis(mesh, ElementTriP2())
    xx, yy = basis.doflocs
    line = (yy >= -1e-10) & (yy <= t + 1e-10)
    electrodes = np.stack(
        [line & (xx >= u - 1e-10) & (xx <= v + 1e-10) for u, v in [(0, a), (a + gap, end)]], axis=1
    )
    free = ~(electrodes.any(axis=1) | (yy <= -h + 1e-10))
    u, v = mesh.p[:, mesh.t].mean(axis=1)
    vac = np.ones(len(u))
    bulk = vac.copy()
    start = 0.0
    for height, er in plies:
        bulk[(-v > start) & (-v < start + height)] = er
        start += height
    coat = bulk.copy()
    mask = ((v > 0) & (v < d)) | (
        (v > 0) & (v < t + d) & (((u > -d) & (u < a + d)) | ((u > a + gap - d) & (u < end + d)))
    )
    coat[mask] = COAT_ER

    @BilinearForm
    def weak(phi, psi, w):
        return w.er * dot(grad(phi), grad(psi))

    data = {}
    for key, eps in [("vacuum", vac), ("bare", bulk), ("coated", coat)]:
        k = asm(weak, basis, er=eps[:, None]).tocsr()
        potential = electrodes.astype(float)
        potential[free] = splu(k[free][:, free].tocsc(), permc_spec="MMD_AT_PLUS_A").solve(
            -(k @ potential)[free]
        )
        flux = k @ potential
        charge = electrodes.T @ flux
        residual = (
            max(
                abs(flux.sum(axis=0)).max(),
                abs(flux[free]).max(),
                abs(charge - charge.T).max(),
                abs(charge - potential.T @ flux).max(),
            )
            / charge.diagonal().min()
        )
        if not residual < 1e-7 or charge[0, 1] >= 0 or np.linalg.eigvalsh(charge).min() <= 0:
            raise ArithmeticError("P2 charge check failed")
        data[key] = {"pf_per_m": (charge * epsilon_0 * 1e12).tolist(), "residual": float(residual)}
    return {"dofs": int(basis.N), "n": n, "matrices": data}


def metrics(entry):
    p = entry["matrices"]
    vac, bare, coat = (np.asarray(p[k]["pf_per_m"]) for k in ("vacuum", "bare", "coated"))
    ind = np.linalg.inv(vac * 1e-12) * 1e9 / c**2

    def k(a):
        return float(abs(a[0, 1]) / np.sqrt(np.prod(a.diagonal())))

    return {
        "cm_pf_per_m": float(-bare[0, 1]),
        "lm_nh_per_m": float(ind[0, 1]),
        "k_c": k(bare),
        "k_l": k(ind),
        "mask_k_c": k(coat),
        "mask_cm_pf_per_m": float(-coat[0, 1]),
    }


def summarize(entries):
    result = []
    for item in entries:
        fast = item["nominal"]
        prev, fine = [metrics(r) for r in item["levels"][-2:]]
        out = {}
        for k in fine:
            out[k + "_rel"] = float(abs(fast[k] / fine[k] - 1))
            out[k + "_last_change_rel"] = float(abs(prev[k] / fine[k] - 1))
        out.update(
            mask_cm_change_rel=abs(fine["mask_cm_pf_per_m"] / fine["cm_pf_per_m"] - 1),
            mask_k_c_change_abs=abs(fine["mask_k_c"] - fine["k_c"]),
        )
        result.append(out)
    return {k: max(r[k] for r in result) for k in result[0]}


def inputs(study):
    for name, group in sorted(study["demos"].items()):
        for i, item in enumerate(group["windows"], 1):
            if item["status"] == "ok":
                film = {
                    "model": "rectangular_conformal",
                    "er": COAT_ER,
                    "thickness_mm": COAT,
                    "source": "Hypothetical film on public cross section",
                }
                report = solve({**item["task"], "coating": film})
                if report["status"] != "ok":
                    raise ArithmeticError(report["quality"])
                coated = report["intervals"][0]
                if coated["lm_nh_per_m"] != item["local_interval"]["lm_nh_per_m"]:
                    raise ArithmeticError("The dielectric cannot change the PEC vacuum inductance")
                yield (
                    item["task"],
                    {
                        "board": name,
                        "number": i,
                        "task_sha256": digest(item["task"]),
                        "nominal": {
                            **{
                                k: item["local_interval"][k]
                                for k in ("cm_pf_per_m", "lm_nh_per_m", "k_c", "k_l")
                            },
                            "mask_k_c": coated["k_c"],
                            "mask_cm_pf_per_m": coated["cm_pf_per_m"],
                        },
                    },
                )


def benchmark():
    import skfem

    from benchmarks import coupling_reference

    study = read(REF / "windows.json")
    values = []
    for job, info in inputs(study):
        print(info["board"], info["number"], flush=True)
        values.append({**info, "levels": [fields(job, n) for n in LEVELS]})
    return signed(
        {
            "format": "pcbphys.coupling.public-fields/1",
            "code_sha256": code_hash(),
            "source_sha256": study["result_sha256"],
            "script_sha256": sha(Path(__file__)),
            "helper_sha256": sha(Path(coupling_reference.__file__)),
            "skfem": skfem.__version__,
            "hardware_validation": "not_established",
            "mask_mm": COAT,
            "mask_er": COAT_ER,
            "extent_h": EXTENT,
            "scope": "Cross-section only, isolated traces above ideal plane. Conformal dielectric is a separate hypothetical stress test.",
            "records": values,
            "summary": summarize(values),
        }
    )


if __name__ == "__main__":
    out = benchmark()
    write(REF / "public-fields.json", out)
    print(out["summary"])
