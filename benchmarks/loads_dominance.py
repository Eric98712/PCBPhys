"""An independent test of same-load dominance over a passive disk.

For matched source and other terminations the transfer ratio, after removal
of its common zero, is a quotient of affine polynomials in Gamma. Its largest
modulus occurs on the circle. Test a proposed multiplier by maximizing a
trigonometric polynomial there. No use of the main solver's disk mapping.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from tools.multilayer_replay import read, sha, signed

from benchmarks import coupling_reference as ref
from benchmarks import loads_direct as direct
from benchmarks.external import coupling_spice as ac
from pcbphys.coupling.export import accepted_arrays
from pcbphys.loads import code_hash

KEYS = ("partial-4", "partial-4-wide")


def ceiling(f, narrow, wide, receiver=3, rho=1.0):
    if (
        not 0 <= rho <= 1
        or receiver not in (1, 3)
        or narrow.shape != wide.shape
        or narrow.shape != (len(f), 4, 4)
        or not all(np.isfinite(x).all() for x in (f, narrow, wide))
        or np.min(f) <= 0
        or not np.all(np.diff(f) > 0)
    ):
        raise ValueError("Expect positive frequencies and finite four-port data")
    a, b = narrow[:, receiver, receiver], wide[:, receiver, receiver]
    x, y = abs(narrow[:, receiver, 0]), abs(wide[:, receiver, 0])
    if np.min(x) < 1e-10 or max(abs(a).max(), abs(b).max()) * rho >= 1 - 1e-7:
        raise ArithmeticError("Unresolved normalization, or pole near load disk")

    def remainder(t):
        u = y * y
        v = (x * t) ** 2
        return (
            u * (1 + rho**2 * abs(a) ** 2)
            - v * (1 + rho**2 * abs(b) ** 2)
            + 2 * rho * abs(v * b - u * a)
        )

    lo = np.zeros(len(f))
    hi = 2 * y / x * (1 + rho * abs(a)) / (1 - rho * abs(b)) + 1e-12
    if np.any(remainder(hi) > 0):
        raise ArithmeticError("Unbracketed gain")
    for _ in range(60):
        mid = (lo + hi) / 2
        safe = remainder(mid) <= 0
        lo, hi = np.where(safe, lo, mid), np.where(safe, mid, hi)
    i = int(hi.argmax())
    if np.max((hi - lo) / (1 + hi)) > 1e-12:
        raise ArithmeticError("Bisection unresolved")
    return {
        "upper_factor": float(hi[i]),
        "critical_frequency_hz": float(f[i]),
        "max_bracket_width": float((hi - lo).max()),
        "points": len(f),
        "min_drive_transfer": float(x.min()),
    }


def benchmark(reports):
    p2 = read(ref.DEST / "p2.json")
    isolated = read(ref.DEST / "ranking-fields.json")
    f = np.linspace(0, 2e9, 2561)[1:]
    matrices = []
    for key in KEYS:
        parts = direct._independent(reports[key], isolated, p2)
        matrices.append(ref.direct(parts, 50.0, f))
    fn, nominal = accepted_arrays(reports[KEYS[0]])
    fw, model = accepted_arrays(reports[KEYS[1]])
    np.testing.assert_array_equal(fn, fw)
    groups = {"model": (fn[1:], nominal[1:], model[1:]), "independent_p2": (f, *matrices)}
    with np.load(ac.OUT, allow_pickle=False) as archive:
        for level in ac.LEVELS:
            name, other = (key + f"-{level}" for key in KEYS)
            np.testing.assert_array_equal(archive[name + "-f"], archive[other + "-f"])
            groups[f"ngspice_{level}"] = (
                archive[name + "-f"],
                archive[name + "-s"],
                archive[other + "-s"],
            )
    data = {
        key: {port: ceiling(*args, receiver=i) for i, port in ((1, "near2"), (3, "far2"))}
        for key, args in groups.items()
    }
    return signed(
        {
            "format": "pcbphys.loads.shared-passive/1",
            "hardware_validation": "not_established",
            "scope": "The same single passive termination on both boards at each sampled frequency, all other ports matched. Independent sign test and bisection. Numerical comparisons, no continuum or hardware bound.",
            "script_sha256": sha(Path(__file__)),
            "helper_sha256": sha(Path(direct.__file__)),
            "code_sha256": code_hash(),
            "pair_sha256": p2["result_sha256"],
            "isolated_sha256": isolated["result_sha256"],
            "ngspice_sha256": sha(ac.OUT),
            "records": data,
            "summary": {k: v["far2"]["upper_factor"] for k, v in data.items()},
        }
    )
