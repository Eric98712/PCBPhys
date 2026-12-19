"""Fixed two-line transfer survey. Freeze geometries before obtaining field data.

Cases combine four nominal stacks with four uniform routing patterns. No
coefficients are fitted and no layouts are filtered by the solver response.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from tools.multilayer_replay import read, sha, signed

from benchmarks import coupling_reference as p2

ROOT = p2.DEST
PLAN = ROOT / "survey-plan.json"
FIELDS = ROOT / "survey-fields.json"
KEYS = ("base", "gap_1um", "gap_120um", "widen_80um")
STACKS = {
    # lower plies starting at the trace, upper plies, side relative permittivity.
    "surface": (((0.16, 4.05),), (), 1.0),
    "surface_plies": (((0.11, 3.55), (0.14, 4.50)), (), 1.0),
    "buried": (((0.19, 4.10),), ((0.19, 4.10),), 4.1),
    "buried_plies": (((0.11, 3.7), (0.16, 4.3)), ((0.13, 4.15), (0.05, 3.9)), 4.0),
}
# Widths, initial edge gap, copper thickness, common length (mm), frequency endpoints (Hz).
PATTERNS = (
    (0.15, 0.28, 0.14, 0.018, 9.0, 0.0, 2.0e9),
    (0.35, 0.21, 0.36, 0.035, 24.0, 0.0, 3.0e9),
    (0.26, 0.26, 0.23, 0.035, 47.0, 1.5e9, 2.15e9),
    (0.42, 0.16, 0.72, 0.018, 78.0, 0.5e9, 2.50e9),
)
LEVELS = (8, 13, 20)
SCOPES = ("next", "fext", "rc_far2", "passive_far2")


def _plies(data):
    return [{"height_mm": h, "er": er} for h, er in data]


def experiment():
    groups = {}
    for stack, (lo, hi, side) in STACKS.items():
        for index, (a, b, g, t, length, start, stop) in enumerate(PATTERNS, 1):
            name = f"{stack}-{index}"
            stackup = {
                "kind": "stripline" if hi else "microstrip",
                "height_mm": round(sum(h for h, _ in lo), 6),
                "thickness_mm": t,
                "er": lo[0][1],
                "lower_plies": _plies(lo),
                "upper_plies": _plies(hi) if hi else None,
                "side_er": side if hi else None,
            }
            cases = {}
            for key, (da, dg) in zip(
                KEYS, ((0.0, 0.0), (0.0, 0.001), (0.0, 0.120), (0.08, -0.04)), strict=True
            ):
                cases[key] = {
                    "format": "pcbphys.coupling/1",
                    "name": name + "-" + key,
                    "stackup": stackup,
                    "reference_ohm": 50.0,
                    "sweep": {"start_hz": start, "stop_hz": stop, "points": 81},
                    "sections": [
                        {
                            "kind": "pair",
                            "length_mm": length,
                            "widths_mm": [round(a + da, 6), b],
                            "gap_mm": round(g + dg, 6),
                        }
                    ],
                }
            groups[name] = cases
    return signed(
        {
            "format": "pcbphys.coupling.transfer-plan/1",
            "hardware_validation": "not_established",
            "script_sha256": sha(Path(__file__)),
            "reference_script_sha256": sha(Path(p2.__file__)),
            "field_levels": list(LEVELS),
            "scope": "Fixed synthetic suite, four stacks by four uniform straight-line patterns, three changes per base. No mask, ends, bends, active devices or physical measurements. No random population interpretation.",
            "metrics": list(SCOPES),
            "changes": {
                "gap_1um": "Move trace 2 by 1 um, widths fixed.",
                "gap_120um": "Move trace 2 by 120 um, widths fixed.",
                "widen_80um": "Add 80 um to trace 1 width at fixed pitch. Gap decreases by 40 um.",
            },
            "protocol": {
                "models": "Public CouplingStudy and LoadStudy, default resolutions and prescribed grids. Include all 48 comparisons for each of four metrics. Keep every refusal and every conflicting sign.",
                "field": "Independent P2 triangle meshes. Solve vacuum and loaded cross-sections then propagate by direct physical-basis matrix exponential. Never use fast L,C in the reference.",
                "numerics": "For each transfer or multiplier, compare n=20 with n=13 and 641 with 321 points. Add both absolute changes and 1e-10. Report n=8 as an additional coarse diagnostic. Require separation from zero or unity after widening. This is a perturbation screen, not an error bound.",
                "loads": "Other three ports matched to 50 ohms. Receiver far2. Fast continuous 0.5 to 5 pF with parallel 1 Mohm checked against 19 common capacitors every 0.25 pF. Any resolved opposite point counts against a claimed direction. Full passive disk checked independently by sign bisection at the dense positive frequencies. The fast model tests only its specified frequency samples and midpoints.",
                "counts": "All cases retained as solver_abstained, reference_unresolved, agreed or opposed. A reference reversal contradicts any claimed common direction. Also report reference direction when the solver abstains.",
                "reference_points": 641,
                "capacitors_pf": [0.5 + i * 0.25 for i in range(19)],
                "rc_ohm": 1_000_000.0,
                "max_change_v_per_v": 0.001,
                "epsilon": 1e-10,
            },
            "groups": groups,
        }
    )


def section(job):
    p = job["sections"][0]
    stack = job["stackup"]

    def layers(name):
        return tuple((v["height_mm"], v["er"]) for v in stack[name] or [])

    return (
        *p["widths_mm"],
        p["gap_mm"],
        stack["thickness_mm"],
        layers("lower_plies"),
        layers("upper_plies"),
        stack["side_er"] or 1.0,
    )


def capture(plan):
    import skfem

    if plan != experiment():
        raise ValueError("The predeclared design suite changed")
    groups = {}
    for name, cases in plan["groups"].items():
        records = {}
        for key, job in cases.items():
            levels = []
            for n in LEVELS:
                vacuum, loaded, dofs, residual = p2.triangles(section(job), n)
                levels.append(
                    {
                        "n": n,
                        "vacuum_f_m": vacuum.tolist(),
                        "c_f_m": loaded.tolist(),
                        "dofs": dofs,
                        "residual": residual,
                    }
                )
            records[key] = levels
            print(name, key, dofs, residual, flush=True)
        groups[name] = records
    return signed(
        {
            "format": "pcbphys.coupling.transfer-fields/1",
            "plan_sha256": plan["result_sha256"],
            "scikit_fem": skfem.__version__,
            "extent_h": p2.EXTENT,
            "groups": groups,
        }
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", action="store_true", help="Write only the fixed design set")
    parser.add_argument("--out", type=Path, help="Write a new file instead of the default path")
    args = parser.parse_args()
    path = args.out or (PLAN if args.plan else FIELDS)
    if path.exists() or path.is_symlink():
        raise FileExistsError(path)
    data = experiment() if args.plan else capture(read(PLAN))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf8", newline="\n") as fh:
        json.dump(data, fh, sort_keys=True, indent=2, allow_nan=False)
        fh.write("\n")
    print(data["format"], len(data["groups"]), "bases, SHA256", data["result_sha256"])


if __name__ == "__main__":
    main()
