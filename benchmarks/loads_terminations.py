"""Re-terminate the measured four-drive simulations with 36 fixed shunt combinations.

The reference solves simultaneous node voltages with a Norton source; there
is no reduction to a receiver reflection or reuse of the fast load formulas.
The public evaluator sees the same 141 frequencies as the numerical network.
"""

from __future__ import annotations

from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
from tools.multilayer_replay import ROOT, read, sha, signed

from pcbphys.contract import digest
from pcbphys.coupling.export import accepted_arrays
from pcbphys.loads import LoadStudy, code_hash

EX = ROOT / "examples/coupling"
REF = ROOT / "artifacts/coupling/reference"
PLAN = REF / "termination-plan.json"
PLAN_HASH = "1251f9e5d4fe3884dd2d9a5b8dd1cc7dfa377f6da41647efcb7f6d87ae2933a8"
LABELS = ("agreed", "opposed", "reference_unresolved", "solver_abstained")


def conditions(plan):
    axes = [plan[k] for k in ("near1_thevenin_ohm", "far1_shunts", "near2_shunt_ohm", "far2_shunt_pf")]
    for source, far, near, cap in product(*axes):
        yield {
            "format": "pcbphys.loads/1",
            "source": "Fixed termination plan, hypothetical single-frequency linear shunts",
            "source_ohm": source,
            "far1": dict(far),
            "receiver": "far2",
            "other_victim": {"r_ohm": near, "c_pf": 0},
            "unknown": {
                "kind": "parallel_rc",
                "r_ohm": plan["far2_shunt_ohm"],
                "min_pf": cap,
                "max_pf": cap,
            },
            "max_change_v_per_v": plan["max_change_v_per_v"],
        }


def nodal(f, s, case, z=50.0):
    """Solve (I-S)V = (I+S) Z0 (Is - Y V) without inverting I+S."""
    f, s = np.asarray(f), np.asarray(s)
    load = case["unknown"]
    if (
        f.ndim != 1
        or not len(f)
        or not np.isfinite(f).all()
        or f[0] < 0
        or not np.all(np.diff(f) > 0)
        or s.shape != (len(f), 4, 4)
        or not np.isfinite(s).all()
        or case["receiver"] != "far2"
        or load["kind"] != "parallel_rc"
        or load["max_pf"] != load["min_pf"]
        or not 0 < z < np.inf
    ):
        raise ValueError("Expected a finite four-port and one fixed far2 shunt")
    r = case["source_ohm"]
    ports = [
        (r, 0),
        (case["other_victim"]["r_ohm"], case["other_victim"]["c_pf"]),
        (case["far1"]["r_ohm"], case["far1"]["c_pf"]),
        (load["r_ohm"], load["min_pf"]),
    ]
    y = np.column_stack(
        [
            (1 / resistance if resistance is not None else 0) + 2j * np.pi * f * pf * 1e-12
            for resistance, pf in ports
        ]
    )
    plus = np.eye(4) + s
    matrix = np.eye(4) - s + plus * (z * y[:, None, :])
    rhs = plus[:, :, :1] * (z / r)
    cond = float(np.linalg.cond(matrix).max())
    if not cond < 1e8:
        raise ArithmeticError("Ill-conditioned termination")
    v = np.linalg.solve(matrix, rhs)[..., 0]
    current = -y * v
    current[:, 0] += 1 / r
    defect = (v - z * current) - (s @ (v + z * current)[..., None])[..., 0]
    residual = float(abs(defect).max())
    if not residual < 1e-8 or not np.isfinite(v).all():
        raise ArithmeticError("Terminal voltages fail the original wave relation")
    return v[:, 3], {"max_condition_2": cond, "max_residual_v_per_v": residual}


def sign(lo, hi):
    if not (np.isfinite([lo, hi]).all() and lo <= hi):
        raise ValueError("Invalid direction interval")
    return "lower" if hi < 0 else "higher" if lo > 0 else None


def decision(fast, lo, hi):
    reference = sign(lo, hi)
    if fast not in ("lower", "higher", None):
        raise ValueError("Unexpected fast direction")
    if fast is None:
        return "solver_abstained"
    if reference is None:
        return "reference_unresolved"
    return "agreed" if fast == reference else "opposed"


def _matrix(row, key):
    a = np.asarray(row[key], dtype=float)
    if a.ndim != 4 or a.shape[1:] != (4, 4, 2) or not np.isfinite(a).all():
        raise ValueError("Wrong complex data")
    return a[..., 0] + 1j * a[..., 1]


def _inputs(raw, reports, plan):
    sw = plan["sweep"]
    f = np.linspace(sw["start_hz"], sw["stop_hz"], sw["points"])
    if (
        raw["format"] != "pcbphys.coupling.multiport/1"
        or raw["hardware_validation"] != "not_established"
        or raw["port_order"] != plan["port_order"]
        or raw["frequency_hz"] != f.tolist()
        or raw["reference_ohm"] != plan["reference_ohm"]
        or raw["result_sha256"] != digest({k: v for k, v in raw.items() if k != "result_sha256"})
    ):
        raise ValueError("Different four-drive study")
    studies, nets = [], []
    for name in plan["designs"]:
        slices = raw["cases"][name]
        if (
            [v["mesh"] for v in slices] != ["coarse", "medium", "fine"]
            or any([d["drive"] for d in v["drives"]] != [1, 2, 3, 4] for v in slices)
            or raw["model_reports"][name] != reports[name]["result_sha256"]
            or reports[name]["reference_ohm"] != plan["reference_ohm"]
        ):
            raise ValueError("Missing drives or inconsistent model")
        grid, model = accepted_arrays(reports[name])
        use = np.flatnonzero((grid >= f[0]) & (grid <= f[-1]))
        np.testing.assert_array_equal(grid[use], f)
        job = dict(reports[name]["specification"], sweep=sw)
        studies.append(LoadStudy(job, base_dir=EX))
        nets.append(
            {
                "model": model[use],
                **{r["mesh"]: _matrix(r, "s_ri") for r in slices},
                "cut": _matrix(slices[-1], "s_cut_ri"),
            }
        )
    return f, studies, nets


def _one(f, networks, case, floor):
    responses, peaks = {}, {}
    for name, s in networks.items():
        h, q = nodal(f, s, case)
        responses[name] = h
        idx = int(abs(h).argmax())
        peaks[name] = {
            "peak_v_per_v": float(abs(h[idx])),
            "frequency_hz": float(f[idx]),
            "transfer_ri": [float(h[idx].real), float(h[idx].imag)],
            **q,
        }
    fine = responses["fine"]
    changes = {k: float(abs(fine - responses[k]).max()) for k in ("medium", "cut", "model")}
    diff = peaks["model"]["peak_v_per_v"] - peaks["fine"]["peak_v_per_v"]
    return {
        "peaks": peaks,
        "mesh_complex_change": changes["medium"],
        "cut_complex_change": changes["cut"],
        "max_complex_difference": changes["model"],
        "model_minus_fine_peak_v_per_v": diff,
        "observed_allowance_v_per_v": changes["medium"] + changes["cut"] + floor,
    }


def _compare(f, case, studies, nets, floor):
    a, b = (_one(f, n, case, floor) for n in nets)
    out = studies[0].compare(studies[1], case)
    for side, v in zip(("baseline", "candidate"), (a, b), strict=True):
        report = out[side]
        if not report or report["sweep"]["points"] != len(f):
            raise ValueError("Expected a public per-layout load report on the same grid")
        v["public_status"] = report["status"]
        v["public_reasons"] = report["quality"]["reasons"]
        v["public_sensitivity_v_per_v"] = report["quality"]["diagnostics"].get("sensitivity_v_per_v")
        if report["status"] == "ok":
            best = report["metrics"]["worst"]
            if abs(best["peak_v_per_v"] - v["peaks"]["model"]["peak_v_per_v"]) > 1e-10:
                raise ValueError("Public and simultaneous fast terminal solves disagree")
    delta = {m: b["peaks"][m]["peak_v_per_v"] - a["peaks"][m]["peak_v_per_v"] for m in a["peaks"]}
    x = delta["fine"]
    margin = a["observed_allowance_v_per_v"] + b["observed_allowance_v_per_v"]
    bounds = [x - margin, x + margin]
    pred = out["metrics"]["direction"] if out["metrics"] else None
    if pred and pred != sign(delta["model"], delta["model"]):
        raise ValueError("Fast direction mismatch")
    return {
        "case": case,
        "comparison_sha256": out["result_sha256"],
        "solver_status": out["status"],
        "solver_reasons": out["quality"]["reasons"],
        "solver_metrics": out["metrics"],
        "solver_direction": pred,
        "baseline": a,
        "candidate": b,
        "peak_delta_v_per_v": delta,
        "reference_window_v_per_v": bounds,
        "reference_direction": sign(*bounds),
        "comparison": decision(pred, *bounds),
    }


def summary(rows):
    counts = Counter(r["comparison"] for r in rows)
    if not rows or set(counts) - set(LABELS):
        raise ValueError("Missing or unknown termination decisions")
    ends = [r[k] for r in rows for k in ("baseline", "candidate")]
    accepted = [r for r in rows if r["solver_status"] == "ok"]
    return {
        "cases": len(rows),
        "resolved_by_fast": len(accepted),
        **{k: counts[k] for k in LABELS},
        "all_reference_unresolved": sum(v["reference_direction"] is None for v in rows),
        "nominal_fine_directions": dict(
            Counter(
                sign(r["peak_delta_v_per_v"]["fine"], r["peak_delta_v_per_v"]["fine"]) or "equal"
                for r in rows
            )
        ),
        "max_abs_peak_difference_v_per_v": max(abs(v["model_minus_fine_peak_v_per_v"]) for v in ends),
        "max_abs_delta_difference_v_per_v": max(
            abs(r["peak_delta_v_per_v"]["model"] - r["peak_delta_v_per_v"]["fine"]) for r in rows
        ),
        "max_abs_peak_difference_accepted_v_per_v": max(
            (
                abs(r[k]["model_minus_fine_peak_v_per_v"])
                for r in accepted
                for k in ("baseline", "candidate")
            ),
            default=None,
        ),
        "max_condition_2": max(p["max_condition_2"] for v in ends for p in v["peaks"].values()),
        "max_residual_v_per_v": max(
            p["max_residual_v_per_v"] for v in ends for p in v["peaks"].values()
        ),
    }


def benchmark(raw, reports):
    if sha(PLAN) != PLAN_HASH:
        raise ValueError("Different termination plan")
    plan = read(PLAN)
    f, studies, nets = _inputs(raw, reports, plan)
    rows = [
        _compare(f, case, studies, nets, plan["numerical_floor_v_per_v"]) for case in conditions(plan)
    ]
    if len(rows) != 36 or len({digest(r["case"]) for r in rows}) != len(rows):
        raise ValueError("Incomplete termination challenge")
    return signed(
        {
            "format": "pcbphys.loads.terminations/1",
            "hardware_validation": "not_established",
            "plan_sha256": PLAN_HASH,
            "multiport_sha256": raw["result_sha256"],
            "script_sha256": sha(Path(__file__)),
            "code_sha256": code_hash(),
            "frequency_hz": f.tolist(),
            "designs": plan["designs"],
            "summary": summary(rows),
            "rows": rows,
            "scope": "All 36 hypothetical terminations, same two layouts, discrete sampled voltage maxima relative to open source voltage. Model entries are independent nodal diagnostics even where the public evaluator declines. The sum of differences under mesh and time-window changes is not a certified bound. No device, fixture or hardware validation.",
        }
    )
