"""Compare all fixed survey decisions with independent, more finely sampled networks."""

from __future__ import annotations

import argparse
from collections import Counter
from itertools import pairwise
from pathlib import Path

import numpy as np
from scipy.constants import c
from tools.multilayer_replay import read, sha, signed, write

from benchmarks import coupling_reference as reference
from benchmarks import coupling_survey_fields as plan
from benchmarks import loads_dominance as alternate
from pcbphys.contract import digest
from pcbphys.feedback import CouplingStudy
from pcbphys.loads import LoadStudy, code_hash

RESULT = plan.ROOT / "survey-results.json"
LIMITS = ("solver_abstained", "reference_unresolved", "agreed", "opposed")
SIDE = ("lower", "higher")


def _require(value, message):
    if not value:
        raise ValueError("Transfer survey: " + message)


def _reference(job, record, f):
    vacuum, loaded = (np.array(record[k]) for k in ("vacuum_f_m", "c_f_m"))
    _require(record["residual"] < 1e-8 and record["dofs"] > 1000, "reference field residual")
    for m in (vacuum, loaded):
        _require(
            m.shape == (2, 2)
            and np.isfinite(m).all()
            and np.linalg.eigvalsh(m).min() > 0
            and np.max(abs(m - m.T)) < 1e-8 * np.min(m.diagonal()),
            "reference section",
        )
    section = {"geometry": job["sections"][0], "l_h_m": np.linalg.inv(vacuum) / c**2, "c_f_m": loaded}
    _require(job["reference_ohm"] == 50, "expected matched 50 ohm sources")
    s = reference.direct([section], 50.0, f)
    _require(
        np.isfinite(s).all()
        and np.max(abs(s - s.transpose(0, 2, 1))) < 1e-8
        and np.max(abs(s.conj().transpose(0, 2, 1) @ s - np.eye(4))) < 1e-8,
        "direct reference reciprocity or energy",
    )
    return s


def _peaks(s, f, protocol):
    # Reference load by a scalar shunt-current relation. No use of LoadStudy matrices.
    caps = np.asarray(protocol["capacitors_pf"])
    y = 1 / protocol["rc_ohm"] + 2j * np.pi * f[:, None] * caps[None, :] * 1e-12
    r = s[:, 3, 3, None]
    den = 1 - r + (1 + r) * 50 * y
    if np.min(abs(den)) < 1e-8:
        raise ArithmeticError("External shunt is unresolved")
    gain = s[:, 3, 0, None] / den
    return {
        "next": [float(abs(s[:, 1, 0]).max())],
        "fext": [float(abs(s[:, 3, 0]).max())],
        "rc_far2": abs(gain).max(axis=0).tolist(),
    }


def _baseline(job, fields, protocol):
    sweep = job["sweep"]
    f = np.linspace(sweep["start_hz"], sweep["stop_hz"], protocol["reference_points"])
    _require([r["n"] for r in fields] == list(plan.LEVELS), "missing refinement level")
    _require(
        all(a["dofs"] < b["dofs"] for a, b in pairwise(fields)),
        "non-increasing field mesh",
    )
    matrices = [_reference(job, r, f) for r in fields]
    peaks = [_peaks(s, f, protocol) for s in matrices]
    peaks.append(_peaks(matrices[-1][::2], f[::2], protocol))
    return {"frequencies": f, "matrices": matrices, "peaks": peaks}


def _variation(values, epsilon):
    """Each entry is either a single value or a vector of 19 capacitor values."""
    coarse, mid, fine, half = np.asarray(values)
    return fine, abs(fine - mid) + abs(fine - half) + epsilon, abs(fine - coarse)


def _classify(left, right):
    """Separate an actual reversal from an inconclusive reference."""
    lower, higher = right < 0, left > 0
    if np.all(lower):
        return "lower"
    if np.all(higher):
        return "higher"
    if np.any(lower) and np.any(higher):
        return "reversal"
    return "unresolved"


def _direction(a, b, key, eps):
    rows = [_variation([item[key] for item in x["peaks"]], eps) for x in (a, b)]
    (base, da, ca), (candidate, db, cb) = rows
    difference = candidate - base
    width = da + db
    low, high = difference - width, difference + width
    return {
        "direction": _classify(low, high),
        "delta": difference.tolist(),
        "change_allowance": width.tolist(),
        "coarse_change_sum": (ca + cb).tolist(),
        "resolved_lower": int((high < 0).sum()),
        "resolved_higher": int((low > 0).sum()),
    }


def _passive(a, b, eps):
    f = a["frequencies"]
    tests = []
    for x, y in zip(a["matrices"], b["matrices"], strict=True):
        tests.append((f, x, y))
    tests.append((f[::2], a["matrices"][-1][::2], b["matrices"][-1][::2]))
    records = []
    for reverse in (False, True):
        factors = []
        for freq, narrow, wide in tests:
            use = freq > 0
            left, right = (wide, narrow) if reverse else (narrow, wide)
            try:
                factors.append(alternate.ceiling(freq[use], left[use], right[use])["upper_factor"])
            except ArithmeticError:
                return {"direction": "unresolved", "reason": "normalization_or_pole"}
        value, change, coarse = _variation(factors, eps)
        records.append(
            {"factor": float(value), "allowance": float(change), "coarse_change": float(coarse)}
        )
    lo, hi = (np.array([r["factor"] + mult * r["allowance"] for r in records]) for mult in (-1, 1))
    _require(not np.all(hi < 1), "incompatible multiplier directions")
    side = (
        "lower"
        if hi[0] < 1
        else ("higher" if hi[1] < 1 else ("reversal" if np.all(lo > 1) else "unresolved"))
    )
    return {
        "direction": side,
        "resolved_higher": int(lo[0] > 1),
        "resolved_lower": int(lo[1] > 1),
        "candidate_over_baseline": records[0],
        "baseline_over_candidate": records[1],
    }


def _load(protocol, disk):
    return {
        "format": "pcbphys.loads/1",
        "source": "Fixed numerical transfer survey",
        "source_ohm": 50.0,
        "far1": {"r_ohm": 50.0, "c_pf": 0.0},
        "other_victim": {"r_ohm": 50.0, "c_pf": 0.0},
        "receiver": "far2",
        "max_change_v_per_v": protocol["max_change_v_per_v"],
        "unknown": {"kind": "passive_disk", "max_reflection": 1.0}
        if disk
        else {
            "kind": "parallel_rc",
            "r_ohm": protocol["rc_ohm"],
            "min_pf": protocol["capacitors_pf"][0],
            "max_pf": protocol["capacitors_pf"][-1],
        },
    }


def _compact(result):
    metrics = result["metrics"]
    if metrics is None:
        direction = None
    else:
        direction = metrics["direction"]
        if direction == "never_higher":
            direction = "lower"
        elif direction == "never_lower":
            direction = "higher"
        _require(direction in SIDE, "direction semantics")
    quality = result["quality"]
    if result["status"] == "abstain":
        _require(metrics is None and quality["reasons"], "unqualified rejection")
    else:
        _require(result["status"] == "ok" and metrics and not quality["reasons"], "unqualified score")
    return {
        "direction": direction,
        "metrics": metrics,
        "reasons": quality["reasons"],
        "result_sha256": result["result_sha256"],
    }


def outcome(prediction, comparison):
    side = prediction["direction"]
    if side is None:
        return "solver_abstained"
    want = comparison["direction"]
    if side == want:
        return "agreed"
    # A single opposite observation refutes any claim over the complete common interval,
    # even when other observations are unresolved.
    if want == "unresolved" and not comparison.get(
        "resolved_" + ("lower" if side == "higher" else "higher"), 0
    ):
        return "reference_unresolved"
    return "opposed"


def _one(name, jobs, stored, protocol):
    fs = {k: _baseline(jobs[k], stored[k], protocol) for k in plan.KEYS}
    nominal = jobs["base"]
    checks = {key: CouplingStudy(nominal, metric=key) for key in ("next", "fext")}
    base = LoadStudy(nominal)
    rows = []
    for change in plan.KEYS[1:]:
        other = jobs[change]
        candidate = LoadStudy(other)
        a, b = fs["base"], fs[change]
        np.testing.assert_array_equal(a["frequencies"], b["frequencies"])
        eps = protocol["epsilon"]
        for key in plan.SCOPES:
            report = (
                checks[key].evaluate(other)
                if key in checks
                else base.compare(candidate, _load(protocol, key == "passive_far2"))
            )
            p = _compact(report)
            q = _passive(a, b, eps) if key == "passive_far2" else _direction(a, b, key, eps)
            rows.append(
                {
                    "base": name,
                    "change": change,
                    "metric": key,
                    "prediction": p,
                    "reference": q,
                    "outcome": outcome(p, q),
                }
            )
    return rows, {k: v["peaks"] for k, v in fs.items()}


def _counts(rows):
    count = Counter(row["outcome"] for row in rows)
    _require(sum(count[k] for k in LIMITS) == len(rows), "uncounted row")
    return {**{k: count[k] for k in LIMITS}, "total": len(rows)}


def summary(rows):
    return {
        "all": _counts(rows),
        "by_metric": {k: _counts([r for r in rows if r["metric"] == k]) for k in plan.SCOPES},
        "by_change": {k: _counts([r for r in rows if r["change"] == k]) for k in plan.KEYS[1:]},
        "refusal_reasons": dict(Counter(reason for r in rows for reason in r["prediction"]["reasons"])),
        "resolved_increases": sum(r["prediction"]["direction"] == "higher" for r in rows),
        "resolved_decreases": sum(r["prediction"]["direction"] == "lower" for r in rows),
    }


def benchmark(design=None, fields=None, verbose=False):
    design = read(plan.PLAN) if design is None else design
    fields = read(plan.FIELDS) if fields is None else fields
    _require(
        design == plan.experiment()
        and fields["plan_sha256"] == design["result_sha256"]
        and fields["result_sha256"] == digest({k: v for k, v in fields.items() if k != "result_sha256"})
        and fields["extent_h"] == reference.EXTENT
        and set(fields["groups"]) == set(design["groups"]),
        "different plan or field data",
    )
    rows = []
    snapshots = {}
    for name in sorted(design["groups"]):
        jobs = design["groups"][name]
        data = fields["groups"][name]
        _require(set(data) == set(jobs) == set(plan.KEYS), "case inventory")
        subset, peaks = _one(name, jobs, data, design["protocol"])
        rows += subset
        snapshots[name] = peaks
        if verbose:
            print(name, _counts(subset), flush=True)
    return signed(
        {
            "format": "pcbphys.coupling.transfer-survey/1",
            "hardware_validation": "not_established",
            "script_sha256": sha(Path(__file__)),
            "bisection_sha256": sha(Path(alternate.__file__)),
            "code_sha256": code_hash(),
            "plan_sha256": design["result_sha256"],
            "fields_sha256": fields["result_sha256"],
            "rows": rows,
            "summary": summary(rows),
            "reference_peaks": snapshots,
            "scope": "Fixed synthetic cases. Signs for matched sinusoidal peaks, 19 common RC samples and same passive one-port dominance. Finer sampled physical-basis solution of the same lossless 2-D assumptions, not a hardware test. The four questions per revision share geometry. No population accuracy or continuous-band bound.",
        }
    )


def audit():
    result = read(RESULT)
    _require(result == benchmark(), "replay changed")
    rows = result["rows"]
    _require(
        len(rows) == 192 and len({(r["base"], r["change"], r["metric"]) for r in rows}) == 192,
        "missing transfer decision",
    )
    _require(
        all(r["outcome"] == outcome(r["prediction"], r["reference"]) for r in rows),
        "classification mismatch",
    )
    return result["summary"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fields", type=Path, default=plan.FIELDS)
    parser.add_argument("--out", type=Path, default=RESULT)
    args = parser.parse_args()
    data = benchmark(fields=read(args.fields), verbose=True)
    if args.out.exists() and (
        args.out.is_symlink()
        or args.out.resolve() != RESULT.resolve()
        or read(args.out).get("format") != data["format"]
    ):
        raise FileExistsError(args.out)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    write(args.out, data)
    print(data["summary"])


if __name__ == "__main__":
    main()
