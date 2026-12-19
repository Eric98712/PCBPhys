"""Independent far-wall check on the complete surface subset of the fixed suite.

Re-evaluate all four questions, preserving the first decisions and abstentions.
Record all outcomes, including disagreements. These are numerical perturbations
of a particular family of lossless models, not an open-boundary error bound.
"""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
from tools.multilayer_replay import read, sha, signed, write

from benchmarks import coupling_extent_fields as source
from benchmarks import coupling_survey as survey
from benchmarks import coupling_survey_fields as plan
from benchmarks import loads_dominance
from pcbphys.contract import digest

DEST = plan.ROOT / "extent-results.json"
# Last entry is the 321-point sample of the same 384h, n=20 field.
INDEX = ("48h", "96h", "192h", "384h", "384h_coarser", "384h_half_grid")


def require(condition, reason):
    if not condition:
        raise ValueError("Surface domain check: " + reason)


def _validate(fields, original, design, jobs, retained):
    for data in fields, original:
        require(
            digest({k: v for k, v in data.items() if k != "result_sha256"}) == data["result_sha256"]
            and data["plan_sha256"] == design["result_sha256"],
            "wrong digest or plan",
        )
    require(
        fields["format"] == "pcbphys.coupling.extent-fields/1"
        and fields["script_sha256"] == sha(Path(source.__file__))
        and original["fields_sha256"] == fields["original_fields_sha256"] == retained["result_sha256"]
        and original["script_sha256"] == sha(Path(survey.__file__))
        and original["bisection_sha256"] == sha(Path(loads_dominance.__file__))
        and set(fields["groups"]) == set(jobs),
        "unexpected fields, survey or scripts",
    )
    for name, group in jobs.items():
        values = fields["groups"][name]
        require(set(values) == set(group), "missing design")
        for key, rows in values.items():
            require(
                tuple((r["extent_h"], r["n"]) for r in rows) == source.GRADES
                and rows[1] == {"extent_h": 96, **retained["groups"][name][key][-1]}
                and len({r["dofs"] for r in rows[:4]}) == 1
                and rows[-1]["dofs"] < rows[3]["dofs"],
                "wrong grade, mesh or reused field",
            )


def _section(job, rows, protocol):
    sweep = job["sweep"]
    f = np.linspace(sweep["start_hz"], sweep["stop_hz"], protocol["reference_points"])
    cases = [(f, survey._reference(job, row, f)) for row in rows]
    cases.append((f[::2], cases[3][1][::2]))
    peaks = [survey._peaks(s, freq, protocol) for freq, s in cases]
    return cases, peaks


def _spread(values, epsilon):
    data = np.asarray(values)
    require(len(data) == len(INDEX) and np.isfinite(data).all(), "incomplete samples")
    value = data[3]
    change = abs(value - data[2]) + abs(value - data[4]) + abs(value - data[5]) + epsilon
    return value, change


def _direction(left, right, metric, eps):
    a, da = _spread([r[metric] for r in left], eps)
    b, db = _spread([r[metric] for r in right], eps)
    delta = b - a
    width = da + db
    low, high = delta - width, delta + width
    return {
        "direction": survey._classify(low, high),
        "delta": delta.tolist(),
        "allowance": width.tolist(),
        "resolved_lower": int((high < 0).sum()),
        "resolved_higher": int((low > 0).sum()),
    }


def _disk(left, right, eps):
    factors = []
    for (f, a), (other, b) in zip(left, right, strict=True):
        np.testing.assert_array_equal(f, other)
        select = f > 0
        try:
            factors.append(
                [
                    loads_dominance.ceiling(f[select], x[select], y[select])["upper_factor"]
                    for x, y in ((a, b), (b, a))
                ]
            )
        except ArithmeticError:
            return {"direction": "unresolved", "reason": "normalization_or_pole"}
    v, d = _spread(factors, eps)
    below, above = (v + d < 1), (v - d > 1)
    require(not np.all(below), "mutually exclusive dominance")
    direction = (
        "lower" if below[0] else "higher" if below[1] else "reversal" if np.all(above) else "unresolved"
    )
    return {
        "direction": direction,
        "resolved_lower": int(above[1]),
        "resolved_higher": int(above[0]),
        "factors": factors,
        "allowance": d.tolist(),
    }


def _movements(cases):
    # Complex transfer change matters even where a frequency shift keeps the peak steady.
    def peak(first, second):
        return float(abs(first[:, (1, 3), 0] - second[:, (1, 3), 0]).max())

    s = [x[1] for x in cases]
    return {
        key: peak(s[a], s[b])
        for key, a, b in (
            ("48_to_96", 0, 1),
            ("96_to_192", 1, 2),
            ("192_to_384", 2, 3),
            ("mesh_at_384", 4, 3),
        )
    }


def _summary(rows, movements):
    distribution = {}
    for key in next(iter(movements.values())):
        a = [v[key] for v in movements.values()]
        distribution[key] = {"median": float(np.median(a)), "max": max(a)}
    return {
        "questions": len(rows),
        "sections": len(movements),
        "comparison_with_fast": survey._counts(rows),
        "reference_direction_transitions": dict(
            Counter(r["original_reference"] + "->" + r["expanded"]["direction"] for r in rows)
        ),
        "complex_changes": distribution,
        "sections_with_decreasing_changes": sum(
            m["48_to_96"] > m["96_to_192"] > m["192_to_384"] for m in movements.values()
        ),
    }


def benchmark(original, fields=None, verbose=False):
    fields = read(source.DEST) if fields is None else fields
    design, jobs, retained = source.inputs()
    _validate(fields, original, design, jobs, retained)
    original_surface = [r for r in original["rows"] if r["base"] in jobs]
    by_key = {(r["base"], r["change"], r["metric"]): r for r in original_surface}
    require(len(by_key) == len(original_surface) == 96, "missing or repeated question")
    rows, movements = [], {}
    protocol = design["protocol"]
    eps = protocol["epsilon"]
    for name, group in jobs.items():
        sections = {}
        for key, job in group.items():
            samples, peaks = _section(job, fields["groups"][name][key], protocol)
            require(peaks[1] == original["reference_peaks"][name][key][2], "changed 96h peaks")
            movements[name + "/" + key] = _movements(samples)
            sections[key] = (samples, peaks)
        left, a = sections["base"]
        for key in plan.KEYS[1:]:
            right, b = sections[key]
            for metric in plan.SCOPES:
                first = by_key[name, key, metric]
                ref = (
                    _disk(left, right, eps)
                    if metric == "passive_far2"
                    else _direction(a, b, metric, eps)
                )
                rows.append(
                    {
                        "base": name,
                        "change": key,
                        "metric": metric,
                        "first_sha256": first["prediction"]["result_sha256"],
                        "original_reference": first["reference"]["direction"],
                        "expanded": ref,
                        "outcome": survey.outcome(first["prediction"], ref),
                    }
                )
        if verbose:
            print(name, survey._counts(rows[-12:]), flush=True)
    return signed(
        {
            "format": "pcbphys.coupling.extent-comparison/1",
            "hardware_validation": "not_established",
            "survey_sha256": original["result_sha256"],
            "fields_sha256": fields["result_sha256"],
            "script_sha256": sha(Path(__file__)),
            "grades": list(INDEX),
            "scope": "Follow-up on all original surface sections. Each nominal peak or factor at 384h includes changes versus 192h, mesh 13 and 321 frequencies plus epsilon in its decision. Factors ordered candidate over baseline then inverse. No extrapolation or modification of predictions. Tests mesh and artificial walls together. Not an open-domain guarantee.",
            "movements": movements,
            "rows": rows,
            "summary": _summary(rows, movements),
        }
    )


def audit():
    data = read(DEST)
    require(data == benchmark(read(survey.RESULT)), "replay changed")
    return data["summary"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fields", type=Path, default=source.DEST)
    p.add_argument("--out", type=Path, default=DEST)
    args = p.parse_args()
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(args.out)
    data = benchmark(read(survey.RESULT), read(args.fields), verbose=True)
    write(args.out, data)
    print(data["summary"])


if __name__ == "__main__":
    main()
