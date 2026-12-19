"""One optional resolution retry of the original survey's *abstentions* only.

The fixed survey fields and all its original decisions remain unchanged.
This is a follow-up diagnostic using the same designs, not another hold-out.
"""

from __future__ import annotations

import argparse
from collections import Counter
from copy import deepcopy
from pathlib import Path

from tools.multilayer_replay import read, sha, signed, write

from benchmarks import coupling_survey as survey
from benchmarks import coupling_survey_fields as plan
from pcbphys.contract import digest
from pcbphys.feedback import CouplingStudy
from pcbphys.loads import LoadStudy, code_hash

DEST = plan.ROOT / "survey-refinement.json"


def refine(job):
    if "settings" in job:
        raise ValueError("This study requires default base settings")
    return {**deepcopy(job), "settings": {"resolution": 24}}


def _details(report):
    info = {}
    for side in ("baseline", "candidate"):
        r = report.get(side)
        if r and r["status"] == "abstain":
            info[side] = {"reasons": r["quality"]["reasons"], "diagnostics": r["quality"]["diagnostics"]}
    return info


def one(group, protocol, pending):
    jobs = {k: refine(job) for k, job in group.items()}
    studies = {}
    receivers = {}

    def receiver(key):
        if key not in receivers:
            receivers[key] = LoadStudy(jobs[key])
        return receivers[key]

    records = []
    for row in pending:
        metric, change = row["metric"], row["change"]
        if metric in ("next", "fext"):
            if metric not in studies:
                studies[metric] = CouplingStudy(jobs["base"], metric=metric)
            report = studies[metric].evaluate(jobs[change])
        else:
            report = receiver("base").compare(
                receiver(change), survey._load(protocol, metric == "passive_far2")
            )
        prediction = survey._compact(report)
        records.append(
            {
                "base": row["base"],
                "change": change,
                "metric": metric,
                "first_sha256": row["prediction"]["result_sha256"],
                "prediction": prediction,
                "diagnostics": _details(report),
                "reference_direction": row["reference"]["direction"],
                "outcome": survey.outcome(prediction, row["reference"]),
            }
        )
    return records


def benchmark(original, verbose=False):
    if (
        original["result_sha256"] != digest({k: v for k, v in original.items() if k != "result_sha256"})
        or original["script_sha256"] != sha(Path(survey.__file__))
        or original["code_sha256"] != code_hash()
    ):
        raise ValueError("Stale original survey")
    design = plan.experiment()
    if design["result_sha256"] != original["plan_sha256"]:
        raise ValueError("Changed original plan")
    rows = []
    for name, group in sorted(design["groups"].items()):
        pending = [
            r for r in original["rows"] if r["base"] == name and r["outcome"] == "solver_abstained"
        ]
        if pending:
            new = one(group, design["protocol"], pending)
            rows.extend(new)
            if verbose:
                print(name, survey._counts(new), flush=True)
    result = survey.summary(rows)
    if result["all"]["total"] != original["summary"]["all"]["solver_abstained"]:
        raise ValueError("The retry must cover all and only the abstained cases")
    result["remaining_reference"] = dict(
        Counter(r["reference_direction"] for r in rows if r["outcome"] == "solver_abstained")
    )
    return signed(
        {
            "format": "pcbphys.coupling.refinement/1",
            "hardware_validation": "not_established",
            "code_sha256": code_hash(),
            "script_sha256": sha(Path(__file__)),
            "survey_sha256": original["result_sha256"],
            "scope": "Exploratory follow-up on all and only initial abstentions. Same geometry, 81 frequencies, terminal conditions, 96h extent and thresholds. Double section resolution from 12 to 24. No tuning of the fixed survey or reference cases.",
            "rows": rows,
            "summary": result,
        }
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=DEST)
    args = p.parse_args()
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(args.out)
    data = benchmark(read(survey.RESULT), verbose=True)
    write(args.out, data)
    print(data["summary"])


if __name__ == "__main__":
    main()
