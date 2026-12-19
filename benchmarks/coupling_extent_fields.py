"""Follow-up on the surface part of the original fixed suite.

Only independent P2 fields. No change to the fast solver or the original survey.
Include every surface section, regardless of the original decision.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from tools.multilayer_replay import read, sha, signed

from benchmarks import coupling_reference as p2
from benchmarks import coupling_survey_fields as plan
from pcbphys.contract import digest

DEST = plan.ROOT / "extent-fields.json"
# 96h, n=20 is reused directly from the archived independent survey fields.
GRADES = ((48, 20), (96, 20), (192, 20), (384, 20), (384, 13))


def inputs():
    design, fields = read(plan.PLAN), read(plan.FIELDS)
    if (
        design != plan.experiment()
        or fields["plan_sha256"] != design["result_sha256"]
        or fields["result_sha256"] != digest({k: v for k, v in fields.items() if k != "result_sha256"})
        or fields["extent_h"] != p2.EXTENT
        or p2.EXTENT != 96
    ):
        raise ValueError("Original suite changed")
    jobs = {k: v for k, v in design["groups"].items() if v["base"]["stackup"]["kind"] == "microstrip"}
    if len(jobs) != 8 or any(set(group) != set(plan.KEYS) for group in jobs.values()):
        raise ValueError("Require the whole surface subset")
    return design, jobs, fields


def capture():
    import skfem

    design, jobs, fields = inputs()
    data = {}
    for name, group in jobs.items():
        data[name] = {}
        for key, job in group.items():
            records = []
            for extent, n in GRADES:
                if extent == 96:
                    row = fields["groups"][name][key][-1]
                    if row["n"] != n:
                        raise ValueError("Original mesh index mismatch")
                else:
                    air, cap, size, residual = p2.triangles(plan.section(job), n, extent=extent)
                    row = {
                        "n": n,
                        "dofs": size,
                        "residual": residual,
                        "vacuum_f_m": air.tolist(),
                        "c_f_m": cap.tolist(),
                    }
                records.append({"extent_h": extent, **row})
            data[name][key] = records
            print(name, key, max(v["residual"] for v in records), flush=True)
    return signed(
        {
            "format": "pcbphys.coupling.extent-fields/1",
            "script_sha256": sha(Path(__file__)),
            "original_fields_sha256": fields["result_sha256"],
            "plan_sha256": design["result_sha256"],
            "scikit_fem": skfem.__version__,
            "scope": "32 surface sections. Far sides and top have zero normal flux. At each fixed n the same number of exterior elements span a different distance, so wall and mesh changes are not perfectly separable.",
            "groups": data,
        }
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=DEST)
    args = p.parse_args()
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(args.out)
    data = capture()
    args.out.parent.mkdir(exist_ok=True, parents=True)
    with args.out.open("x", encoding="utf8", newline="\n") as target:
        json.dump(data, target, sort_keys=True, indent=2, allow_nan=False)
        target.write("\n")
    print(data["format"], len(data["groups"]), "bases, SHA256", data["result_sha256"])


if __name__ == "__main__":
    main()
