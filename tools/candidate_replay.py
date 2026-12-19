"""Rebuild and verify frozen-baseline geometry stream examples and timing."""

from __future__ import annotations

import argparse
from io import BytesIO

from benchmarks import candidate_feedback as trials
from jsonschema import Draft202012Validator

from pcbphys.contract import decode, digest
from pcbphys.feedback.stream import REQUEST, RESPONSE, CandidateStudy, code_hash, run
from tools.coupling_replay import EX, OUT, ROOT, read, write

SCHEMAS = {"request": REQUEST, "result": RESPONSE}
FIXTURES = {
    "sections": ("contiguous", "sections", "band", False),
    "lengths": ("ranking/length-44", "lengths", "next", True),
    "boards": ("partial-4", "boards", "next", True),
    "boards-rc": ("partial-4", "boards", "spacing", True),
    "boards-passive": ("partial-4", "boards", "passive", True),
}
TIMING = OUT / "candidates-timing.json"


def sample(key):
    name, source, method, coated = FIXTURES[key]
    kwargs = (
        {"metric": "next"} if method == "next" else {"load": read(EX / "loads" / (method + ".load"))}
    )
    if source == "boards":
        kwargs["boards"] = EX / "boards"
    if coated:
        kwargs["additional_coatings"] = [trials.FILM]
    engine = CandidateStudy(read(EX / (name + ".json")), base_dir=EX, **kwargs)
    raw = (EX / "candidates" / (source + ".jsonl")).read_bytes()
    inputs = [decode(x) for x in raw.splitlines()]
    out = BytesIO()
    counts = run(BytesIO(raw), out, engine)
    data = out.getvalue()
    output = [decode(x) for x in data.splitlines()]
    for adapter, rows in ((REQUEST, inputs), (RESPONSE, output)):
        check = Draft202012Validator(adapter.json_schema())
        for row in rows:
            check.validate(row)
    bodies = [a["result"] for a in output]
    if (
        counts["invalid"]
        or [a["id"] for a in inputs] != [a["id"] for a in output]
        or len({r["session_sha256"] for r in bodies}) != 1
        or any(
            r["result_sha256"] != digest({k: v for k, v in r.items() if k != "result_sha256"})
            for r in bodies
        )
        or any((a["result"]["metrics"] is not None) != (a["status"] == "ok") for a in output)
    ):
        raise ValueError("Bad geometry stream contract")
    if source == "boards":
        _, slot, changed, wide = bodies
        issue = slot["scenarios"][0]["candidate"]
        ok = (
            counts["ok"] == 1
            and counts["abstain"] == 3
            and issue["coordinates_mm"] == [125, 76]
            and issue["reasons"] == ["reference_gap"]
            and "port_geometry_mismatch" in changed["reasons"]
            and wide["metrics"]["direction"] == ("never_higher" if method == "passive" else "lower")
            and len(wide["scenarios"]) == 2
        )
    elif source == "lengths":
        ok = bodies[2]["reasons"] == ["scenario_reversal"] and counts["ok"] == 2
    else:
        ok = (
            counts["ok"] == 2
            and bodies[0]["metrics"]["direction"] == "higher"
            and bodies[1]["reasons"] == ["load_reversal"]
            and bodies[2]["metrics"]["direction"] == "lower"
        )
    if not ok:
        raise ValueError("Unexpected geometry response in " + key)
    return data, counts


def replay(check=False):
    for name, adapter in SCHEMAS.items():
        schema = adapter.json_schema()
        Draft202012Validator.check_schema(schema)
        path = ROOT / "docs" / ("feedback.stream." + name + ".schema.json")
        if check:
            if read(path) != schema:
                raise ValueError("Geometry stream schema " + name)
        else:
            write(path, schema)
    counts = {}
    for key in FIXTURES:
        data, counts[key] = sample(key)
        path = OUT / "candidates" / (key + ".jsonl")
        if check:
            if path.read_bytes() != data:
                raise ValueError("Stale geometry stream example " + key)
        else:
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_bytes(data)
    return counts


def audit():
    return {
        "candidate_code_sha256": code_hash(),
        "geometry_proposals": {"examples": replay(check=True), "timing": trials.audit(read(TIMING))},
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--timing", action="store_true")
    args = p.parse_args()
    print(replay(), flush=True)
    if args.timing:
        data = trials.benchmark()
        print(trials.audit(data), flush=True)
        write(TIMING, data)


if __name__ == "__main__":
    main()
