"""Rebuild the two continuous capacitance checks, timed independently of the stream."""

from __future__ import annotations

import argparse
import json
import os
from statistics import median
from time import perf_counter_ns

from benchmarks import caprange_check as reference
from jsonschema import Draft202012Validator

from pcbphys import __version__
from pcbphys.caprange import RESULT, Request, code_hash, solve_file
from pcbphys.contract import decode, digest
from pcbphys.si.analysis import _cached
from tools.si_replay import ROOT, write

OUT = ROOT / "artifacts/stream"
EX = ROOT / "examples/si"
FILES = {name: EX / f"near100-{name}.range" for name in ("pair", "wide")}
SCHEMAS = {"request": Request.model_json_schema(), "result": RESULT.json_schema()}


def render(ref):
    template = (ROOT / "tools/caprange_viewer.template.html").read_text(encoding="utf-8")
    if template.count("@@RANGE@@") != 1:
        raise ValueError("Invalid caprange viewer template")
    payload = {k: ref[k] for k in ("cases", "circuits", "grid_pf", "summary", "result_sha256")}
    payload["project_version"] = __version__
    text = json.dumps(
        payload, ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":")
    )
    return template.replace("@@RANGE@@", text.replace("<", "\\u003c"))


def timing(reports):
    batches = {}
    for key, path in FILES.items():
        timings = []
        for _ in range(7):
            _cached.cache_clear()
            start = perf_counter_ns()
            trial = solve_file(path)
            elapsed = (perf_counter_ns() - start) / 1e6
            if reports[key] != trial:
                raise ArithmeticError("Load interval replay changed")
            timings.append(elapsed)
        batches[key] = {
            "durations_ms": timings,
            "median_ms": median(timings),
            "result_sha256": reports[key]["result_sha256"],
        }
        print("Capacitance", key, "median ms", median(timings), flush=True)
    data = {
        "format": "pcbphys.caprange.timing/1",
        "code_sha256": code_hash(),
        "script_sha256": reference.sha(__file__),
        "scope": "Warm process, fresh section cache, file and board input through full Python result, no process startup, JSON export or file output.",
        "thread_limits": {
            k: os.getenv(k) for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")
        },
        "cases": batches,
    }
    return {**data, "result_sha256": digest(data)}


def regenerate(timed=False):
    reports = {key: solve_file(path) for key, path in FILES.items()}
    for kind, schema in SCHEMAS.items():
        Draft202012Validator.check_schema(schema)
        validator = Draft202012Validator(schema)
        for key, path in FILES.items():
            validator.validate(decode(path.read_bytes()) if kind == "request" else reports[key])
        write(ROOT / f"docs/caprange.{kind}.schema.json", schema)
    for key, row in reports.items():
        if row["status"] != "ok":
            raise ValueError(row["quality"])
        write(OUT / f"caprange-{key}.json", row)
    ref = reference.evaluate(reports)
    write(OUT / "caprange-check.json", ref)
    print("Direct sums and LC networks", ref["summary"], flush=True)
    (OUT / "caprange.html").write_text(render(ref), encoding="utf-8", newline="\n")
    if timed:
        write(OUT / "caprange-timing.json", timing(reports))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--timing", action="store_true")
    args = cli.parse_args()
    regenerate(args.timing)
