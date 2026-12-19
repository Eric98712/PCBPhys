"""Refresh the request and response schemas, JSON Lines examples and optional timing report."""

from __future__ import annotations

import argparse
import json
from hashlib import sha256
from io import BytesIO

from benchmarks import stream_throughput as bench
from benchmarks import stream_windows as windows
from jsonschema import Draft202012Validator

from pcbphys import __version__
from pcbphys.contract import decode
from pcbphys.stream import Evaluator, Request, result_schema
from pcbphys.stream.__main__ import run
from tools import caprange_replay
from tools.si_replay import ROOT, write

OUT = ROOT / "artifacts/stream"
EXPECTED = {"total": 9, "ok": 7, "abstain": 2, "invalid": 0, "cache_hits": 1, "cache_misses": 8}


def examples():
    source = bench.EXAMPLE.read_bytes()
    target = BytesIO()
    stats = run(BytesIO(source), target, Evaluator(bench.EX))
    if stats != EXPECTED:
        raise ArithmeticError(stats)
    data = target.getvalue()
    for key, schema, rows in (
        ("request", Request.model_json_schema(), source),
        ("result", result_schema(), data),
    ):
        Draft202012Validator.check_schema(schema)
        validator = Draft202012Validator(schema)
        for line in rows.splitlines():
            validator.validate(decode(line))
        write(ROOT / f"docs/stream.{key}.schema.json", schema)
    OUT.mkdir(exist_ok=True, parents=True)
    (OUT / "examples.jsonl").write_bytes(data)
    print("Stream examples", stats, flush=True)
    return data


def render(report, curves):
    template = (ROOT / "tools/sampling_viewer.template.html").read_text(encoding="utf-8")
    if template.count("@@SAMPLE_DATA@@") != 1:
        raise ValueError("Invalid sampling viewer template")
    data = {
        "project_version": __version__,
        "summary": report["summary"],
        "version": report["native"]["ngspice"],
        "curves": curves,
        "peaks": {k: r["peak_v"] for k, r in report["cases"].items()},
        "result_sha256": report["result_sha256"],
    }
    payload = json.dumps(data, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")
    return template.replace("@@SAMPLE_DATA@@", payload)


def sampling_examples():
    blob = windows.stream_rows()
    result, curves = windows.evaluate(blob, display=True)
    page = render(result, curves)
    (OUT / "windows.jsonl").write_bytes(blob)
    write(OUT / "windows.json", result)
    (OUT / "index.html").write_text(page, encoding="utf-8", newline="\n")
    print("Sampling examples", result["summary"], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timing", action="store_true", help="Time the four workloads after replay")
    args = parser.parse_args()
    saved = examples()
    sampling_examples()
    caprange_replay.regenerate(args.timing)
    if args.timing:
        data = bench.benchmark()
        if sha256(saved).hexdigest() != data["first_pass"]["output_sha256"]:
            raise ArithmeticError("Timed demo and saved example differ")
        write(OUT / "timing.json", data)


if __name__ == "__main__":
    main()
