"""Evaluate one passive receiver over a specified load range on a trusted local task."""

from __future__ import annotations

import argparse
import json
import sys
from contextlib import nullcontext
from pathlib import Path

from ..contract import decode
from ..core import run_cli
from . import LoadCase, LoadStudy


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("task", type=Path, nargs="?")
    p.add_argument("loads", type=Path, nargs="?")
    p.add_argument("--candidate", type=Path, help="Second coupling task with the same load conditions")
    p.add_argument(
        "--stream", action="store_true", help="Evaluate one {id, conditions} request per line"
    )
    p.add_argument("--input", type=Path, help="Read UTF-8 JSON Lines instead of stdin in stream mode")
    p.add_argument("--stats", action="store_true", help="Report stream totals on stderr")
    p.add_argument("--schema", action="store_true", help="Output the load input schema")
    p.add_argument("--result", action="store_true", help="With --schema, output the result schema")
    p.add_argument("-o", "--output", type=Path, help="Save to a new JSON file")
    return run_cli(p, argv, _run)


def _run(args, p):
    if (args.input or args.stats) and (not args.stream or args.schema):
        p.error("--input and --stats require a stream evaluation")
    try:
        if args.schema:
            if args.task or args.loads or args.candidate:
                p.error("--schema accepts no tasks")
            from .report import RESULT

            if args.stream:
                from .stream import RESPONSE, Request

                out = RESPONSE.json_schema() if args.result else Request.model_json_schema()
            else:
                out = RESULT.json_schema() if args.result else LoadCase.model_json_schema()
        else:
            if args.result:
                p.error("--result requires --schema")
            if args.stream:
                if not args.task or args.loads or args.output:
                    p.error("Provide a baseline task, optionally --candidate. Stream output is stdout.")
                from .stream import run

                base = LoadStudy(decode(args.task.read_bytes()), base_dir=args.task.parent)
                candidate = None
                if args.candidate:
                    path = args.candidate
                    candidate = LoadStudy(decode(path.read_bytes()), base_dir=path.parent)
                with args.input.open("rb") if args.input else nullcontext(sys.stdin.buffer) as source:
                    counts = run(source, sys.stdout.buffer, base, candidate)
                if args.stats:
                    print(json.dumps(counts), file=sys.stderr)
                if counts["invalid"] or not counts["total"]:
                    return 2
                return 3 if counts["abstain"] else 0
            if not args.task or not args.loads:
                p.error("Provide the coupling task and load file")
            spec = LoadCase.model_validate(decode(args.loads.read_bytes()))
            base = LoadStudy(decode(args.task.read_bytes()), base_dir=args.task.parent)
            if args.candidate:
                path = args.candidate
                out = base.compare(LoadStudy(decode(path.read_bytes()), base_dir=path.parent), spec)
            else:
                out = base.evaluate(spec)
        data = (json.dumps(out, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode("utf8")
        if args.output:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            with args.output.open("xb") as handle:
                handle.write(data)
        else:
            sys.stdout.buffer.write(data)
    except (ValueError, TypeError, OSError, ArithmeticError, RecursionError) as exc:
        print(json.dumps({"status": "invalid", "detail": str(exc)[:500]}), file=sys.stderr)
        return 2
    return 3 if out.get("status") == "abstain" else 0


if __name__ == "__main__":
    sys.exit(main())
