"""Stream compact eye and PDN feedback. No design or report files are written."""

from __future__ import annotations

import argparse
import json
import sys
from contextlib import nullcontext
from pathlib import Path

from ..core import run_cli
from .stream import Reviewer, run, schema_for


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, default=Path("."), help="Base directory for all requested paths"
    )
    parser.add_argument("--input", type=Path, help="JSONL file, otherwise consume stdin")
    parser.add_argument(
        "--native", type=Path, help="Trusted optional C++17 PDN backend, not request-selectable"
    )
    parser.add_argument(
        "--eye-native", type=Path, help="Trusted optional C++17 SI backend, not request-selectable"
    )
    parser.add_argument("--stats", action="store_true", help="Print summary counts on stderr")
    parser.add_argument("--schema", choices=["request", "result"])
    return run_cli(parser, argv, _run)


def _run(args, parser):
    if args.schema:
        print(json.dumps(schema_for(args.schema), indent=2))
        return 0
    try:
        solver = None
        if args.native is not None:
            from ..pdn.native import NativeTermination

            solver = NativeTermination(args.native)
        eye_solver = None
        if args.eye_native is not None:
            from ..eye.native import NativeEye

            eye_solver = NativeEye(args.eye_native)
        reviewer = Reviewer(args.root, solver=solver, eye_solver=eye_solver)
        with args.input.open("rb") if args.input else nullcontext(sys.stdin.buffer) as stream:
            counts = run(stream, sys.stdout.buffer, reviewer)
    except (ValueError, OSError, AttributeError, RuntimeError) as exc:
        print(f"pcbphys.review: {exc}", file=sys.stderr)
        return 2
    if args.stats:
        print(json.dumps(counts), file=sys.stderr)
    if counts["invalid"] or not counts["total"]:
        return 2
    return 3 if counts["abstain"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
