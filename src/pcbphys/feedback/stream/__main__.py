"""Compare changing layouts against a frozen baseline and one specified metric or load."""

from __future__ import annotations

import argparse
import json
import sys
from contextlib import nullcontext
from pathlib import Path

from ...contract import decode
from ...core import run_cli
from .. import METRICS
from . import REQUEST, RESPONSE, CandidateStudy, run


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, nargs="?")
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--metric", choices=METRICS)
    choice.add_argument("--load", type=Path, help="Fixed shared RC or passive one-port hypothesis")
    parser.add_argument("--boards", type=Path, help="Stable folder of candidate KiCad board snapshots")
    parser.add_argument("--input", type=Path, help="UTF-8 JSONL file, default stdin")
    parser.add_argument("--stats", action="store_true")
    parser.add_argument(
        "--resolution",
        type=int,
        help="Set the same explicit section resolution for the complete session",
    )
    parser.add_argument("--schema", choices=("request", "result"))
    parser.add_argument(
        "--add-film", action="append", nargs=3, default=[], metavar=("THICKNESS_MM", "ER", "SOURCE")
    )
    return run_cli(parser, argv, _run)


def _run(args, parser):
    if args.schema:
        if args.resolution is not None:
            parser.error("Use --schema alone")
        if any(
            (args.baseline, args.metric, args.load, args.boards, args.input, args.stats, args.add_film)
        ):
            parser.error("Use --schema alone")
        obj = (REQUEST if args.schema == "request" else RESPONSE).json_schema()
        sys.stdout.buffer.write((json.dumps(obj, ensure_ascii=False, indent=2) + "\n").encode("utf8"))
        return 0
    if not args.baseline or not (args.metric or args.load):
        parser.error("A baseline and one of --metric or --load are required")
    try:
        films = [
            {"model": "rectangular_conformal", "thickness_mm": float(d), "er": float(er), "source": s}
            for d, er, s in args.add_film
        ]
        study = CandidateStudy(
            decode(args.baseline.read_bytes()),
            base_dir=args.baseline.parent,
            metric=args.metric,
            load=decode(args.load.read_bytes()) if args.load else None,
            boards=args.boards,
            resolution=args.resolution,
            additional_coatings=films,
        )
        with args.input.open("rb") if args.input else nullcontext(sys.stdin.buffer) as source:
            counts = run(source, sys.stdout.buffer, study)
    except (TypeError, ValueError, ArithmeticError, OSError, RecursionError) as e:
        print(json.dumps({"status": "invalid", "detail": str(e)[:500]}), file=sys.stderr)
        return 2
    if args.stats:
        print(json.dumps(counts), file=sys.stderr)
    if counts["invalid"] or not counts["total"]:
        return 2
    return 3 if counts["abstain"] else 0


if __name__ == "__main__":
    sys.exit(main())
