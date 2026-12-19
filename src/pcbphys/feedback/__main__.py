"""Compare two trusted local coupling inputs under matched material assumptions."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from ..contract import decode
from ..core import run_cli
from . import METRICS, CouplingStudy


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--metric", choices=METRICS, required=True)
    parser.add_argument(
        "--add-film",
        action="append",
        nargs=3,
        default=[],
        metavar=("THICKNESS_MM", "ER", "SOURCE"),
        help="Also check this hypothetical rectangular coating on both uncoated jobs. Repeatable.",
    )
    parser.add_argument(
        "--allow-length-change",
        action="store_true",
        help="Only for explicit models with externally verified path identity.",
    )
    parser.add_argument("-o", "--output", type=Path, help="Write to a new JSON file")
    return run_cli(parser, argv, _run)


def _run(args, parser):
    try:
        films = [
            {"model": "rectangular_conformal", "thickness_mm": float(d), "er": float(er), "source": s}
            for d, er, s in args.add_film
        ]
        baseline = decode(args.baseline.read_bytes())
        candidate = decode(args.candidate.read_bytes())
        study = CouplingStudy(
            baseline,
            metric=args.metric,
            base_dir=args.baseline.parent,
            additional_coatings=films,
            allow_length_change=args.allow_length_change,
        )
        response = study.evaluate(candidate, base_dir=args.candidate.parent)
        payload = (
            json.dumps(response, indent=2, ensure_ascii=False, allow_nan=False).encode("utf-8") + b"\n"
        )
        if args.output:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            with args.output.open("xb") as f:
                f.write(payload)
        else:
            sys.stdout.buffer.write(payload)
    except (ValueError, TypeError, ArithmeticError, OSError, RecursionError) as exc:
        print(json.dumps({"status": "invalid", "detail": str(exc)[:500]}), file=sys.stderr)
        return 2
    return 0 if response["status"] == "ok" else 3


if __name__ == "__main__":
    sys.exit(main())
