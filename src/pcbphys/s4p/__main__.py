"""Compare a pair of accepted coupling reports against two single-ended Touchstone files."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

from ..contract import decode
from . import Observation, check_pair
from .schema import RESULT


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("baseline", type=Path, nargs="?")
    p.add_argument("candidate", type=Path, nargs="?")
    p.add_argument("manifest", type=Path, nargs="?")
    p.add_argument("--metric", choices=("next", "fext"))
    p.add_argument("--schema", choices=("request", "result"))
    p.add_argument("-o", "--output", type=Path, help="Write a new UTF-8 JSON file")
    args = p.parse_args(argv)
    try:
        if args.schema:
            if args.baseline or args.candidate or args.manifest or args.metric:
                p.error("--schema cannot be combined with a comparison")
            report = (
                Observation.model_json_schema() if args.schema == "request" else RESULT.json_schema()
            )
        else:
            if not args.manifest or not args.metric:
                p.error("Provide both reports, the observation manifest and --metric next or fext")
            report = check_pair(
                decode(args.baseline.read_bytes()),
                decode(args.candidate.read_bytes()),
                decode(args.manifest.read_bytes()),
                metric=args.metric,
                base_dir=args.manifest.parent,
            )
        payload = (json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode(
            "utf8"
        )
        if args.output:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            with args.output.open("xb") as out:
                out.write(payload)
        else:
            sys.stdout.buffer.write(payload)
    except (
        ValueError,
        TypeError,
        ArithmeticError,
        OSError,
        RecursionError,
        np.linalg.LinAlgError,
    ) as exc:
        print(json.dumps({"status": "invalid", "detail": str(exc)[:500]}), file=sys.stderr)
        return 2
    return 3 if report.get("status") == "abstain" else 0


if __name__ == "__main__":
    sys.exit(main())
