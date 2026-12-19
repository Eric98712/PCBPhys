"""Freeze a prediction plan or evaluate a grouped hardware holdout."""

import argparse
import sys
from pathlib import Path

from ..contract import decode
from ..core import run_cli
from ..review import check_outputs, emit
from . import freeze, schema_for, solve


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("task", nargs="?", type=Path)
    group.add_argument("--freeze", type=Path, metavar="PLAN")
    group.add_argument("--schema", choices=["request", "result"])
    parser.add_argument("-o", "--out", type=Path)

    def run(args, parser):
        try:
            check_outputs(
                inputs=[p for p in (args.task, args.freeze, args.core) if p], out=args.out, html=None
            )
            if args.freeze:
                if args.out and args.out.exists():
                    raise ValueError("Choose a new file for the frozen plan")
                result = freeze(decode(args.freeze.read_bytes()))
            elif args.schema:
                result = schema_for(args.schema)
            else:
                result = solve(decode(args.task.read_bytes()))
            emit(result, args.out)
            return 3 if result.get("status") == "abstain" else 0
        except (ValueError, OSError, ArithmeticError, RecursionError) as exc:
            print(f"pcbphys.calibration: {str(exc)[:1200]}", file=sys.stderr)
            return 2

    return run_cli(parser, argv, run)


if __name__ == "__main__":
    raise SystemExit(main())
