"""Read-only thermal solve with optional native dispatch and per-cell output."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from ..core import run_cli
from ..review import check_outputs, emit
from . import load_task, schema_for, solve


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m pcbphys.thermal", description=__doc__)
    parser.add_argument("task", nargs="?", type=Path)
    parser.add_argument("--schema", choices=("request", "result"))
    parser.add_argument("--field", action="store_true", help="Include the fine [layer,y,x] field")
    parser.add_argument("-o", "--out", type=Path)
    return run_cli(parser, argv, _run)


def _run(args, parser):
    if bool(args.schema) == bool(args.task) or (args.schema and args.field):
        parser.error("Supply a task with optional --field or choose --schema")
    try:
        if args.schema:
            check_outputs(inputs=[], out=args.out, html=None)
            emit(schema_for(args.schema), args.out)
            return 0
        task = load_task(args.task)
        inputs = [args.task]
        if task.electrical and task.electrical.job.kicad:
            inputs.append(args.task.parent / task.electrical.job.kicad.path)
        check_outputs(inputs=inputs, out=args.out, html=None)
        report = solve(task, base_dir=args.task.parent, include_field=args.field)
        emit(report, args.out)
        return 0 if report["status"] == "ok" else 3
    except (OSError, ValueError, RuntimeError, RecursionError, AttributeError) as exc:
        print(f"pcbphys.thermal: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
