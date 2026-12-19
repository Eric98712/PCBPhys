"""python -m pcbphys.pdn solve examples/pdn/shared.pdn --out result.json --html result.html"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from ..core import run_cli
from ..review import check_outputs, emit
from . import load_task, schema_for, solve
from .html import render_html


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Read-only rectangular PDN assessment")
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("solve", help="Evaluate a strict JSON plane-pair task")
    run.add_argument("task", type=Path)
    run.add_argument("--out", "-o", type=Path)
    run.add_argument("--html", type=Path)
    run.add_argument("--summary", action="store_true", help="Skip frequency arrays for fast AI feedback")
    run.add_argument("--native", type=Path, help="Opt in to a locally built, trusted C++ shared library")
    schema = commands.add_parser("schema")
    schema.add_argument("kind", nargs="?", default="task", choices=["task", "result"])
    schema.add_argument("--out", "-o", type=Path)
    return run_cli(parser, argv, _run, run)


def _run(args, parser):
    try:
        if args.command == "schema":
            check_outputs(inputs=[], out=args.out, html=None)
            emit(schema_for(args.kind), args.out)
            return 0
        if args.summary and args.html:
            raise ValueError("HTML needs the full curve. Omit --summary")
        check_outputs(inputs=[args.task], out=args.out, html=args.html)
        task = load_task(args.task)
        options = {}
        if args.native:
            from .native import NativeTermination

            options["solver"] = NativeTermination(args.native)
        report = solve(task, include_curves=not args.summary, **options)
        emit(report, args.out, args.html, render_html)
        return 0 if report["status"] == "ok" else 3
    except (ValueError, OSError, AttributeError, RecursionError, RuntimeError) as exc:
        print(f"pcbphys.pdn: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
