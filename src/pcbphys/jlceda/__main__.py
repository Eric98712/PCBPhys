"""Read EasyEDA Pro documents without editor sessions or project writes."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from ..core import run_cli
from ..review import check_outputs, emit
from . import JlcTask, load_task, read_board, solve
from .report import render_html


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    inspect = commands.add_parser(
        "inspect", help="List active PCB records, layers and straight copper lengths"
    )
    inspect.add_argument("project", type=Path)
    inspect.add_argument("--pcb")
    run = commands.add_parser("solve", help="Evaluate an eye or a plane pair from a saved project")
    run.add_argument("task", type=Path)
    run.add_argument("--html", type=Path)
    run.add_argument("--summary", action="store_true")
    run.add_argument("--native", type=Path, help="Trusted C++ SI or PDN library matching the task")
    schema = commands.add_parser("schema")
    for sub in (inspect, run):
        sub.add_argument(
            "--check-with", help="Validate saved PCB using the installed lceda-pro executable"
        )
    for sub in (inspect, run, schema):
        sub.add_argument("--out", "-o", type=Path)
    return run_cli(parser, argv, _run, inspect, run)


def _run(args, parser):
    try:
        if args.action == "schema":
            check_outputs(inputs=[], out=args.out, html=None)
            emit(JlcTask.model_json_schema(), args.out)
            return 0
        if args.action == "inspect":
            board = read_board(args.project, args.pcb)
            check_outputs(
                inputs=[args.project, board.path],
                out=args.out,
                html=None,
                protected=args.project.resolve().parent,
            )
            result = board.summary()
            if args.check_with:
                result["format_check"] = board.validate(args.check_with)
            board.unchanged()
            emit(result, args.out)
            return 0
        if args.html and args.summary:
            raise ValueError("Omit --summary to write an interactive report")
        job = load_task(args.task)
        project = (args.task.parent / job.project).resolve()
        check_outputs(
            inputs=[args.task, project], out=args.out, html=args.html, protected=project.parent
        )
        solver = None
        if args.native:
            if job.analysis.kind == "eye":
                from ..eye.native import NativeEye

                solver = NativeEye(args.native)
            else:
                from ..pdn.native import NativeTermination

                solver = NativeTermination(args.native)
        result = solve(
            job,
            base_dir=args.task.parent,
            summary=args.summary,
            check_with=args.check_with,
            solver=solver,
        )
        emit(result, args.out, args.html, render_html)
        return 0 if result["status"] == "ok" else 3
    except (
        ValueError,
        OSError,
        AttributeError,
        subprocess.TimeoutExpired,
        RecursionError,
        RuntimeError,
    ) as exc:
        print(f"pcbphys.jlceda: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
