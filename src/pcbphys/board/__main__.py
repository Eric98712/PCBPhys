"""Run independent analyses on one read-only PCB snapshot."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from ..core import run_cli
from ..review import check_outputs, emit
from . import (
    draft_task,
    load_task,
    schema_for,
    solve,
    with_routes,
    write_route_touchstone,
    write_touchstone,
)
from .mesh_policy import with_auto_mesh
from .report import render_html


def _check_target(path, source, inputs):
    if (
        path.is_symlink()
        or (path.exists() and (not path.is_file() or path.stat().st_nlink != 1))
        or path.suffix.lower() not in (".s2p", ".s4p")
        or ":" in path.name
        or path.resolve().is_relative_to(source.parent)
        or any(p.suffix.lower() == ".eprj3" for p in path.resolve().parents)
        or any(p is not None and path.resolve() == p.resolve() for p in inputs)
    ):
        raise ValueError("Use a detached .s2p or .s4p outside the project directory")


def _run(args, parser):
    try:
        route_export = args.window is not None or args.circuit
        if route_export and not args.touchstone:
            parser.error("Select --touchstone for a window or conditional circuit")
        if args.draft:
            if (
                not args.task
                or args.schema
                or args.touchstone
                or args.html
                or args.analysis
                or args.route_review
                or args.auto_mesh is not None
            ):
                parser.error("Use --draft with one PCB and optional --out, --pcb and --thickness-unit")
            project = args.task.resolve(strict=True)
            check_outputs(inputs=[project], out=args.out, html=None, protected=project.parent)
            emit(draft_task(project, pcb=args.pcb, thickness_unit=args.thickness_unit), args.out)
            return 0
        if args.pcb is not None or args.thickness_unit is not None:
            parser.error("--pcb and --thickness-unit require --draft")
        if args.schema:
            if (
                args.task
                or args.touchstone
                or args.html
                or args.analysis
                or args.route_review
                or args.auto_mesh is not None
            ):
                parser.error("Choose either --schema or a board task")
            check_outputs(inputs=[], out=args.out, html=None)
            emit(schema_for(args.schema), args.out)
            return 0
        if args.task is None or (args.analysis and not args.touchstone):
            parser.error("Supply a board task. --analysis selects an ID for --touchstone")
        job = load_task(args.task)
        if args.auto_mesh is not None:
            job = with_auto_mesh(job, args.auto_mesh)
        if args.route_review:
            job = with_routes(job)
        project = (args.task.parent / job.project).resolve(strict=True)
        check_outputs(
            inputs=[args.task, project], out=args.out, html=args.html, protected=project.parent
        )
        selected = args.analysis
        if args.touchstone:
            _check_target(args.touchstone, project, [args.task, project, args.out, args.html])
            kind = "route" if route_export else "si"
            ids = [key for key, value in job.analyses.items() if value.kind == kind]
            if selected is None and len(ids) == 1:
                selected = ids[0]
            if selected not in ids:
                raise ValueError("Select a unique SI channel, or a route with --window ID or --circuit")
            nets = job.analyses[selected].nets
            count = 4 if nets and len(nets) == 2 and args.window is None else 2
            if args.touchstone.suffix.lower() != f".s{count}p":
                raise ValueError("Touchstone extension must match the requested port count")
        report = solve(job, base_dir=args.task.parent)
        if route_export:
            body = report["analyses"][selected]["result"] or {}
            if args.circuit and (body.get("circuit") or {}).get("status") != "ok":
                print("Conditional circuit unavailable. No Touchstone file written.", file=sys.stderr)
                emit(report, args.out, args.html, render_html)
                return 3
            write_route_touchstone(
                report, args.touchstone, analysis=selected, window=args.window, circuit=args.circuit
            )
        elif args.touchstone and report["analyses"][selected]["status"] == "ok":
            write_touchstone(report, args.touchstone, analysis=selected)
        elif args.touchstone:
            print("SI channel abstained. No Touchstone file written.", file=sys.stderr)
        emit(report, args.out, args.html, render_html)
        return 0 if report["status"] == "ok" else 3
    except (ValueError, OSError, RecursionError, RuntimeError, ArithmeticError) as exc:
        print(f"pcbphys.board: {exc}", file=sys.stderr)
        return 2


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", nargs="?", type=Path, help="pcbphys.board/1 JSON or PCB with --draft")
    parser.add_argument("--draft", action="store_true", help="Draft a <1 GHz screening task from a PCB")
    parser.add_argument("--pcb", help="EasyEDA Pro PCB title for --draft")
    parser.add_argument(
        "--thickness-unit", choices=["0.1mm", "mil"], help="Required for EasyEDA Pro drafts"
    )
    parser.add_argument("--schema", choices=["request", "result"])
    parser.add_argument("--out", "-o", type=Path)
    parser.add_argument("--html", type=Path, help="Detached, offline board report")
    parser.add_argument("--touchstone", type=Path, help="Write accepted S parameters (.s2p or .s4p)")
    parser.add_argument("--analysis", help="SI analysis ID when more than one sweep is present")
    parser.add_argument(
        "--route-review",
        action="store_true",
        help="Also screen the full routing of each single-ended or paired SI request",
    )
    parser.add_argument(
        "--auto-mesh",
        metavar="MAX_NODES",
        type=int,
        help="Try alternate sheet meshes within this ceiling. Existing explicit lower caps win.",
    )
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--window", help="Export a specific accepted local route window, e.g. W1")
    selection.add_argument(
        "--circuit", action="store_true", help="Export only an accepted conditional route circuit"
    )
    return run_cli(parser, argv, _run)


if __name__ == "__main__":
    raise SystemExit(main())
