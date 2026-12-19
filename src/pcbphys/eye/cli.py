"""Small CLI with independent outputs and a distinct exit for model abstention."""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path
from tempfile import NamedTemporaryFile

from .analysis import solve
from .report import render_html
from .schema import load_task, schema_for


def _outputs(inputs: list[Path], out: Path | None, html: Path | None) -> None:
    protected = [p.resolve() for p in inputs]
    for dest, ext in ((out, ".json"), (html, ".html")):
        if dest is None:
            continue
        target = dest.resolve()
        if (
            dest.suffix.lower() != ext
            or target.suffix.lower() != ext
            or dest.is_symlink()
            or (dest.exists() and (not dest.is_file() or dest.stat().st_nlink > 1))
            or any(p.suffix.lower() == ".eprj3" for p in target.parents)
            or (os.name == "nt" and ":" in dest.name)
        ):
            raise ValueError(f"Use a separate, regular {ext} report file outside the PCB project")
        if any(
            target == src or (target.exists() and src.exists() and target.samefile(src))
            for src in protected
        ):
            raise ValueError("Inputs and output files must have distinct paths")
        protected.append(target)


def _write(data: str, dest: Path | None) -> None:
    if dest is None:
        if hasattr(sys.stdout, "buffer") and not sys.stdout.isatty():
            sys.stdout.buffer.write(data.encode("utf-8"))
        else:
            sys.stdout.write(data)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=dest.parent, delete=False) as handle:
        tmp = Path(handle.name)
    try:
        tmp.write_bytes(data.encode("utf-8"))
        tmp.replace(dest)
    finally:
        tmp.unlink(missing_ok=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m pcbphys.eye", description="PRBS7 matched-channel eye"
    )
    commands = parser.add_subparsers(dest="action", required=True)
    run = commands.add_parser("solve", help="Evaluate a JSON .eye task. Exit 3 on model abstention")
    run.add_argument("task", type=Path)
    view = run.add_mutually_exclusive_group()
    view.add_argument("--html", type=Path, help="Write a standalone two-UI eye diagram")
    view.add_argument("--summary", action="store_true", help="Omit the full period from JSON")
    schema = commands.add_parser("schema", help="Export a JSON Schema")
    schema.add_argument("kind", choices=("task", "route", "result"), nargs="?", default="task")
    for cmd in (run, schema):
        cmd.add_argument("-o", "--out", "--output", type=Path, help="Write .json instead of stdout")
    args = parser.parse_args(argv)
    try:
        page = None
        if args.action == "schema":
            _outputs([], args.out, None)
            result = schema_for(args.kind)
        else:
            task = load_task(args.task)
            inputs = [args.task]
            if task.channel.kicad:
                inputs.append(args.task.parent / task.channel.kicad.path)
            _outputs(inputs, args.out, args.html)
            result = solve(task, base_dir=args.task.parent, include_waveform=not args.summary)
            if args.html:
                page = render_html(result)
        text = json.dumps(result, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False)
        _write(text + "\n", args.out)
        if page is not None:
            _write(page, args.html)
    except (OSError, ValueError, RecursionError, RuntimeError) as exc:
        print(f"Invalid channel eye task or output: {exc}", file=sys.stderr)
        return 2
    return 3 if result.get("status") == "abstain" else 0
