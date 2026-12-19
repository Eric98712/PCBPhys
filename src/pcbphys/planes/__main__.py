"""python -m pcbphys.planes examples/planes/polygon.json -o run/planes.json"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from ..core import run_cli
from ..review import check_outputs, emit
from . import load_task, schema_for, solve


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Polygon plane-pair impedance and resonance sensitivity"
    )
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("task", nargs="?", type=Path)
    group.add_argument("--schema", choices=["request", "result"])
    parser.add_argument("-o", "--out", type=Path)
    return run_cli(parser, argv, _run)


def _run(args, parser) -> int:
    try:
        check_outputs(inputs=[args.task] if args.task else [], out=args.out, html=None)
        if args.schema:
            emit(schema_for(args.schema), args.out)
            return 0
        report = solve(load_task(args.task), base_dir=args.task.parent)
        emit(report, args.out)
        return 0 if report["status"] == "ok" else 3
    except (ValueError, OSError, RuntimeError, RecursionError) as exc:
        print(f"pcbphys.planes: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
