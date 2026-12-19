"""Screen the worst passive victim voltage across one continuous range of far shunt C."""

import argparse
import json
import sys
from pathlib import Path

from ..cli import _distinct, _emit
from ..contract import decode
from ..core import run_cli
from . import Request, evaluate


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("request", type=Path)
    parser.add_argument("-o", "--output", type=Path)
    return run_cli(parser, argv, _run)


def _run(args, parser):
    try:
        req = Request.model_validate(decode(args.request.read_bytes()))
        root = args.request.parent
        board = root / req.task.kicad.path if req.task.kicad else None
        _distinct(args.request, board, args.output)
        result = evaluate(req, base_dir=root)
        if args.output:
            _emit(result, args.output)
        else:
            raw = (json.dumps(result, allow_nan=False, ensure_ascii=False, indent=2) + "\n").encode()
            sys.stdout.buffer.write(raw)
        return 0 if result["status"] == "ok" else 3
    except (ValueError, OSError, RecursionError) as exc:
        print(f"Invalid request or file: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
