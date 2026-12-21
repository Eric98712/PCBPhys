"""Read one JSON request per line and stream detached physics assessments."""

from __future__ import annotations

import argparse
import json
import sys
from contextlib import nullcontext
from pathlib import Path

from pydantic import ValidationError
from shapely.errors import GEOSException

from ..contract import decode
from ..core import run_cli
from . import MAX_BYTES, Request, evaluate


def rows(stream, root):
    from ..board import RouteSession

    session = RouteSession()
    while raw := stream.readline(MAX_BYTES + 1):
        key = None
        try:
            if len(raw) > MAX_BYTES:
                while raw and not raw.endswith(b"\n"):
                    raw = stream.readline(MAX_BYTES + 1)
                raise ValueError("Request exceeds 8 MiB")
            request = Request.model_validate(decode(raw))
            key = request.id
            yield evaluate(request, root=root, route_session=session)
        except (
            ValueError,
            ArithmeticError,
            OSError,
            RuntimeError,
            GEOSException,
            RecursionError,
        ) as exc:
            if isinstance(exc, ValidationError):
                error = exc.errors(include_input=False, include_url=False)[0]
                reason = f"{'.'.join(map(str, error['loc']))}: {error['msg']}"
            elif isinstance(exc, OSError):
                reason = "Input unavailable"
            else:
                reason = str(exc)
            yield {
                "format": "pcbphys.physics.response/1",
                "id": key,
                "status": "invalid",
                "detail": reason[:500],
            }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("requests", nargs="?", type=Path, help="Read stdin if omitted")
    parser.add_argument(
        "--root", type=Path, default=Path("."), help="Root for relative task and board files"
    )

    def run(args, parser):
        try:
            root = args.root.resolve(strict=True)
            if not root.is_dir():
                raise ValueError("Choose a root directory")
            with args.requests.open("rb") if args.requests else nullcontext(sys.stdin.buffer) as source:
                for result in rows(source, root):
                    print(json.dumps(result, allow_nan=False, separators=(",", ":")), flush=True)
            return 0
        except (ValueError, OSError) as exc:
            print(f"pcbphys.physics: {exc}", file=sys.stderr)
            return 2

    return run_cli(parser, argv, run)


if __name__ == "__main__":
    raise SystemExit(main())
