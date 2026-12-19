"""One JSON object per line, in order, flushing every independent response."""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from contextlib import nullcontext
from pathlib import Path

from ..core import run_cli
from . import Evaluator, Request, _invalid, _serialize, result_schema


def run(stream, output, engine):
    counts = Counter({"ok": 0, "abstain": 0, "invalid": 0})
    previous_hits, previous_misses = engine.hits, engine.misses
    for line in stream:
        try:
            response = engine.evaluate(line)
            encoded = _serialize(response)
        except (KeyError, IndexError, RuntimeError, AttributeError, UnicodeError) as exc:
            # Never turn a failed request into a zero metric or silently drop its row.
            response = _invalid(None, "processing_error", type(exc).__name__)
            encoded = _serialize(response)
        output.write(encoded + b"\n")
        output.flush()
        counts[response["status"]] += 1
    return {
        "total": sum(counts.values()),
        **counts,
        "cache_hits": engine.hits - previous_hits,
        "cache_misses": engine.misses - previous_misses,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, help="Optional root for relative JSON and KiCad input files"
    )
    parser.add_argument("--input", type=Path, help="UTF-8 JSON Lines file, default stdin")
    parser.add_argument(
        "--cache-size", type=int, default=64, help="Number of recent responses. Use 0 to disable"
    )
    parser.add_argument("--stats", action="store_true", help="Send totals to stderr at EOF")
    parser.add_argument(
        "--schema",
        choices=("request", "result"),
        nargs="?",
        const="request",
        help="Print the request or result JSON Schema and exit",
    )
    return run_cli(parser, argv, _run)


def _run(args, parser):
    if args.schema:
        schema = Request.model_json_schema() if args.schema == "request" else result_schema()
        print(json.dumps(schema, indent=2))
        return 0
    try:
        engine = Evaluator(args.root, cache_size=args.cache_size)
        with args.input.open("rb") if args.input else nullcontext(sys.stdin.buffer) as src:
            totals = run(src, sys.stdout.buffer, engine)
    except (ValueError, OSError) as exc:
        print(json.dumps({"status": "invalid", "error": str(exc)}), file=sys.stderr)
        return 2
    if args.stats:
        print(json.dumps(totals), file=sys.stderr)
    if totals["invalid"] or not totals["total"]:
        return 2
    return 3 if totals["abstain"] else 0


if __name__ == "__main__":
    sys.exit(main())
