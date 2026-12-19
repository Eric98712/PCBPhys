"""Consistent source, input and result identification and detached JSON output."""

from __future__ import annotations

import argparse
import sys
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from typing import Annotated, Literal

from pydantic import Field

from ..contract import decode, digest
from ..core import current, run_cli
from ..evaluate import _code_hash
from ..review import check_outputs, emit
from ..schema import Name, Spec

Hash = Annotated[str, Field(pattern=r"^[a-f0-9]{64}$")]


class Record(Spec):
    status: Literal["ok", "abstain"]
    name: Name
    code_sha256: Hash
    task_sha256: Hash
    result_sha256: Hash
    backend: str
    hardware_validation: Literal["not_established", "published_holdout_only", "local_holdout_only"]


def validated(contract, task):
    """Recheck mutable models including any edited nested fields before dispatch."""
    return contract.model_validate(task.model_dump() if isinstance(task, contract) else task)


@lru_cache(maxsize=32)
def sources(*packages: str) -> str:
    """Stable across a source tree and an installed wheel."""
    root = Path(__file__).resolve().parents[1]
    files = {p for folder in ("physics", *packages) for p in (root / folder).glob("*.py")}
    return digest(
        {
            "shared": _code_hash(),
            "modules": {
                p.relative_to(root).as_posix(): sha256(
                    p.read_bytes().replace(b"\r\n", b"\n")
                ).hexdigest()
                for p in files
            },
        }
    )


def finish(result_type, task, code, *, hardware_validation="not_established", backend=None, **fields):
    core = current()
    report = {
        **fields,
        "name": task.name,
        "code_sha256": code,
        "task_sha256": digest(task.model_dump(mode="json")),
        "backend": backend or (core.identity if core else "python"),
        "hardware_validation": hardware_validation,
    }
    report["result_sha256"] = digest(report)
    result_type.model_validate(report)
    return report


def verify(model, report, code):
    model.model_validate(report)
    if report["code_sha256"] != code:
        raise ValueError("Report belongs to a different solver revision")
    if digest({k: v for k, v in report.items() if k != "result_sha256"}) != report["result_sha256"]:
        raise ValueError("Report digest mismatch")


def schema(kind, request, result):
    if kind not in ("request", "result"):
        raise ValueError("Choose request or result")
    return (request if kind == "request" else result).model_json_schema()


def command(description, solve, schema_for, argv=None, *, catalog=None):
    parser = argparse.ArgumentParser(description=description)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("task", nargs="?", type=Path)
    group.add_argument("--schema", choices=["request", "result"])
    if catalog:
        group.add_argument("--catalog", action="store_true")
    parser.add_argument("-o", "--out", type=Path)

    def run(args, parser):
        try:
            check_outputs(inputs=[p for p in (args.task, args.core) if p], out=args.out, html=None)
            if args.schema:
                result = schema_for(args.schema)
            elif getattr(args, "catalog", False):
                result = catalog()
            else:
                result = solve(decode(args.task.read_bytes()), base_dir=args.task.parent)
            emit(result, args.out)
            return 3 if result.get("status") == "abstain" else 0
        except (ValueError, ArithmeticError, OSError, RuntimeError, RecursionError) as exc:
            print(f"{parser.prog}: {str(exc)[:1500]}", file=sys.stderr)
            return 2

    return run_cli(parser, argv, run)
