"""Resident load comparisons. Geometry paths are accepted only at startup."""

from __future__ import annotations

import json
from typing import Annotated, Literal

from pydantic import Field, TypeAdapter

from ..contract import decode
from ..schema import Name, Spec
from .report import Abstained, Accepted, Decided, Dominated, Unresolved
from .schema import LoadCase

MAX_LINE = 65536


class Request(Spec):
    id: Name
    conditions: LoadCase


class Success(Spec):
    id: Name
    status: Literal["ok"]
    result: Accepted | Decided | Dominated
    error: None


class Refusal(Spec):
    id: Name
    status: Literal["abstain"]
    result: Abstained | Unresolved
    error: None


class Invalid(Spec):
    id: Name | None
    status: Literal["invalid"]
    result: None
    error: Literal["line_too_long", "invalid_request", "processing_error"]


RESPONSE = TypeAdapter(Annotated[Success | Refusal | Invalid, Field(discriminator="status")])
ID = TypeAdapter(Name)


def _invalid(identifier, code):
    return {"id": identifier, "status": "invalid", "result": None, "error": code}


def request(line, base, candidate=None):
    identifier = None
    try:
        data = decode(line.decode("utf8"))
        if isinstance(data, dict) and "id" in data:
            identifier = ID.validate_python(data["id"], strict=True)
        req = Request.model_validate(data)
    except (ValueError, TypeError, RecursionError, OverflowError):
        return _invalid(identifier, "invalid_request")
    try:
        out = (
            base.evaluate(req.conditions)
            if candidate is None
            else base.compare(candidate, req.conditions)
        )
        return {"id": req.id, "status": out["status"], "result": out, "error": None}
    except (ArithmeticError, ValueError, TypeError, RuntimeError, KeyError, IndexError):
        return _invalid(identifier, "processing_error")


def run(source, output, base, candidate=None):
    """Bound the reader and drain a rejected long row before the next request."""
    counts = {"ok": 0, "abstain": 0, "invalid": 0}
    while line := source.readline(MAX_LINE + 1):
        if len(line) > MAX_LINE:
            while line and not line.endswith(b"\n"):
                line = source.readline(MAX_LINE + 1)
            r = _invalid(None, "line_too_long")
        else:
            r = request(line, base, candidate)
        try:
            payload = json.dumps(r, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()
        except (TypeError, ValueError, RecursionError, OverflowError):
            r = _invalid(None, "processing_error")
            payload = json.dumps(r, separators=(",", ":")).encode()
        output.write(payload + b"\n")
        output.flush()
        counts[r["status"]] += 1
    return {**counts, "total": sum(counts.values())}
