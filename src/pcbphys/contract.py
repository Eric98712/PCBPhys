"""Canonical hashes and strict JSON decoding shared by CLI and blind measurement tools."""

from __future__ import annotations

import json
from hashlib import sha256


def digest(data: object) -> str:
    payload = json.dumps(
        data, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False
    )
    return sha256(payload.encode("utf-8")).hexdigest()


def _pairs(items: list[tuple[str, object]]) -> dict:
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"Duplicate JSON key {key!r}")
        result[key] = value
    return result


def _nonfinite(value: str):
    raise ValueError(f"Non-finite JSON value {value}")


def decode(content: bytes | str):
    return json.loads(content, object_pairs_hook=_pairs, parse_constant=_nonfinite)


def verify_result(report: dict) -> None:
    if not isinstance(report, dict) or report.get("format") != "pcbphys.dc.result/1":
        raise ValueError("Expected pcbphys.dc.result/1")
    if (
        report.get("status") != "ok"
        or not isinstance(report.get("quality"), dict)
        or report["quality"].get("passed") is not True
    ):
        raise ValueError("A numerically accepted PCBPhys report is required")
    body = {k: v for k, v in report.items() if k != "result_sha256"}
    if digest(body) != report.get("result_sha256"):
        raise ValueError("Missing or mismatched result_sha256. Recompute from the input job")
