"""Compare passive DC driving power under the same signed current protocol."""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

from .contract import decode, digest
from .evaluate import Network


def _number(value: object) -> float:
    if type(value) not in (int, float):
        raise ValueError("Expected a finite real number")
    try:
        number = float(value)
    except OverflowError as exc:
        raise ValueError("Number outside floating point range") from exc
    if not math.isfinite(number):
        raise ValueError("Expected a finite real number")
    return number


def _case(report: dict, case_id: str) -> dict:
    """Check the saved row against its protocol, including implicit unit drives."""
    rows = report.get("cases")
    if not isinstance(rows, list) or not all(isinstance(r, dict) and r.get("id") for r in rows):
        raise ValueError("Invalid case list")
    by_id = {row["id"]: row for row in rows}
    if len(by_id) != len(rows) or case_id not in by_id:
        raise ValueError(f"Duplicate or missing case {case_id!r}")
    row = by_id[case_id]
    ports = [p["id"] for p in report["ports"]]
    declared = report["specification"]["cases"]
    if declared:
        matches = [r for r in declared if r["id"] == case_id]
        if len(matches) != 1:
            raise ValueError("Case not uniquely specified by the protocol")
        drive = matches[0]["currents_a"]
    else:
        drive = {case_id: 1.0}
    saved = row["currents_a"]
    if (
        not isinstance(saved, dict)
        or not isinstance(drive, dict)
        or not drive
        or not drive.keys() <= set(ports)
        or set(saved) != set(ports)
        or any(_number(saved[p]) != _number(drive.get(p, 0.0)) for p in ports)
    ):
        raise ValueError("Case current vector does not match protocol")
    return row


def _inspect(report: dict, case_id: str) -> tuple[dict, str | None]:
    if (
        not isinstance(report, dict)
        or report.get("format") != "pcbphys.dc.result/1"
        or report.get("scope") != "isothermal_ohmic_dc"
    ):
        raise ValueError("Expected a PCBPhys isothermal DC report")
    if report.get("result_sha256") != digest({k: v for k, v in report.items() if k != "result_sha256"}):
        raise ValueError("Invalid result_sha256")
    prov = report["provenance"]
    for key in ("geometry_sha256", "protocol_sha256", "code_sha256", "input_sha256"):
        if not isinstance(prov.get(key), str) or not re.fullmatch("[0-9a-f]{64}", prov[key]):
            raise ValueError(f"Invalid {key}")
    payload = {
        **report["specification"],
        "ports": report["ports"],
        "observations": report["observations"],
    }
    if digest(payload) != prov["protocol_sha256"]:
        raise ValueError("Protocol contents do not match protocol_sha256")
    row = _case(report, case_id)
    quality = report["quality"]
    if report["status"] == "abstain" and quality["passed"] is False:
        return row, "solver_abstained"
    network = Network.from_report(report)
    if network.power_bounds is None:
        return row, "power_bounds_unavailable"
    bounds = quality["variational_bounds"]
    if (
        bounds.get("passed") is not True
        or bounds.get("method") != "potential_stream_p1"
        or bounds.get("scope") != "terminal_power_and_z_only"
        or row["mesh_check"]["passed"] is not True
        or quality["reasons"]
    ):
        raise ValueError("Inconsistent or unsupported numerical checks")
    if (
        payload["vias"]
        or payload["resistors"]
        or not all(c["mode"] in {"ideal", "uniform"} and c["edge_mm"] for c in payload["contacts"])
    ):
        raise ValueError("Unsupported model for potential/stream power comparison")
    interval = row["power_interval_w"]
    if not isinstance(interval, list) or len(interval) != 2:
        raise ValueError("Expected a power interval")
    lo, hi = map(_number, interval)
    if hi < lo or hi < 0:
        raise ValueError("Invalid power interval")
    # Re-evaluate both quadratic forms. A round-trip through JSON must not
    # change the input vector or substitute a nominal power for the envelope.
    amps = np.array([_number(row["currents_a"][p]) for p in network.ports])
    response = network.batch(amps[None, :])
    if not response.accepted[0]:
        return row, "current_vector_unresolved"
    for a, b in zip((lo, hi), response.power_interval_w[0]):
        if not math.isclose(a, b, rel_tol=1e-10, abs_tol=0.0):
            raise ValueError("Power interval disagrees with terminal power matrices")
    power = _number(row["input_power_w"])
    if not math.isclose(power, response.power_w[0], rel_tol=1e-10, abs_tol=0.0):
        raise ValueError("Power disagrees with Z matrix and current vector")
    # Use a non-cancelling scale, as for the solver's unit-drive Gram check.
    scale = float(np.abs(amps) @ np.sqrt(np.diag(network.z_ohm))) ** 2
    dissipated = _number(row["dissipated_w"])
    if abs(power - dissipated) > 1e-7 * scale:
        raise ValueError("Power disagrees with integrated dissipation")
    if not lo <= power <= hi:
        return row, "power_outside_interval"
    return row, None


def compare_power(left: dict, right: dict, *, case_id: str, margin_w: float) -> dict:
    """Compare one case in watts. Non-comparable reports cannot win a ranking."""
    margin = _number(margin_w)
    if margin < 0 or not isinstance(case_id, str) or not case_id.strip():
        raise ValueError("Specify a case id and nonnegative margin in W")
    try:
        a, why_a = _inspect(left, case_id)
        b, why_b = _inspect(right, case_id)
    except (KeyError, IndexError, AttributeError, TypeError, OverflowError) as exc:
        raise ValueError(f"Malformed comparison input: {exc}") from exc
    reasons = [f"{side}_{reason}" for side, reason in (("left", why_a), ("right", why_b)) if reason]
    for key in ("protocol_sha256", "code_sha256"):
        if left["provenance"][key] != right["provenance"][key]:
            reasons.append(f"{key}_mismatch")
    result = {
        "format": "pcbphys.dc.power-comparison/1",
        "scope": "isothermal_sheet_model_only",
        "case_id": case_id,
        "margin_w": margin,
        "left_result_sha256": left["result_sha256"],
        "right_result_sha256": right["result_sha256"],
        "protocol_sha256": None,
        "code_sha256": None,
        "currents_a": None,
        "left_power_interval_w": None,
        "right_power_interval_w": None,
        "difference_interval_w": None,
        "decision": "abstain",
        "status": "abstain",
        "reasons": reasons,
    }
    if reasons:
        return result
    x, y = a["power_interval_w"], b["power_interval_w"]
    low, high = _number(x[0] - y[1]), _number(x[1] - y[0])
    result.update(
        protocol_sha256=left["provenance"]["protocol_sha256"],
        code_sha256=left["provenance"]["code_sha256"],
        currents_a=dict(a["currents_a"]),
        left_power_interval_w=list(x),
        right_power_interval_w=list(y),
        difference_interval_w=[low, high],
    )
    if high < -margin:
        decision = "left_lower"
    elif low > margin:
        decision = "right_lower"
    elif low >= -margin and high <= margin:
        decision = "equivalent"
    else:
        reasons.append("difference_not_resolved")
        return result
    result.update(status="ok", decision=decision)
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, prog="python -m pcbphys.compare")
    parser.add_argument("left", type=Path)
    parser.add_argument("right", type=Path)
    parser.add_argument("--case", required=True, dest="case_id")
    parser.add_argument("--margin-w", required=True, type=float)
    args = parser.parse_args(argv)
    try:
        result = compare_power(
            decode(args.left.read_bytes()),
            decode(args.right.read_bytes()),
            case_id=args.case_id,
            margin_w=args.margin_w,
        )
    except (ValueError, ArithmeticError, OSError) as exc:
        print(json.dumps({"status": "invalid", "detail": str(exc)}), file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0 if result["status"] == "ok" else 3


if __name__ == "__main__":
    raise SystemExit(main())
