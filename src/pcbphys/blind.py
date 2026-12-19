"""Freeze one signed DC transfer prediction and compare current-reversal readings.

The default workflow uses only the Python standard library. An optional
paired energy enclosure uses the numerical package to freeze its midpoint.
F and S polarities are locked to the solved report. Repeats never increase
the specimen count.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import re
from datetime import UTC, datetime
from hashlib import sha256
from pathlib import Path

from .contract import decode, verify_result

_META = ("board_family", "batch_id", "specimen_id", "variant", "task_id", "role")
_HASHES = ("geometry_sha256", "protocol_sha256")
_ENDS = ("force_pos", "force_neg", "sense_pos", "sense_neg")
_FIXED = (*_META, *_HASHES, "prediction_sha256", *_ENDS)
_NUMBERS = (
    "current_plus_A",
    "current_minus_A",
    "voltage_plus_uV",
    "voltage_minus_uV",
    "voltage_plus_repeat_uV",
    "copper_temp_start_C",
    "copper_temp_end_C",
    "ambient_C",
)
_TRACE = ("instrument_id", "calibration_id", "recontact_id", "repeat_id", "measurement_time_iso8601")
_COLUMNS = (*_FIXED, *_NUMBERS, *_TRACE, "notes")
_EXTRA = ("current_plus_repeat_A", "measurement_uncertainty_uOhm")


def _text(value: object, key: str) -> str:
    if not isinstance(value, str) or not value or value != value.strip():
        raise ValueError(f"{key} requires nonempty text without surrounding whitespace")
    return value


def _number(value: object, key: str) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"{key} requires a number") from None
    if isinstance(value, bool) or not math.isfinite(result):
        raise ValueError(f"{key} requires a finite number")
    return result


def _digest(value: object, key: str) -> str:
    if not re.fullmatch(r"[0-9a-fA-F]{64}", _text(value, key)):
        raise ValueError(f"Invalid {key}")
    return value


def _json_bytes(data: dict) -> bytes:
    return (
        json.dumps(data, sort_keys=True, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    ).encode()


def _select(entries: list, requested: str, label: str) -> tuple[int, dict]:
    if not isinstance(entries, list) or not all(isinstance(entry, dict) for entry in entries):
        raise ValueError(f"Invalid {label} list")
    names = [_text(entry.get("id"), label) for entry in entries]
    if len(names) != len(set(names)) or requested not in names:
        raise ValueError(f"Unknown or ambiguous {label} {requested!r}")
    index = names.index(requested)
    entry = entries[index]
    if _text(entry.get("positive"), label) == _text(entry.get("negative"), label):
        raise ValueError(f"{label} endpoints must be distinct")
    return index, entry


def freeze(
    report: dict,
    output_dir: str | Path,
    *,
    port: str,
    observation: str,
    board_family: str,
    batch_id: str,
    specimen_id: str,
    variant: str,
    task_id: str,
    role: str = "blind",
    enclosure: dict | None = None,
) -> dict:
    """Create a new directory with a private manifest and a blank measurement sheet."""
    verify_result(report)
    provenance = report.get("provenance")
    if not isinstance(provenance, dict) or not provenance:
        raise ValueError("Missing report provenance")
    col, force = _select(report.get("ports"), port, "port")
    row, sense = _select(report.get("observations"), observation, "observation")
    h = report.get("h_ohm")
    if (
        not isinstance(h, list)
        or len(h) != len(report["observations"])
        or any(not isinstance(r, list) or len(r) != len(report["ports"]) for r in h)
    ):
        raise ValueError("h_ohm must be indexed by observation, then port")
    transfer = _number(h[row][col], "h_ohm")
    _number(transfer * 1e6, "prediction_uOhm")
    estimator = {}
    if enclosure is not None:
        from .limits import EnclosedNetwork

        network = EnclosedNetwork.from_report(enclosure)
        if (
            enclosure["result_sha256"] != report["result_sha256"]
            or enclosure["provenance"] != provenance
        ):
            raise ValueError("Enclosure and nominal report are not paired")
        if ("observation", observation) not in network.columns or port not in network.ports:
            raise ValueError("Enclosure omits the requested drive or observation")
        k = network.columns.index(("observation", observation))
        drive = [[float(p == port) for p in network.ports]]
        reading = network.batch(drive)
        lo, hi = reading.voltage_interval_v[0, k].tolist()
        estimator = {
            "estimator": "energy_interval_midpoint",
            "enclosure_sha256": network.enclosure_sha256,
            "method": enclosure["method"],
            "model_interval_ohm": [lo, hi],
            "width_within_tolerance": bool(reading.voltage_width_within_tolerance[0, k]),
            "original_h_ohm": transfer,
        }
        transfer = _number(lo * 0.5 + hi * 0.5, "interval midpoint")
        _number(transfer * 1e6, "prediction_uOhm")
    metadata = (board_family, batch_id, specimen_id, variant, task_id, role)
    fixed = {k: _text(v, k) for k, v in zip(_META, metadata, strict=True)}
    fixed.update({k: _digest(provenance.get(k), k) for k in _HASHES})
    fixed.update(
        force_pos=force["positive"],
        force_neg=force["negative"],
        sense_pos=sense["positive"],
        sense_neg=sense["negative"],
    )
    manifest = {
        "format": "pcbphys.dc.prediction/1",
        "frozen_at_utc": datetime.now(UTC).isoformat(),
        "version": _text(provenance.get("version"), "version"),
        "input_sha256": _digest(provenance.get("input_sha256"), "input_sha256"),
        "report_sha256": sha256(_json_bytes(report)).hexdigest(),
        "fixed": fixed,
        "port_id": port,
        "observation_id": observation,
        "transfer_ohm": transfer,
        **estimator,
    }
    content = _json_bytes(manifest)
    digest = sha256(content).hexdigest()
    directory = Path(output_dir)
    directory.mkdir(parents=True, exist_ok=False)
    with (directory / "prediction.json").open("xb") as stream:
        stream.write(content)
    with (directory / "measurements.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=(*_COLUMNS, *_EXTRA))
        writer.writeheader()
        writer.writerow({**fixed, "prediction_sha256": digest})
    return {"directory": str(directory), "prediction_sha256": digest}


def _reading(row: dict, prediction: float) -> dict:
    trace = {key: _text(row[key], key) for key in _TRACE}
    timestamp = trace["measurement_time_iso8601"]
    try:
        if len(timestamp) <= 10:
            raise ValueError
        datetime.fromisoformat(timestamp)
    except ValueError:
        raise ValueError("Invalid measurement_time_iso8601, include date and time") from None

    optional = ("voltage_plus_repeat_uV", *_EXTRA)
    missing = [key for key in optional if not row.get(key)]
    data = {key: _number(row[key], key) for key in (*_NUMBERS, *_EXTRA) if key not in missing}
    ip, im = data["current_plus_A"], data["current_minus_A"]
    if not ip > 0 > im:
        raise ValueError("Require current_plus_A > 0 and current_minus_A < 0")
    vp, vm = data["voltage_plus_uV"], data["voltage_minus_uV"]
    measured = _number((vp - vm) / _number(ip - im, "current difference"), "measured_uOhm")
    drift = corrected = None
    if "voltage_plus_repeat_uV" in data:
        drift = _number(data["voltage_plus_repeat_uV"] - vp, "drift_uV")
    if "current_plus_repeat_A" in data:
        repeat = data["current_plus_repeat_A"]
        if repeat <= 0 or drift is None:
            raise ValueError("Positive current_plus_repeat_A requires voltage_plus_repeat_uV")
        corrected = _number(drift - measured * (repeat - ip), "corrected_drift_uV")
    if data.get("measurement_uncertainty_uOhm", 0) < 0:
        raise ValueError("measurement_uncertainty_uOhm cannot be negative")
    return {
        **trace,
        "measured_uOhm": measured,
        "measured_minus_predicted_uOhm": _number(measured - prediction, "difference"),
        "drift_uV": drift,
        "corrected_drift_uV": corrected,
        "copper_temp_change_C": _number(data["copper_temp_end_C"] - data["copper_temp_start_C"], "dT"),
        "measurement_uncertainty_uOhm": data.get("measurement_uncertainty_uOhm"),
        "missing_optional": missing,
    }


def compare(prediction_path: str | Path, measurements_path: str | Path) -> dict:
    """Verify the frozen identity of every row and report signed differences."""
    content = Path(prediction_path).read_bytes()
    manifest = decode(content)
    if not isinstance(manifest, dict) or manifest.get("format") != "pcbphys.dc.prediction/1":
        raise ValueError("Invalid prediction manifest")
    fixed = manifest.get("fixed")
    if not isinstance(fixed, dict) or set(fixed) != {*_META, *_HASHES, *_ENDS}:
        raise ValueError("Invalid fixed metadata")
    for key in (*_META, *_ENDS):
        _text(fixed[key], key)
    for key in _HASHES:
        _digest(fixed[key], key)
    if fixed["force_pos"] == fixed["force_neg"] or fixed["sense_pos"] == fixed["sense_neg"]:
        raise ValueError("Frozen port and observation each require distinct endpoints")
    digest = sha256(content).hexdigest()
    expected = {**fixed, "prediction_sha256": digest}
    prediction = _number(_number(manifest.get("transfer_ohm"), "transfer_ohm") * 1e6, "prediction_uOhm")
    estimator = {}
    if "estimator" in manifest:
        bounds = manifest.get("model_interval_ohm")
        if (
            manifest["estimator"] != "energy_interval_midpoint"
            or not isinstance(bounds, list)
            or len(bounds) != 2
            or type(manifest.get("width_within_tolerance")) is not bool
        ):
            raise ValueError("Invalid frozen interval estimator")
        lo, hi = (_number(x, "model_interval_ohm") for x in bounds)
        if lo > hi or lo * 0.5 + hi * 0.5 != manifest["transfer_ohm"]:
            raise ValueError("Invalid frozen interval midpoint")
        estimator = {
            "estimator": manifest["estimator"],
            "enclosure_sha256": _digest(manifest.get("enclosure_sha256"), "enclosure_sha256"),
            "method": _text(manifest.get("method"), "method"),
            "model_interval_uOhm": [_number(x * 1e6, "interval_uOhm") for x in (lo, hi)],
            "width_within_tolerance": manifest["width_within_tolerance"],
            "original_h_uOhm": _number(
                _number(manifest.get("original_h_ohm"), "original_h_ohm") * 1e6, "original_h_uOhm"
            ),
        }
    raw = Path(measurements_path).read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    headers = reader.fieldnames or []
    if len(headers) != len(set(headers)) or not set(_COLUMNS).issubset(headers):
        raise ValueError("Missing or duplicate measurement columns")
    rows, seen = [], set()
    for row in reader:
        try:
            if None in row or None in row.values():
                raise ValueError("Wrong number of CSV fields")
            for key, value in expected.items():
                if row[key] != value:
                    raise ValueError(f"{key} does not match the frozen prediction")
            reading = _reading(row, prediction)
            identity = (reading["recontact_id"], reading["repeat_id"])
            if identity in seen:
                raise ValueError("Duplicate recontact_id and repeat_id")
            seen.add(identity)
            rows.append(reading)
        except ValueError as exc:
            raise ValueError(f"CSV line {reader.line_num}: {exc}") from exc
    if not rows:
        raise ValueError("No measurement rows")
    return {
        "format": "pcbphys.dc.comparison/1",
        "prediction_sha256": digest,
        "measurements_sha256": sha256(raw).hexdigest(),
        "fixed": fixed,
        "port_id": _text(manifest.get("port_id"), "port_id"),
        "observation_id": _text(manifest.get("observation_id"), "observation_id"),
        "prediction_uOhm": prediction,
        **estimator,
        "specimen_count": 1,
        "reading_count": len(rows),
        "assessment": "not_assessed",
        "rows": rows,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m pcbphys.blind", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    freeze_cmd = sub.add_parser("freeze", help="write prediction.json and measurements.csv")
    freeze_cmd.add_argument("report", type=Path)
    freeze_cmd.add_argument("output_dir", type=Path, help="new directory, must not exist")
    for field in ("port", "observation", *_META[:-1]):
        freeze_cmd.add_argument("--" + field.replace("_", "-"), required=True)
    freeze_cmd.add_argument("--role", default="blind")
    freeze_cmd.add_argument("--enclosure", type=Path, help="Freeze this paired energy interval midpoint")
    compare_cmd = sub.add_parser("compare", help="compare signed current-reversal readings")
    compare_cmd.add_argument("prediction", type=Path)
    compare_cmd.add_argument("measurements", type=Path)
    compare_cmd.add_argument("--output", type=Path, help="new JSON file, otherwise print to stdout")
    args = vars(parser.parse_args(argv))
    try:
        if args.pop("command") == "freeze":
            report = decode(args.pop("report").read_bytes())
            if args["enclosure"] is not None:
                args["enclosure"] = decode(args["enclosure"].read_bytes())
            result = freeze(report, **args)
        else:
            result = compare(args["prediction"], args["measurements"])
            if args["output"]:
                with args["output"].open("xb") as stream:
                    stream.write(_json_bytes(result))
                return 0
        print(json.dumps(result, indent=2, allow_nan=False))
    except (
        OSError,
        ValueError,
        ArithmeticError,
        KeyError,
        TypeError,
        IndexError,
        AttributeError,
        csv.Error,
    ) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
