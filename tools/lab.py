"""Prepare and check whole-specimen four-wire records for the supplied C0 and D0 boards."""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
from hashlib import sha256
from pathlib import Path

from pcbphys.blind import compare, freeze
from pcbphys.contract import decode, verify_result
from pcbphys.evaluate import _code_hash
from pcbphys.geometry import prepare
from pcbphys.limits import EnclosedNetwork
from pcbphys.schema import load_job

ROOT = Path(__file__).resolve().parents[1]
FOLDERS = {"C0": "return_coupon", "D0": "coupon"}
FORCE = {"power": ("POWER", "STAR"), "analog": ("ANALOG", "STAR"), "opposed": ("POWER", "ANALOG")}
TESTS = {
    "C0": {p + "-" + s: (p, s, "return_" + p) for p in FORCE for s in ("remote", "local")},
    "D0": {p: (p, p, "four_wire") for p in ("CAL", "A", "B")},
}
PADS = {
    "C0": {
        name: f"TP{i}.1"
        for i, name in enumerate(("STAR", "POWER", "ANALOG", "REMOTE", "ADC", "LOCAL"), 1)
    },
    "D0": {
        p + "_" + end: f"TP{4 * i + j}.1"
        for i, p in enumerate(("CAL", "A", "B"))
        for j, end in enumerate(("F+", "S+", "S-", "F-"), 1)
    },
}


def _bytes(record):
    return (
        json.dumps(record, indent=2, ensure_ascii=False, sort_keys=True, allow_nan=False) + "\n"
    ).encode()


def _hash(path):
    return sha256(path.read_bytes()).hexdigest()


def _input(family, stem):
    """Reject stale inputs, invalid reports or wiring incompatible with the supplied diagrams."""
    folder = ROOT / "examples" / FOLDERS[family]
    source = folder / (stem + ".json")
    job = load_job(source)
    report = decode((ROOT / "artifacts" / source.name).read_bytes())
    verify_result(report)
    expected = {**prepare(job, folder).hashes, "code_sha256": _code_hash()}
    if any(report["provenance"].get(k) != value for k, value in expected.items()):
        raise ValueError(f"Recompute stale report for {stem}")
    bound_name = stem + "_adaptive.json" if family == "C0" else source.name
    enclosure = decode((ROOT / "artifacts/bounds" / bound_name).read_bytes())
    model = EnclosedNetwork.from_report(enclosure)
    if (
        enclosure["result_sha256"] != report["result_sha256"]
        or enclosure["provenance"] != report["provenance"]
    ):
        raise ValueError(f"Stale enclosure for {stem}")
    endpoints = {p.id: p.pad for p in (*job.contacts, *job.probes)}
    pads = PADS[family]
    if family == "C0":
        used = (*FORCE[stem.removeprefix("return_")], "ADC", "REMOTE", "LOCAL")
        pads = {name: pads[name] for name in used}
    if endpoints != pads:
        raise ValueError(f"Check diagram against pads for {stem}")
    return report, enclosure, model


def _check_wiring(family, port, sense, fixed):
    wanted = (
        (*FORCE[port], "ADC", sense.upper())
        if family == "C0"
        else tuple(port + "_" + x for x in ("F+", "F-", "S+", "S-"))
    )
    if tuple(fixed[k] for k in ("force_pos", "force_neg", "sense_pos", "sense_neg")) != wanted:
        raise ValueError(f"Incompatible terminal directions for {port} / {sense}")


def _unit_interval(model, port, sense):
    response = model.batch([[float(p == port) for p in model.ports]])
    k = model.columns.index(("observation", sense))
    return (response.voltage_interval_v[0, k] * 1e6).tolist()


def make_packet(family, output, *, batch_id=None, specimen_id=None, role="dry_run"):
    """One physical specimen per packet. Only the operator subdirectory may be handed over."""
    if family not in TESTS or role not in ("dry_run", "blind"):
        raise ValueError("Choose C0 or D0, role dry_run or blind")
    if role == "dry_run":
        batch_id, specimen_id = batch_id or "demo", specimen_id or "demo01"
    for v in (batch_id, specimen_id):
        if (
            not isinstance(v, str)
            or not v
            or v != v.strip()
            or v[0] in "=+-@"
            or not v.isprintable()
            or (role == "blind" and v.casefold() in {"demo", "demo01", "dry_run"})
        ):
            raise ValueError("Check batch and specimen identifiers. Use real IDs for a blind run")
    output = Path(output)
    if output.exists():
        raise FileExistsError(output)
    sources = sorted({s for _, _, s in TESTS[family].values()})
    if family == "D0":
        sources.append("four_wire_shell")
    inputs = {s: _input(family, s) for s in sources}
    folder = ROOT / "examples" / FOLDERS[family]
    private, operator = output / "private", output / "operator"
    ledger = {
        "format": "pcbphys.lab/1",
        "board_family": family,
        "batch_id": batch_id,
        "specimen_id": specimen_id,
        "role": role,
        "tasks": {},
        "source_files": {},
        "instructions": {k: _hash(folder / k) for k in ("wiring.md", "top.png")},
    }
    output.mkdir(parents=True, exist_ok=False)
    private.mkdir()
    for stem, (report, enclosure, _) in inputs.items():
        for label, data in ((stem, report), (stem + "_bounds", enclosure)):
            path = private / (label + ".json")
            path.write_bytes(_bytes(data))
            ledger["source_files"][path.name] = _hash(path)
    for key, (port, sense, stem) in TESTS[family].items():
        report, enclosure, model = inputs[stem]
        task_role = "calibration" if role == "blind" and key == "CAL" else role
        result = freeze(
            report,
            private / key,
            port=port,
            observation=sense,
            board_family=family,
            batch_id=batch_id,
            specimen_id=specimen_id,
            variant=sense,
            task_id=port,
            role=task_role,
            enclosure=enclosure if family == "C0" else None,
        )
        frozen = decode((private / key / "prediction.json").read_bytes())
        _check_wiring(family, port, sense, frozen["fixed"])
        task = {
            "role": task_role,
            "prediction_sha256": result["prediction_sha256"],
            "estimator": frozen.get("estimator", "original_h"),
            "model_interval_uOhm": _unit_interval(model, port, sense),
            "source": stem,
        }
        if key == "B":
            other, _, shell = inputs["four_wire_shell"]
            if other["provenance"]["geometry_sha256"] != report["provenance"]["geometry_sha256"] or any(
                other[k] != report[k] for k in ("ports", "observations")
            ):
                raise ValueError("Different D0 terminals or board")
            row = [o["id"] for o in other["observations"]].index(sense)
            task["shell_alternative"] = {
                "prediction_uOhm": other["h_ohm"][row][shell.ports.index(port)] * 1e6,
                "model_interval_uOhm": _unit_interval(shell, port, sense),
            }
        ledger["tasks"][key] = task
    index = private / "ledger.json"
    index.write_bytes(_bytes(ledger))
    operator.mkdir()
    for name in ledger["instructions"]:
        shutil.copyfile(folder / name, operator / name)
    for key in TESTS[family]:
        shutil.copyfile(private / key / "measurements.csv", operator / (key + ".csv"))
    return {
        "role": role,
        "directory": str(output),
        "tasks": len(ledger["tasks"]),
        "ledger_sha256": _hash(index),
    }


def compare_packet(output, readings, ledger_sha256):
    """Open a complete returned set against the independently recorded digest."""
    private, readings = Path(output) / "private", Path(readings)
    content = (private / "ledger.json").read_bytes()
    if sha256(content).hexdigest() != ledger_sha256:
        raise ValueError("The recorded ledger_sha256 does not match")
    ledger = decode(content)
    family = ledger["board_family"]
    if (
        ledger["format"] != "pcbphys.lab/1"
        or family not in TESTS
        or set(ledger["tasks"]) != set(TESTS[family])
    ):
        raise ValueError("Inconsistent task set")
    if {p.name for p in readings.glob("*.csv")} != {k + ".csv" for k in TESTS[family]}:
        raise ValueError("Expected one CSV per task, with the original filenames")
    for name, digest in ledger["source_files"].items():
        if _hash(private / name) != digest:
            raise ValueError(f"Frozen source changed: {name}")
    results = {}
    for key, (port, sense, stem) in TESTS[family].items():
        task = ledger["tasks"][key]
        value = compare(private / key / "prediction.json", readings / (key + ".csv"))
        _check_wiring(family, port, sense, value["fixed"])
        if (
            value["prediction_sha256"] != task["prediction_sha256"]
            or task["source"] != stem
            or value["fixed"]["role"] != task["role"]
            or any(value["fixed"][k] != ledger[k] for k in ("board_family", "batch_id", "specimen_id"))
        ):
            raise ValueError(f"Identity mismatch for {key}")
        if value.get("estimator", "original_h") != task["estimator"] or (
            "model_interval_uOhm" in value
            and value["model_interval_uOhm"] != task["model_interval_uOhm"]
        ):
            raise ValueError(f"Estimator mismatch for {key}")
        value["model_interval_uOhm"] = task["model_interval_uOhm"]
        if key == "B":
            alt = task["shell_alternative"]
            value["shell_alternative"] = alt
            for row in value["rows"]:
                diff = row["measured_uOhm"] - alt["prediction_uOhm"]
                if not math.isfinite(diff):
                    raise ValueError("Nonfinite alternative model residual")
                row["measured_minus_shell_uOhm"] = diff
        results[key] = value
    return {
        "format": "pcbphys.lab.comparison/1",
        "ledger_sha256": ledger_sha256,
        "board_family": family,
        "role": ledger["role"],
        "specimen_count": 1,
        "reading_count": sum(t["reading_count"] for t in results.values()),
        "tasks": results,
        "assessment": "not_assessed",
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    make = sub.add_parser("prepare")
    make.add_argument("family", choices=TESTS)
    make.add_argument("output", type=Path)
    make.add_argument("--role", choices=("blind", "dry_run"), default="dry_run")
    make.add_argument("--batch-id")
    make.add_argument("--specimen-id")
    check = sub.add_parser("compare")
    check.add_argument("output", type=Path)
    check.add_argument("readings", type=Path)
    check.add_argument("--ledger-sha256", required=True)
    check.add_argument("-o", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "prepare":
            print(
                json.dumps(
                    make_packet(
                        args.family,
                        args.output,
                        role=args.role,
                        batch_id=args.batch_id,
                        specimen_id=args.specimen_id,
                    ),
                    indent=2,
                )
            )
        else:
            raw = _bytes(compare_packet(args.output, args.readings, args.ledger_sha256))
            with args.o.open("xb") as stream:
                stream.write(raw)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
