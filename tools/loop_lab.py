"""Prepare and verify a sealed, paired loop experiment. This does not operate a VNA."""

from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
from contextlib import contextmanager
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace
from typing import Annotated, Literal, Self

import numpy as np
from pydantic import Field, model_validator

from pcbphys.contract import decode, digest
from pcbphys.loops.evaluate import loop_code_hash
from pcbphys.loops.observe import Observation, Tolerance, _fit, _prediction, observe, read_s2p
from pcbphys.loops.schema import Frequency
from pcbphys.schema import Name, Spec

Identifier = Annotated[str, Field(pattern=r"^[a-zA-Z0-9][a-zA-Z0-9_-]{0,47}$")]


class Trial(Spec):
    format: Literal["pcbphys.loop.trial/1"]
    trial_id: Identifier
    provenance: Literal["measured", "numerical"]
    source: Name
    reference_planes: Name
    calibration: Name
    left_specimen: Identifier
    right_specimen: Identifier
    repeats: int = Field(ge=1, le=50)
    blank_specimen: Identifier | None = None
    blank_repeats: int = Field(default=0, ge=0, le=50)
    min_hz: Frequency
    max_hz: Frequency
    points: int = Field(ge=9, le=100001)
    extraction_tolerance_nh: Tolerance
    agreement_tolerance_nh: Tolerance

    @model_validator(mode="after")
    def design(self) -> Self:
        if (self.blank_specimen is None) != (self.blank_repeats == 0):
            raise ValueError("Specify a blank specimen exactly when requesting blank pairs")
        if self.left_specimen.casefold() == self.right_specimen.casefold():
            raise ValueError("Use distinct target specimen labels")
        if self.max_hz <= self.min_hz:
            raise ValueError("Require a positive frequency span")
        _, why = _fit(self.grid(), np.zeros(self.points))
        if why:
            raise ValueError("Insufficient lower band for a stable comparison")
        return self

    def grid(self):
        return np.linspace(self.min_hz, self.max_hz, self.points)


def _bytes(data):
    return (
        json.dumps(data, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + "\n"
    ).encode()


def _hash(content):
    return sha256(content).hexdigest()


@contextmanager
def _staging(target):
    target = Path(target)
    if os.path.lexists(target):
        raise ValueError("Use a new, unused experiment or result directory")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as folder:
        work = Path(folder) / "stage"
        work.mkdir()
        yield work
        if os.path.lexists(target):
            raise ValueError("Output appeared during evaluation. No files were replaced")
        work.rename(target)


def _protocol(prediction, trial):
    if prediction.get("provenance", {}).get("code_sha256") != loop_code_hash():
        raise ValueError("Use the solver version associated with the original prediction")
    check = SimpleNamespace(prediction_sha256=prediction["result_sha256"], max_hz=trial.max_hz)
    _, resistance, size = _prediction(prediction, check)
    if size > 0.05:
        raise ValueError("Highest planned frequency exceeds the declared electrical size")
    for side in ("left", "right"):
        info = prediction[side + "_geometry"]
        if prediction["inputs"][side]["geometry"]["kind"].endswith("_board"):
            identity = info.get("board_sha256")
            if (
                not isinstance(identity, str)
                or len(identity) != 64
                or any(c not in "0123456789abcdef" for c in identity)
            ):
                raise ValueError("Missing board identity")
    return resistance


def _schedule(trial, prediction, resistance):
    ticket = digest([trial.model_dump(), prediction["result_sha256"]])[:12]
    records = []
    for i in range(max(trial.repeats, trial.blank_repeats)):
        targets = []
        if i < trial.repeats:
            targets.append(("P", trial.left_specimen, trial.right_specimen))
        if i < trial.blank_repeats:
            targets.append(("Z", trial.blank_specimen, trial.blank_specimen))
        for label, first, second in targets:
            key = f"{label}{i + 1:02d}"
            order = [("A", first), ("B", second)]
            if i % 2:
                order.reverse()
            for channel, tag in order:
                records.append(
                    {
                        "order": len(records) + 1,
                        "pair": key,
                        "side": channel,
                        "specimen": tag,
                        "file": f"{ticket}-{key}-{channel}.s2p",
                    }
                )
    return {
        "format": "pcbphys.loop.acquisition/1",
        "trial_id": trial.trial_id,
        "provenance": trial.provenance,
        "reference_planes": trial.reference_planes,
        "calibration": trial.calibration,
        "reference_ohm": resistance,
        "grid": {
            "spacing": "linear",
            "start_hz": trial.min_hz,
            "stop_hz": trial.max_hz,
            "points": trial.points,
        },
        "captures": records,
    }


def _sheet(schedule):
    grid = schedule["grid"]
    lines = [
        "回流探针 · 双端口采集清单",
        "试验编号  " + schedule["trial_id"],
        "数据类别  "
        + (
            "数值演练，不能作为硬件证据" if schedule["provenance"] == "numerical" else "计划采集实测数据"
        ),
        "参考位置  " + schedule["reference_planes"],
        "校准约定  " + schedule["calibration"],
        f"线性扫频  {grid['start_hz']} 至 {grid['stop_hz']} Hz，包含两个端点，共 {grid['points']} 点",
        f"相同实参考阻抗  {schedule['reference_ohm']} Ω",
        "按下列顺序采集，每个文件独立取得。硬件试验每次重新连接，保持同一端口方向。",
        "Z 为同一试样两次独立采集。P 为试样配对，A、B 标记不随顺序反转。",
        "保留原始 Touchstone 1.x 文件，一行一个频点，按 S11 S21 S12 S22 排列。",
        "采集失败请登记原因。不要复制或补造读数。将全部文件放入独立返回目录。",
        "",
        "序号   试样   文件名",
    ]
    for entry in schedule["captures"]:
        lines.append(f"{entry['order']:>4}   {entry['specimen']}   {entry['file']}")
    return ("\n".join(lines) + "\n").encode()


def _materials(p_raw, t_raw):
    trial = Trial.model_validate(decode(t_raw))
    prediction = decode(p_raw)
    r = _protocol(prediction, trial)
    schedule = _schedule(trial, prediction, r)
    sheet = _sheet(schedule)
    ledger = {
        "format": "pcbphys.loop.seal/1",
        "trial_id": trial.trial_id,
        "code_sha256": loop_code_hash(),
        "tool_sha256": _hash(Path(__file__).read_bytes().replace(b"\r\n", b"\n")),
        "plan_file_sha256": _hash(t_raw),
        "prediction_file_sha256": _hash(p_raw),
        "prediction_sha256": prediction["result_sha256"],
        "acquisition_file_sha256": _hash(_bytes(schedule)),
        "sheet_file_sha256": _hash(sheet),
    }
    return trial, prediction, schedule, sheet, ledger


def prepare(prediction, plan, directory):
    p_raw = Path(prediction).read_bytes()
    t_raw = Path(plan).read_bytes()
    trial, _, schedule, sheet, ledger = _materials(p_raw, t_raw)
    with _staging(directory) as out:
        private = out / "private"
        private.mkdir()
        (private / "prediction.json").write_bytes(p_raw)
        (private / "plan.json").write_bytes(t_raw)
        (private / "ledger.json").write_bytes(_bytes(ledger))
        operator = out / "operator"
        operator.mkdir()
        (operator / "acquisition.json").write_bytes(_bytes(schedule))
        (operator / "instructions.txt").write_bytes(sheet)
    return {
        "status": "ok",
        "trial_id": trial.trial_id,
        "provenance": trial.provenance,
        "seal_sha256": _hash(_bytes(ledger)),
        "expected_files": len(schedule["captures"]),
        "zero_control_pairs": trial.blank_repeats,
        "hardware_validation": "not_established",
    }


def _sealed(directory, seal):
    private = directory / "private"
    p_raw = (private / "prediction.json").read_bytes()
    t_raw = (private / "plan.json").read_bytes()
    data = _materials(p_raw, t_raw)
    _, _, schedule, sheet, ledger = data
    if _hash(_bytes(ledger)) != seal or (private / "ledger.json").read_bytes() != _bytes(ledger):
        raise ValueError(
            "Experiment seal mismatch. Check the private records, source and independent digest"
        )
    operator = directory / "operator"
    if (operator / "acquisition.json").read_bytes() != _bytes(schedule) or (
        operator / "instructions.txt"
    ).read_bytes() != sheet:
        raise ValueError("Acquisition sheet mismatch")
    return data, p_raw, t_raw


def _manifest(inputs, received, stage):
    trial, prediction, schedule, _, _ = inputs
    items = schedule["captures"]
    expected = {entry["file"] for entry in items}
    received = Path(received)
    actual = {p.name for p in received.iterdir() if p.suffix.lower() == ".s2p"}
    if actual != expected:
        raise ValueError(
            f"Acquisition set differs. Missing {sorted(expected - actual)}, extra {sorted(actual - expected)}"
        )
    grid = trial.grid()
    pairs = {}
    identities = set()
    for record in items:
        name = record["file"]
        file = received / name
        if not file.is_file() or file.is_symlink() or file.resolve().parent != received.resolve():
            raise ValueError("Expected regular files in the capture directory")
        raw = file.read_bytes()
        if trial.provenance == "measured" and b"openems synthetic numerical reference" in raw.lower():
            raise ValueError("A supplied numerical example cannot be reported as a measurement")
        path = Path("captures") / name
        # Copy first so all checks and subsequent analysis read an identical snapshot.
        copy = stage / path
        copy.write_bytes(raw)
        sha = _hash(raw)
        freq, s, r = read_s2p(copy, sha)
        inside = freq[(freq >= trial.min_hz) & (freq <= trial.max_hz)]
        if (
            r != schedule["reference_ohm"]
            or len(freq) != len(grid)
            or len(inside) != len(grid)
            or not np.allclose(freq, grid, atol=1e-5, rtol=5e-13)
        ):
            raise ValueError("Acquisition grid or impedance differs from the sealed plan: " + name)
        # Signed zeros and Touchstone formatting cannot create an independent repeat.
        samples = np.stack([s.real, s.imag], axis=-1).astype("<f8")
        samples[samples == 0] = 0
        fingerprint = _hash(samples.tobytes())
        if fingerprint in identities:
            raise ValueError("An individual capture repeats identical samples: " + name)
        identities.add(fingerprint)
        key = record["pair"]
        side = "left" if record["side"] == "A" else "right"
        pairs.setdefault(key, {"id": key})[side] = {"path": path.as_posix(), "sha256": sha}
    manifest = {
        "format": "pcbphys.loop.observe/1",
        "prediction_sha256": prediction["result_sha256"],
        **trial.model_dump(
            include={
                "provenance",
                "source",
                "reference_planes",
                "calibration",
                "min_hz",
                "max_hz",
                "extraction_tolerance_nh",
                "agreement_tolerance_nh",
            }
        ),
        "pairs": [row for key, row in pairs.items() if key.startswith("P")],
        "zero_controls": [row for key, row in pairs.items() if key.startswith("Z")],
    }
    return Observation.model_validate(manifest)


def _assessment(inputs, received, stage, seal):
    trial, prediction, _, _, _ = inputs
    (stage / "captures").mkdir()
    request = _manifest(inputs, received, stage)
    result = observe(prediction, request, base_dir=stage)
    body = {
        "format": "pcbphys.loop.trial-result/1",
        "status": result["status"],
        "trial_id": trial.trial_id,
        "seal_sha256": seal,
        "provenance": trial.provenance,
        "prediction_sha256": prediction["result_sha256"],
        "capture_pairs": trial.repeats,
        "zero_control_pairs": trial.blank_repeats,
        "hardware_validation": "not_established",
        "manifest_file_sha256": _hash(_bytes(request.model_dump())),
        "observation_file_sha256": _hash(_bytes(result)),
        "verdict": None if result["metrics"] is None else result["metrics"]["verdict"],
        "reasons": result["quality"]["reasons"],
        "metrics": result["metrics"],
    }
    (stage / "manifest.json").write_bytes(_bytes(request.model_dump()))
    (stage / "observation.json").write_bytes(_bytes(result))
    (stage / "summary.json").write_bytes(_bytes(body))
    return body


def analyze(directory, received, seal, output):
    inputs, p_raw, t_raw = _sealed(Path(directory), seal)
    with _staging(output) as stage:
        body = _assessment(inputs, received, stage, seal)
        (stage / "prediction.json").write_bytes(p_raw)
        (stage / "plan.json").write_bytes(t_raw)
        (stage / "ledger.json").write_bytes(_bytes(inputs[-1]))
    return {**body, "summary_sha256": _hash(_bytes(body))}


def verify(directory, seal, summary_sha256):
    folder = Path(directory)
    p_raw = (folder / "prediction.json").read_bytes()
    t_raw = (folder / "plan.json").read_bytes()
    inputs = _materials(p_raw, t_raw)
    ledger = _bytes(inputs[-1])
    if _hash(ledger) != seal or (folder / "ledger.json").read_bytes() != ledger:
        raise ValueError("Original measurement plan or prediction does not match the registered seal")
    if _hash((folder / "summary.json").read_bytes()) != summary_sha256:
        raise ValueError("Summary digest mismatch")
    # Deliberately require the same recorded runtime and exact numerical replay.
    with tempfile.TemporaryDirectory() as scratch:
        stage = Path(scratch)
        body = _assessment(inputs, folder / "captures", stage, seal)
        for name in ("summary.json", "manifest.json", "observation.json"):
            if (folder / name).read_bytes() != (stage / name).read_bytes():
                raise ValueError("Result replay differs. Check files and numerical runtime: " + name)
    return {**body, "summary_sha256": summary_sha256, "exact_replay": True}


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="command", required=True)
    prep = commands.add_parser(
        "prepare", help="Create private sealed inputs and a separate acquisition sheet"
    )
    prep.add_argument("prediction", type=Path)
    prep.add_argument("plan", type=Path)
    prep.add_argument("directory", type=Path)
    collect = commands.add_parser(
        "analyze", help="Snapshot returned files and evaluate the sealed trial"
    )
    collect.add_argument("directory", type=Path)
    collect.add_argument("received", type=Path)
    collect.add_argument("--seal", required=True)
    collect.add_argument("-o", "--output", required=True, type=Path)
    replay = commands.add_parser(
        "verify", help="Exactly replay a result archive in the original numerical runtime"
    )
    replay.add_argument("directory", type=Path)
    replay.add_argument("--seal", required=True)
    replay.add_argument("--summary-sha256", required=True)
    commands.add_parser("schema", help="Print the trial plan schema")
    args = cli.parse_args(argv)
    try:
        if args.command == "schema":
            print(json.dumps(Trial.model_json_schema(), indent=2))
            return 0
        if args.command == "prepare":
            reply = prepare(args.prediction, args.plan, args.directory)
        elif args.command == "analyze":
            reply = analyze(args.directory, args.received, args.seal, args.output)
        else:
            reply = verify(args.directory, args.seal, args.summary_sha256)
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        IndexError,
        AttributeError,
        ArithmeticError,
        np.linalg.LinAlgError,
    ) as exc:
        print(json.dumps({"status": "invalid", "error": str(exc)}), file=sys.stderr)
        return 2
    print(json.dumps(reply, allow_nan=False))
    return 0 if reply["status"] == "ok" else 3


if __name__ == "__main__":
    sys.exit(main())
