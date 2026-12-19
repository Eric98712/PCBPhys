"""Measurement planning uses public numerical files and synthetic RL tests only."""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest
from jsonschema import Draft202012Validator
from tools import loop_lab as lab

from pcbphys.contract import decode

ROOT = Path(__file__).resolve().parents[1]
LOOP = ROOT / "artifacts/loop"
DATA = LOOP / "observation"
PREDICTION = LOOP / "slot-control.json"
PLAN = ROOT / "docs/loop-trial.example.json"


def sheet(folder):
    return decode((folder / "operator/acquisition.json").read_bytes())


def make(tmp, **edits):
    plan = decode(PLAN.read_bytes())
    plan.update(edits)
    source = tmp / "plan.json"
    source.write_text(json.dumps(plan), encoding="utf-8")
    kit = tmp / "sealed 试样"
    result = lab.prepare(PREDICTION, source, kit)
    files = tmp / "received"
    files.mkdir()
    for entry in sheet(kit)["captures"]:
        name = "two_port_slot" if entry["side"] == "A" else "two_port_solid"
        shutil.copyfile(DATA / (name + ".s2p"), files / entry["file"])
    return kit, files, result["seal_sha256"], tmp / "result"


def test_schema_example_and_closed_operator_view(tmp_path):
    schema = lab.Trial.model_json_schema()
    Draft202012Validator.check_schema(schema)
    assert schema == decode((ROOT / "docs/loop.trial.schema.json").read_bytes())
    Draft202012Validator(schema).validate(decode(PLAN.read_bytes()))
    kit, _, _, _ = make(tmp_path, source="private note", repeats=2, blank_specimen="X", blank_repeats=1)
    info = sheet(kit)
    rows = info["captures"]
    assert [r["specimen"] for r in rows] == ["A01", "B01", "X", "X", "B01", "A01"]
    assert [r["order"] for r in rows] == list(range(1, 7))
    for path in (kit / "operator").iterdir():
        text = path.read_text(encoding="utf-8")
        assert "private note" not in text
        assert "tolerance" not in text and "prediction" not in text
        assert "1.9177" not in text and "right_lower" not in text
        assert ".kicad_pcb" not in text and "board_sha256" not in text


def test_frozen_synthetic_trial_and_self_contained_replay(tmp_path):
    args = make(tmp_path)
    reply = lab.analyze(*args)
    assert reply["status"] == "ok" and reply["provenance"] == "numerical"
    assert reply["hardware_validation"] == "not_established"
    assert reply["verdict"] == "within_declared_tolerance"
    for key, value in decode((DATA / "result.json").read_bytes())["metrics"].items():
        actual = reply["metrics"][key]
        if key == "verdict":
            assert actual == value
        else:
            assert actual == pytest.approx(value, rel=1e-8, abs=1e-12)
    (args[0] / "private/plan.json").write_bytes(b"no longer available")
    for path in args[1].glob("*.s2p"):
        path.write_bytes(b"no longer available")
    assert lab.verify(args[-1], args[2], reply["summary_sha256"]) == {**reply, "exact_replay": True}


def test_swapping_capture_values_reverses_delta_without_repair(tmp_path):
    args = make(tmp_path)
    a, b = list(args[1].glob("*.s2p"))
    ar, br = a.read_bytes(), b.read_bytes()
    a.write_bytes(br)
    b.write_bytes(ar)
    result = lab.analyze(*args)
    assert result["status"] == "ok"
    assert result["verdict"] == "outside_declared_tolerance"
    assert result["metrics"]["observed_delta_nh"] == pytest.approx(-1.88752587)


def synthetic(file, value):
    lines = ["! test only, ideal series fixture", "# Hz S RI R 50"]
    for f in np.linspace(1e8, 5e8, 21):
        z = 0.05 + 2j * np.pi * f * value * 1e-9
        s = z / (100 + z)
        line = [f, *[num for c in (s, 1 - s, 1 - s, s) for num in (c.real, c.imag)]]
        lines.append(" ".join(f"{v:.17g}" for v in line))
    file.write_text("\n".join(lines) + "\n", encoding="utf-8")


@pytest.mark.parametrize("drift,expected", [(0.001, "ok"), (0.025, "abstain")])
def test_blanks_multi_reconnect_and_reversed_order(tmp_path, drift, expected):
    args = make(tmp_path, repeats=2, blank_repeats=1, blank_specimen="blank")
    for row, nh in zip(sheet(args[0])["captures"], [4.918, 3, 4 + drift, 4, 3.01, 4.927], strict=True):
        synthetic(args[1] / row["file"], nh)
    r = lab.analyze(*args)
    assert r["status"] == expected
    assert r["zero_control_pairs"] == 1 and r["capture_pairs"] == 2
    if expected == "abstain":
        assert r["metrics"] is None and r["reasons"] == ["zero_control_disagreement"]
    else:
        assert r["metrics"]["observed_delta_nh"] == pytest.approx(1.9175)
        assert r["metrics"]["observed_variation_nh"] == pytest.approx(0.0015)
    assert lab.verify(args[-1], args[2], r["summary_sha256"])["status"] == expected


@pytest.mark.parametrize(
    "edit",
    [
        {"blank_repeats": 1},
        {"blank_specimen": "unknown"},
        {"left_specimen": "b01"},
        {"trial_id": "a/b"},
        {"repeats": 0},
        {"points": 8},
        {"min_hz": 3e8},
        {"max_hz": 3e9},
        {"agreement_tolerance_nh": -1},
        {"provenance": "unknown"},
        {"trial_id": ".."},
        {"nonexistent": True},
        {"repeats": "2"},
    ],
)
def test_bad_plan_rejected_before_sealing(tmp_path, edit):
    with pytest.raises(ValueError):
        make(tmp_path, **edit)
    assert not (tmp_path / "sealed 试样").exists()


@pytest.mark.parametrize(
    "issue",
    [
        "wrong-seal",
        "changed-plan",
        "bad-sheet",
        "changed-ledger",
        "missing",
        "extra",
        "offgrid",
        "repeated",
        "duplicate-single",
        "numeric-as-measured",
    ],
)
def test_trial_detects_late_edits_or_wrong_material(tmp_path, issue):
    kit, received, seal, out = make(
        tmp_path,
        provenance="measured" if issue == "numeric-as-measured" else "numerical",
        repeats=2 if issue == "duplicate-single" else 1,
    )
    names = [received / r["file"] for r in sheet(kit)["captures"]]
    if issue == "wrong-seal":
        seal = "0" * 64
    elif issue == "changed-plan":
        p = kit / "private/plan.json"
        plan = decode(p.read_bytes())
        plan["agreement_tolerance_nh"] = 1.0
        p.write_text(json.dumps(plan), encoding="utf-8")
    elif issue == "bad-sheet":
        (kit / "operator/instructions.txt").write_bytes(b"changed")
    elif issue == "changed-ledger":
        (kit / "private/ledger.json").write_bytes(b"changed")
    elif issue == "missing":
        names[0].unlink()
    elif issue == "extra":
        (received / "more.S2P").write_bytes(b"extra")
    elif issue == "offgrid":
        for file in names:
            lines = file.read_text(encoding="utf-8").splitlines()
            lines[6] = "140000003 " + " ".join(lines[6].split()[1:])
            file.write_text("\n".join(lines), encoding="utf-8")
    elif issue == "repeated":
        names[1].write_bytes(b"! new headers\n" + names[0].read_bytes())
    elif issue == "duplicate-single":
        synthetic(names[-1], 1.8)
        names[-2].write_bytes(b"! re-use one acquisition\n" + names[1].read_bytes())
    with pytest.raises(ValueError):
        lab.analyze(kit, received, seal, out)
    assert not out.exists()


@pytest.mark.parametrize(
    "change",
    ["seal", "digest", "manifest.json", "observation.json", "summary.json", "capture", "plan.json"],
)
def test_standalone_trial_verification_rejects_changes(tmp_path, change):
    kit, received, seal, out = make(tmp_path)
    summary = lab.analyze(kit, received, seal, out)["summary_sha256"]
    if change == "seal":
        seal = "1" * 64
    elif change == "digest":
        summary = "0" * 64
    else:
        path = next((out / "captures").glob("*.s2p")) if change == "capture" else out / change
        path.write_bytes(path.read_bytes() + b"\n")
    with pytest.raises(ValueError):
        lab.verify(out, seal, summary)


def test_cli_does_not_reuse_directory_and_refuses_abstentions(tmp_path, capsys):
    out = tmp_path / "kit"
    command = ["prepare", str(PREDICTION), str(PLAN), str(out)]
    assert lab.main(["prepare", str(LOOP / "via-uncertain.json"), *command[2:]]) == 2
    assert not out.exists()
    assert lab.main(command) == 0
    assert lab.main(command) == 2
    assert "unused" in capsys.readouterr().err
    assert sheet(out)["captures"]
