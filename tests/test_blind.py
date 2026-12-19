"""Synthetic records only. No field solver or measured board data is used."""

import csv
import json
from hashlib import sha256
from pathlib import Path

import pytest

from pcbphys.blind import compare, freeze, main
from pcbphys.contract import digest

META = {
    "board_family": "试片",
    "batch_id": "B01",
    "specimen_id": "S01",
    "variant": "A",
    "task_id": "T01",
    "port": "drive",
    "observation": "sense",
}


@pytest.fixture
def report():
    result = {
        "format": "pcbphys.dc.result/1",
        "status": "ok",
        "quality": {"passed": True},
        "provenance": {
            "version": "0.1.0",
            "geometry_sha256": "a" * 64,
            "protocol_sha256": "b" * 64,
            "input_sha256": "c" * 64,
        },
        "ports": [
            {"id": "other", "positive": "X+", "negative": "X-"},
            {"id": "drive", "positive": "F+", "negative": "F-"},
        ],
        "observations": [
            {"id": "sense", "positive": "S+", "negative": "S-"},
            {"id": "unused", "positive": "Y+", "negative": "Y-"},
        ],
        "h_ohm": [[0.001, -0.0009], [0.00045, 0.00002]],
    }
    return {**result, "result_sha256": digest(result)}


def _save(path, *rows):
    with path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


@pytest.fixture
def trial(tmp_path, report):
    output_dir = tmp_path / "trial"
    result = freeze(report, output_dir, **META)
    prediction, sheet = output_dir / "prediction.json", output_dir / "measurements.csv"
    with sheet.open(encoding="utf-8", newline="") as stream:
        row = next(csv.DictReader(stream))
    assert (
        result["prediction_sha256"]
        == row["prediction_sha256"]
        == sha256(prediction.read_bytes()).hexdigest()
    )
    # R = -905 µΩ and constant offset +10 µV. The third reading has
    # 1.5 µV additional drift and a different applied current.
    row.update(
        current_plus_A=0.25,
        current_minus_A=-0.20,
        voltage_plus_uV=-216.25,
        voltage_minus_uV=191.0,
        voltage_plus_repeat_uV=-205.7,
        current_plus_repeat_A=0.24,
        copper_temp_start_C=20,
        copper_temp_end_C=20.2,
        ambient_C=19.9,
        instrument_id="DMM01",
        calibration_id="CAL01",
        recontact_id="1",
        repeat_id="1",
        measurement_time_iso8601="2026-12-18T11:00:00+08:00",
    )
    return prediction, sheet, row


def test_freeze_matches_original_template_and_never_overwrites(trial, report):
    prediction, sheet, row = trial
    original = Path(__file__).parents[1] / "validation" / "measurements" / "dc_blind_template.csv"
    with original.open(encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream))
    assert list(row)[: len(header)] == header
    assert row["force_pos"] == "F+" and row["sense_neg"] == "S-"
    assert "-0.0009" not in sheet.read_text(encoding="utf-8")
    assert json.loads(prediction.read_bytes())["transfer_ohm"] == -0.0009
    before = prediction.read_bytes(), sheet.read_bytes()
    with pytest.raises(FileExistsError):
        freeze(report, prediction.parent, **META)
    assert before == (prediction.read_bytes(), sheet.read_bytes())
    with pytest.raises(ValueError, match="instrument_id"):
        compare(prediction, sheet)


def test_signed_transfer_and_repeats_do_not_increase_specimen_count(trial):
    prediction, sheet, row = trial
    _save(
        sheet, row, dict(row, repeat_id="2"), dict(row, recontact_id="2", measurement_uncertainty_uOhm=3)
    )
    result = compare(prediction, sheet)
    assert result["assessment"] == "not_assessed"
    assert result["reading_count"] == 3 and result["specimen_count"] == 1
    assert result["prediction_uOhm"] == pytest.approx(-900)
    first = result["rows"][0]
    assert first["measured_uOhm"] == pytest.approx(-905)
    assert first["measured_minus_predicted_uOhm"] == pytest.approx(-5)
    assert first["drift_uV"] == pytest.approx(10.55)
    assert first["corrected_drift_uV"] == pytest.approx(1.5)
    assert first["copper_temp_change_C"] == pytest.approx(0.2)
    assert first["measurement_uncertainty_uOhm"] is None
    assert result["rows"][-1]["measurement_uncertainty_uOhm"] == 3


def test_original_columns_preserve_real_zeros_and_missing_drift(trial):
    prediction, sheet, row = trial
    del row["current_plus_repeat_A"], row["measurement_uncertainty_uOhm"]
    _save(sheet, dict(row, voltage_plus_uV=0, voltage_minus_uV=0, voltage_plus_repeat_uV=""))
    result = compare(prediction, sheet)["rows"][0]
    assert result["measured_uOhm"] == 0.0
    assert result["drift_uV"] is None and result["corrected_drift_uV"] is None
    assert "voltage_plus_repeat_uV" in result["missing_optional"]


@pytest.mark.parametrize(
    "key,value",
    [
        ("current_plus_A", 0),
        ("current_minus_A", 0.2),
        ("current_plus_repeat_A", -1),
        ("voltage_plus_uV", ""),
        ("voltage_minus_uV", "nan"),
        ("copper_temp_end_C", "inf"),
        ("measurement_uncertainty_uOhm", -1),
        ("measurement_time_iso8601", "bad"),
        ("calibration_id", ""),
        ("force_pos", "F-"),
        ("sense_neg", "S+"),
        ("specimen_id", "S02"),
        ("protocol_sha256", "d" * 64),
        ("prediction_sha256", "e" * 64),
    ],
)
def test_refuses_inconsistent_or_incomplete_readings(trial, key, value):
    prediction, sheet, row = trial
    _save(sheet, dict(row, **{key: value}))
    with pytest.raises(ValueError, match=key):
        compare(prediction, sheet)


def test_refuses_duplicate_reading_and_modified_prediction(trial):
    prediction, sheet, row = trial
    _save(sheet, row, row)
    with pytest.raises(ValueError, match="Duplicate"):
        compare(prediction, sheet)
    _save(sheet, row)
    prediction.write_bytes(prediction.read_bytes() + b" ")
    with pytest.raises(ValueError, match="prediction_sha256"):
        compare(prediction, sheet)


@pytest.mark.parametrize(
    "changes",
    [{"status": "abstain"}, {"quality": {"passed": False}}, {"h_ohm": [[1]]}, {"ports": []}],
)
def test_invalid_report_creates_nothing(tmp_path, report, changes):
    with pytest.raises(ValueError):
        freeze({**report, **changes}, tmp_path / "trial", **META)
    assert not (tmp_path / "trial").exists()


def test_cli_round_trip_and_no_overwrite(tmp_path, report, trial):
    source = tmp_path / "report.json"
    source.write_text(json.dumps(report), encoding="utf-8")
    out = tmp_path / "via-cli"
    args = ["freeze", str(source), str(out)]
    for key, value in META.items():
        args.extend(["--" + key.replace("_", "-"), value])
    assert main(args) == 0
    measurement = out / "measurements.csv"
    prediction = out / "prediction.json"
    row = dict(trial[2], prediction_sha256=sha256(prediction.read_bytes()).hexdigest())
    _save(measurement, row)
    comparison = out / "comparison.json"
    args = ["compare", str(prediction), str(measurement), "--output", str(comparison)]
    assert main(args) == 0
    assert json.loads(comparison.read_bytes())["rows"][0]["measured_uOhm"] == pytest.approx(-905)
    with pytest.raises(SystemExit, match="2"):
        main(args)
