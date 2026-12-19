"""C0/D0 handling only. All filled rows below are synthetic test vectors."""

import csv
import json
from hashlib import sha256
from pathlib import Path

import pytest
from tools.lab import TESTS, compare_packet, main, make_packet


def _row(path):
    with path.open(encoding="utf-8", newline="") as f:
        (row,) = csv.DictReader(f)
    return row


def _fill(path, resistance, **extra):
    # Unequal currents, offset 3.4 uV. Only a test of the data flow.
    row = _row(path)
    row.update(
        current_plus_A=0.12,
        current_minus_A=-0.08,
        voltage_plus_uV=3.4 + 0.12 * resistance,
        voltage_minus_uV=3.4 - 0.08 * resistance,
        copper_temp_start_C=20,
        copper_temp_end_C=20,
        ambient_C=20,
        instrument_id="synthetic",
        calibration_id="synthetic",
        measurement_time_iso8601="2026-12-18T12:00:00+08:00",
        recontact_id="1",
        repeat_id="1",
    )
    row.update(extra)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=row.keys())
        writer.writeheader()
        writer.writerow(row)


@pytest.mark.parametrize("family", ["C0", "D0"])
def test_no_leak_and_complete_round_trip(tmp_path, family, capsys):
    packet = tmp_path / family
    main(["prepare", family, str(packet)])
    summary = json.loads(capsys.readouterr().out)
    assert summary["role"] == "dry_run" and summary["tasks"] == len(TESTS[family])
    dest = packet / "operator"
    private = packet / "private"
    assert {p.name for p in dest.iterdir()} == {k + ".csv" for k in TESTS[family]} | {
        "top.png",
        "wiring.md",
    }
    assert all(p.is_file() for p in dest.iterdir())
    assert summary["ledger_sha256"] == sha256((private / "ledger.json").read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="instrument_id"):
        compare_packet(packet, dest, summary["ledger_sha256"])
    with pytest.raises(FileExistsError):
        make_packet(family, packet)
    for k in TESTS[family]:
        path = dest / (k + ".csv")
        row = _row(path)
        assert not any(v for name, v in row.items() if name.startswith(("voltage", "current")))
        assert "transfer_ohm" not in row
        assert row["role"] == "dry_run"
        assert (
            row["prediction_sha256"]
            == sha256((private / k / "prediction.json").read_bytes()).hexdigest()
        )
        _fill(path, -81 if family == "C0" else 9250)
    output = tmp_path / "result.json"
    args = [
        "compare",
        str(packet),
        str(dest),
        "--ledger-sha256",
        summary["ledger_sha256"],
        "-o",
        str(output),
    ]
    main(args)
    received = json.loads(output.read_bytes())
    assert received["specimen_count"] == 1
    assert received["reading_count"] == len(TESTS[family])
    assert received["assessment"] == "not_assessed"
    result = received["tasks"]
    if family == "D0":
        b = result["B"]
        assert b["rows"][0]["measured_uOhm"] == pytest.approx(9250)
        assert b["rows"][0]["measured_minus_predicted_uOhm"] == pytest.approx(73.78, abs=0.01)
        assert b["rows"][0]["measured_minus_shell_uOhm"] == pytest.approx(5.327, abs=0.01)
        assert b["model_interval_uOhm"][1] < b["shell_alternative"]["model_interval_uOhm"][0]
    else:
        opposed = result["opposed-local"]
        assert opposed["rows"][0]["measured_uOhm"] == pytest.approx(-81)
        assert opposed["estimator"] == "energy_interval_midpoint"
        assert opposed["width_within_tolerance"]
        assert opposed["original_h_uOhm"] == pytest.approx(-105.538, abs=0.01)
        assert opposed["rows"][0]["measured_minus_predicted_uOhm"] == pytest.approx(24.171, abs=0.01)
        assert opposed["model_interval_uOhm"][1] < result["opposed-remote"]["model_interval_uOhm"][0] < 0
        assert (
            result["power-local"]["model_interval_uOhm"][1]
            < 0
            < result["analog-local"]["model_interval_uOhm"][0]
        )
    original = output.read_bytes()
    with pytest.raises(SystemExit, match="2"):
        main(args)
    assert output.read_bytes() == original


@pytest.mark.parametrize(
    "issue", ["digest", "set", "foreign", "wiring", "source", "repeat", "prediction", "ledger"]
)
def test_packet_mismatch_fails(tmp_path, issue):
    packet = tmp_path / "c0"
    key = make_packet("C0", packet)["ledger_sha256"]
    dest = packet / "operator"
    private = packet / "private"
    local = dest / "opposed-local.csv"
    for path in dest.glob("*.csv"):
        if path == local and issue == "wiring":
            _fill(path, -80, force_neg="STAR")
        else:
            _fill(path, -80)
    if issue == "digest":
        key = "0" * 64
    elif issue == "set":
        (dest / "extra.csv").write_bytes(local.read_bytes())
    elif issue == "foreign":
        local.write_bytes((dest / "power-local.csv").read_bytes())
    elif issue == "source":
        (private / "return_power.json").write_bytes(b"{}")
    elif issue == "repeat":
        with local.open("ab") as out:
            out.write(local.read_bytes().splitlines(keepends=True)[-1])
    elif issue == "prediction":
        p = private / "opposed-local/prediction.json"
        p.write_bytes(p.read_bytes() + b" ")
    elif issue == "ledger":
        p = private / "ledger.json"
        p.write_bytes(p.read_bytes() + b" ")
    with pytest.raises(ValueError):
        compare_packet(packet, dest, key)


@pytest.mark.parametrize(
    "batch,sample", [(None, None), ("demo", "S1"), ("B1", "demo01"), ("B1", "=test"), (" B", "S")]
)
def test_cannot_blind_with_demo_or_missing_identity(tmp_path, batch, sample):
    with pytest.raises(ValueError):
        make_packet("C0", tmp_path / "bad", batch_id=batch, specimen_id=sample, role="blind")
    assert not (tmp_path / "bad").exists()


def test_calibration_is_not_a_blind_sample(tmp_path):
    packet = tmp_path / "d0"
    make_packet("D0", packet, batch_id="test-batch", specimen_id="test-unit", role="blind")
    for k in ("CAL", "A", "B"):
        row = _row(packet / "operator" / (k + ".csv"))
        assert row["role"] == ("calibration" if k == "CAL" else "blind")


def test_wiring_notes_track_all_six_single_source_files():
    root = Path(__file__).resolve().parents[1] / "examples/return_coupon"
    lines = (root / "wiring.md").read_text(encoding="utf-8").splitlines()
    tab = [s for s in lines if s.startswith("| `")]
    assert len(tab) == 6
    for port, sense, stem in TESTS["C0"].values():
        (row,) = [r for r in tab if f"`{port} / {sense}`" in r]
        job = json.loads((root / (stem + ".json")).read_bytes())
        pads = {e["id"]: e["pad"].split(".")[0] for e in job["contacts"] + job["probes"]}
        (p,) = job["ports"]
        (s,) = [v for v in job["observations"] if v["id"] == sense]
        ends = [p["positive"], p["negative"], s["positive"], s["negative"]]
        (unused,) = {"TP1", "TP2", "TP3"} - set(pads.values())
        assert [v.strip() for v in row.split("|")[2:-1]] == [pads[e] + " " + e for e in ends] + [unused]
