"""Leakage, drift, holdout failures, and a real published board-family example."""

import csv
from copy import deepcopy
from pathlib import Path

import pytest

from pcbphys import blind, calibration
from pcbphys.calibration.four_wire import assemble
from pcbphys.contract import decode, digest

ROOT = Path(__file__).resolve().parents[1]


def published():
    return decode((ROOT / "examples/calibration/windings.json").read_bytes())


def task():
    plan = published()["plan"]
    plan["protocol"].update(evidence="synthetic", quantity="transfer_uohm")
    plan["specimens"] = plan["specimens"][:4]
    for i, s in enumerate(plan["specimens"]):
        s.update(predicted=50.0, features={"length_mm": float([1, 2, 4, 3][i])}, group=f"group-{i}")
    return {
        "format": "pcbphys.calibration/1",
        "name": "grouped",
        "measurements": [
            {"specimen": s["id"], "readings": [50.0 + i], "raw_sha256": str(i) * 64}
            for i, s in enumerate(plan["specimens"])
        ],
        **calibration.freeze(plan),
    }


def refreeze(t):
    return {**t, **calibration.freeze(t["plan"])}


def test_independent_hardware_split_and_actual_input():
    from benchmarks.calibration_reference import winding_task

    data = published()
    assert data == winding_task()
    r = calibration.solve(data)
    calibration.verify(r)
    assert r["verdict"] == "improved" and r["hardware_validation"] == "published_holdout_only"
    assert r["estimate"]["group_mean_t95"] is None
    assert r["estimate"]["parameter"] == pytest.approx(1.023424899)
    assert r["holdout"]["before"]["mape_pct"] == pytest.approx(4.0831132)
    assert r["holdout"]["after"]["mape_pct"] == pytest.approx(1.83626982)
    assert r["holdout"]["specimens"] == 3 and r["holdout"]["groups"] == 1
    assert not r["automatic_application"]
    assert {row["group"] for row in r["residuals"] if row["role"] == "holdout"} == {"7-turn"}


def test_holdout_never_updates_fit_and_degradation_is_reported():
    data = task()
    r = calibration.solve(data)
    assert r["verdict"] == "improved"
    assert r["estimate"]["group_mean_t95"][0] < r["estimate"]["parameter"]
    data["measurements"][-1].update(readings=[50.0], raw_sha256="a" * 64)
    other = calibration.solve(data)
    assert r["estimate"] == other["estimate"]
    assert other["verdict"] == "degraded" and other["status"] == "ok"
    with pytest.raises(ValueError, match="demonstrated"):
        calibration.adjust(
            data, protocol=data["plan"]["protocol"], features={"length_mm": 2}, predicted=10.0
        )


def test_local_correction_is_explicit_and_scoped():
    data = task()
    protocol = data["plan"]["protocol"]
    options = {"predicted": 25.0, "protocol": protocol, "features": {"length_mm": 3.0}}
    before = deepcopy(data)
    assert calibration.adjust(data, **options) == pytest.approx(25.5)
    assert data == before
    for override in [
        {"features": {"length_mm": 9.0}},
        {"features": {"length": 1.0}},
        {"predicted": 0.0},
        {"protocol": {**protocol, "calibration": "different"}},
    ]:
        with pytest.raises(ValueError):
            calibration.adjust(data, **{**options, **override})


def test_repeat_readings_and_null_offset():
    data = task()
    data["measurements"][0]["readings"] = [49.0, 51.0] * 100
    r = calibration.solve(data)
    assert r["fit"]["specimens"] == 3 and r["fit"]["readings"] == 202
    assert r["estimate"]["parameter"] == pytest.approx(1.02)
    assert r["residuals"][0]["repeat_span"] == 2.0
    data["plan"]["method"] = "additive_offset"
    data["measurements"][-1]["readings"] = [0.0]
    data["plan"]["specimens"][-1]["predicted"] = 0.0
    r = calibration.solve(refreeze(data))
    assert r["estimate"]["parameter"] == pytest.approx(1.0)
    assert r["holdout"]["before"]["mape_pct"] is None
    assert r["verdict"] == "degraded"


def test_identical_group_weight_when_count_differs():
    data = task()
    data["plan"]["specimens"][1]["group"] = "group-0"
    r = calibration.solve(refreeze(data))
    assert r["estimate"]["parameter"] == pytest.approx((1.01 + 1.04) / 2)


@pytest.mark.parametrize(
    "change",
    [
        lambda d: d["plan"]["specimens"][0].update(predicted=1.0),
        lambda d: d["plan"]["protocol"].update(model_revision="edited"),
        lambda d: d["measurements"].pop(),
        lambda d: d["measurements"][-1].update(specimen="invented"),
        lambda d: d["measurements"][0].update(readings=[-1.0]),
        lambda d: d["measurements"][0].update(raw_sha256="abcd"),
    ],
)
def test_frozen_plan_and_measurement_mismatch(change):
    d = task()
    change(d)
    with pytest.raises(ValueError):
        calibration.solve(d)


@pytest.mark.parametrize("field", ["group", "id", "geometry_sha256", "prediction_sha256"])
def test_leakage(field):
    d = task()
    s = d["plan"]["specimens"]
    s[-1][field] = s[0][field]
    with pytest.raises(ValueError):
        calibration.freeze(d["plan"])


def test_no_extrapolation_or_polarity_correction():
    for problem in ("bounds", "polarity"):
        d = task()
        if problem == "bounds":
            d["plan"]["specimens"][-1]["features"]["length_mm"] = 5.0
        else:
            d["measurements"][-1]["readings"] = [-53.0]
        r = calibration.solve(refreeze(d))
        assert r["status"] == "abstain" and r["reasons"]
        with pytest.raises(ValueError):
            calibration.adjust(
                refreeze(d), protocol=d["plan"]["protocol"], features={"length_mm": 3}, predicted=50.0
            )


def test_signed_current_reversal_and_protocol_identity(tmp_path):
    paths = []
    for i, length in enumerate([1, 3, 2]):
        folder = tmp_path / str(i)
        report = {
            "format": "pcbphys.dc.result/1",
            "status": "ok",
            "quality": {"passed": True},
            "provenance": {
                "version": "test-1",
                "geometry_sha256": str(i) * 64,
                "protocol_sha256": "b" * 64,
                "input_sha256": "c" * 64,
            },
            "ports": [{"id": "in", "positive": "P", "negative": "N"}],
            "observations": [{"id": "sense", "positive": "S", "negative": "R"}],
            "h_ohm": [[-1e-4]],
        }
        report["result_sha256"] = digest(report)
        blind.freeze(
            report,
            folder,
            port="in",
            observation="sense",
            board_family="kit",
            batch_id="B",
            specimen_id=f"s{i}",
            variant=f"v{i}",
            task_id="test",
            role="fit" if i < 2 else "blind",
        )
        sheet = folder / "measurements.csv"
        with sheet.open(encoding="utf8", newline="") as f:
            row = next(csv.DictReader(f))
        row.update(
            current_plus_A=2,
            current_minus_A=-1,
            voltage_plus_uV=-197,
            voltage_minus_uV=109,
            copper_temp_start_C=20,
            copper_temp_end_C=20.2,
            ambient_C=20,
            instrument_id="meter",
            calibration_id="cal",
            recontact_id="1",
            repeat_id="1",
            measurement_time_iso8601="2026-10-15T09:00:00Z",
        )
        with sheet.open("w", encoding="utf8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=row)
            writer.writeheader()
            writer.writerow(row)
        paths.append((folder / "prediction.json", sheet, {"length_mm": length}))
    protocol = {
        **task()["plan"]["protocol"],
        "instrument": "meter",
        "calibration": "cal",
        "board_family": "kit",
        "model_revision": "test-1",
    }
    opts = {"name": "signed", "protocol": protocol, "method": "relative_scale", "max_temp_change_c": 0.3}
    data = assemble(paths, **opts)
    r = calibration.solve(data)
    assert r["estimate"]["parameter"] == pytest.approx(1.02)
    assert r["holdout"]["after"]["mae"] < 1e-10 and r["verdict"] == "improved"
    with pytest.raises(ValueError, match="drift"):
        assemble(paths, **{**opts, "max_temp_change_c": 0.1})
    with pytest.raises(ValueError, match="instrument"):
        assemble(paths, **{**opts, "protocol": {**protocol, "instrument": "other"}})
