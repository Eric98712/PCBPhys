"""Paired low-frequency extraction, calibration hygiene and artifact identity."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
from pydantic import ValidationError

from pcbphys.cli import main
from pcbphys.contract import decode, digest
from pcbphys.loops.observe import Observation, observe, read_s2p
from pcbphys.loops.variants import compare

EX = Path(__file__).resolve().parents[1] / "examples/loop"


def raw(k):
    return decode((EX / (k + ".json")).read_bytes())


def make_file(folder, name, nh, *, fmt="RI", unit="Hz", problem=None, count=21, r=50):
    f = np.linspace(1e8, 5e8, count)
    z = 0.05 + 2j * np.pi * f * nh * 1e-9
    reflection = z / (2 * r + z)
    through = 1 - reflection
    waves = np.column_stack([reflection, through, through, reflection])
    if problem == "mirror":
        waves[:, 0] += 0.03
    if problem == "reciprocity":
        waves[:, 2] -= 0.05
    if problem == "passivity":
        waves *= 1.04
    if problem == "open":
        waves[:] = [1, 0, 0, 1]
    if problem == "jitter":
        waves[count // 2, 0] += 0.015j
    if fmt == "RI":
        labels = (waves.real, waves.imag)
    elif fmt == "MA":
        labels = (abs(waves), np.angle(waves, deg=True))
    else:
        labels = (20 * np.log10(abs(waves)), np.angle(waves, deg=True))
    cols = np.stack(labels, axis=-1).reshape((len(f), 8))
    scale = {"Hz": 1, "kHz": 1e3, "MHz": 1e6, "GHz": 1e9}[unit]
    text = [f"! generated {name}, series RL only", f"# {unit} S {fmt} R {r:g}"]
    for hz, data in zip(f, cols, strict=True):
        text.append("  ".join(f"{x:.17g}" for x in [hz / scale, *data]) + " ! inline")
    p = folder / (name + ".s2p")
    p.write_text("\n".join(text) + "\n", encoding="utf-8")
    return {"path": p.name, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}


@pytest.fixture(scope="module")
def prediction():
    return compare(raw("slot"), raw("slot-solid"), raw("slot-compare"), base_dirs=(EX, EX))


def sample(tmp_path, report, extra=0.0, **kw):
    expected = report["rows"][0]["primary"]["left_minus_right_nh"]
    a = make_file(tmp_path, "left", 3 + expected + extra, **kw)
    b = make_file(tmp_path, "right", 3, count=kw.get("count", 21))
    return {
        "format": "pcbphys.loop.observe/1",
        "provenance": "numerical",
        "source": "Series RL",
        "reference_planes": "Matched terminals",
        "calibration": "Analytical fixture",
        "prediction_sha256": report["result_sha256"],
        "min_hz": 1e8,
        "max_hz": 5e8,
        "extraction_tolerance_nh": 0.01,
        "agreement_tolerance_nh": 0.05,
        "pairs": [{"id": "original", "left": a, "right": b}],
    }


@pytest.mark.parametrize("fmt", ["RI", "MA", "DB"])
@pytest.mark.parametrize("unit", ["Hz", "kHz", "MHz", "GHz"])
def test_exact_symmetric_response_recovered(tmp_path, prediction, fmt, unit):
    spec = sample(tmp_path, prediction, fmt=fmt, unit=unit)
    result = observe(prediction, spec, base_dir=tmp_path)
    assert result["status"] == "ok" and result["hardware_validation"] == "not_established"
    metrics = result["metrics"]
    assert metrics["verdict"] == "within_declared_tolerance"
    assert metrics["observed_delta_nh"] == pytest.approx(metrics["predicted_delta_nh"], abs=1e-10)


@pytest.mark.parametrize(
    "problem,reason",
    [
        ("mirror", "asymmetric_fixture"),
        ("reciprocity", "nonreciprocal"),
        ("passivity", "nonpassive"),
        ("open", "singular_odd_port"),
        ("jitter", "band_sensitivity"),
    ],
)
def test_unreliable_network_abstains(tmp_path, prediction, problem, reason):
    r = observe(prediction, sample(tmp_path, prediction, problem=problem), base_dir=tmp_path)
    assert r["status"] == "abstain" and r["metrics"] is None
    assert reason in r["quality"]["reasons"]


def test_large_disagreement_is_visible_not_recalibrated(tmp_path, prediction):
    spec = sample(tmp_path, prediction, extra=0.12)
    a = observe(prediction, spec, base_dir=tmp_path)
    assert a["metrics"]["observed_minus_predicted_nh"] == pytest.approx(0.12, abs=1e-11)
    assert a["metrics"]["verdict"] == "outside_declared_tolerance"
    assert a["status"] == "ok"
    assert a["result_sha256"] == digest({k: v for k, v in a.items() if k != "result_sha256"})


def test_repeatability_and_separation_of_sources(tmp_path, prediction):
    spec = sample(tmp_path, prediction)
    copy = spec["pairs"][0]
    with pytest.raises(ValidationError):
        Observation.model_validate({**spec, "pairs": [copy, {**copy, "id": "again"}]})
    second = {
        "id": "repeat",
        "left": make_file(tmp_path, "left_2", 5.1),
        "right": make_file(tmp_path, "right_2", 3.0),
    }
    r = observe(prediction, {**spec, "pairs": [copy, second]}, base_dir=tmp_path)
    assert r["quality"]["reasons"] == ["repeat_disagreement"]
    assert r["metrics"] is None


def test_pair_grid_impedance_and_input_hash(tmp_path, prediction):
    spec = sample(tmp_path, prediction, r=75)
    with pytest.raises(ValueError, match="normalization"):
        observe(prediction, spec, base_dir=tmp_path)
    spec = sample(tmp_path, prediction)
    spec["pairs"][0]["left"] = make_file(tmp_path, "other", 5.0, count=12)
    with pytest.raises(ValueError, match="frequency points"):
        observe(prediction, spec, base_dir=tmp_path)
    spec = sample(tmp_path, prediction)
    with pytest.raises(ValueError, match="prediction hash"):
        observe({**prediction, "decision": "left_lower"}, spec, base_dir=tmp_path)
    (tmp_path / "left.s2p").write_bytes(b"changed")
    with pytest.raises(ValueError, match="Capture hash"):
        observe(prediction, spec, base_dir=tmp_path)


def test_sparse_or_electrically_large_band_rejected(tmp_path, prediction):
    spec = sample(tmp_path, prediction, count=8)
    result = observe(prediction, spec, base_dir=tmp_path)
    assert result["quality"]["reasons"] == ["insufficient_low_band"]
    spec = sample(tmp_path, prediction)
    result = observe(prediction, {**spec, "max_hz": 2e9}, base_dir=tmp_path)
    assert result["quality"]["reasons"] == ["electrically_large"]


@pytest.mark.parametrize(
    "content",
    [
        "",
        "! only a comment",
        "# MHz Y RI R 50\n100 1 0 1 0 1 0 1 0",
        "# MHz S RI R 50\n# GHz S RI R 50\n100 1 0 1 0 1 0 1 0",
        "# Hz S RI R 50\n100 1 0 1 0 1 0 1 0\n20 1 0 1 0 1 0 1 0",
        "# Hz S MA R 50\n100 -1 0 1 0 1 0 1 0",
        "# Hz S RI R 50\n100 1 0 nan 0 1 0 1 0",
        "# Hz S RI R 50\n100 1 0 1 0",
        "# Hz S RI R 50\n100 1 0 1 0 1 0 1 0\n! Port Impedance 48 0 48 0",
    ],
)
def test_malformed_or_ambiguous_touchstone(tmp_path, content):
    source = tmp_path / "unsafe.s2p"
    source.write_text(content, encoding="utf-8")
    with pytest.raises(ValueError):
        read_s2p(source, hashlib.sha256(source.read_bytes()).hexdigest())


def test_cli_observation_never_overwrites_input(tmp_path, prediction, capsys):
    spec = sample(tmp_path, prediction)
    forecast = tmp_path / "forecast.json"
    manifest = tmp_path / "manifest.json"
    forecast.write_text(json.dumps(prediction), encoding="utf-8")
    manifest.write_text(json.dumps(spec), encoding="utf-8")
    command = ["loop-observe", str(forecast), str(manifest)]
    assert main(command) == 0
    assert decode(capsys.readouterr().out)["metrics"]["verdict"] == "within_declared_tolerance"
    for p in (forecast, manifest, tmp_path / "left.s2p", tmp_path / "right.s2p"):
        data = p.read_bytes()
        assert main([*command, "-o", str(p)]) == 2
        assert decode(capsys.readouterr().err)["status"] == "invalid"
        assert data == p.read_bytes()


def control(tmp_path, delta=0.0, *, name="reconnect"):
    return {
        "id": name,
        "left": make_file(tmp_path, name + "_A", 3.5 + delta),
        "right": make_file(tmp_path, name + "_B", 3.5),
    }


@pytest.mark.parametrize("provenance", ["measured", "numerical"])
def test_zero_control_widens_observed_variation_without_recalibration(tmp_path, prediction, provenance):
    spec = sample(tmp_path, prediction, extra=-0.01)
    spec["provenance"] = provenance
    baseline = observe(prediction, spec, base_dir=tmp_path)
    assert baseline["quality"]["max_zero_control_effect_nh"] is None
    spec["zero_controls"] = [control(tmp_path, 0.004)]
    checked = observe(prediction, spec, base_dir=tmp_path)
    assert checked["status"] == "ok" and checked["hardware_validation"] == "not_established"
    assert checked["quality"]["max_zero_control_effect_nh"] == pytest.approx(0.004)
    assert checked["metrics"]["observed_variation_nh"] == pytest.approx(0.004)
    assert checked["metrics"]["observed_delta_nh"] == baseline["metrics"]["observed_delta_nh"]
    assert checked["metrics"]["observed_minus_predicted_nh"] == pytest.approx(-0.01)
    assert checked["quality"]["zero_controls"][0]["id"] == "reconnect"


def test_large_zero_control_or_unresolved_margin_abstains(tmp_path, prediction):
    spec = sample(tmp_path, prediction, extra=0.049)
    assert observe(prediction, spec, base_dir=tmp_path)["status"] == "ok"
    for shift, reason in [(0.003, "agreement_unresolved"), (-0.012, "zero_control_disagreement")]:
        spec["zero_controls"] = [control(tmp_path, shift)]
        row = observe(prediction, spec, base_dir=tmp_path)
        assert row["status"] == "abstain" and row["metrics"] is None
        assert row["quality"]["reasons"] == [reason]


def test_reuse_of_target_or_control_acquisition_is_rejected(tmp_path, prediction):
    spec = sample(tmp_path, prediction)
    duplicate = {**spec["pairs"][0], "id": "second"}
    with pytest.raises(ValidationError, match="duplicate captures"):
        Observation.model_validate({**spec, "zero_controls": [duplicate]})
    with pytest.raises(ValidationError, match="Duplicate acquisition"):
        Observation.model_validate({**spec, "zero_controls": [control(tmp_path, name="original")]})
    # Both new files have new names, headers and byte hashes but read as the exact same data.
    spec["zero_controls"] = [control(tmp_path, 0.001), control(tmp_path, 0.001, name="copy")]
    with pytest.raises(ValueError, match="identical in-band samples"):
        observe(prediction, spec, base_dir=tmp_path)


def test_small_asymmetric_launch_amplified_by_extraction(tmp_path, prediction):
    spec = sample(tmp_path, prediction)
    # Add opposite, smooth phase perturbations to the reflection terms. The even
    # average is unchanged and the absolute mirror check passes at all frequencies.
    p = tmp_path / "left.s2p"
    text = p.read_text().splitlines()
    values = np.loadtxt(text[2:], comments="!")
    delta = np.pi * values[:, 0] * 0.06e-9 / 25
    values[:, 2] += delta
    values[:, 8] -= delta
    np.savetxt(p, values, header="! directional launch test\n# Hz S RI R 50", comments="")
    spec["pairs"][0]["left"]["sha256"] = hashlib.sha256(p.read_bytes()).hexdigest()
    result = observe(prediction, spec, base_dir=tmp_path)
    q = result["quality"]
    assert q["reasons"] == ["direction_sensitivity"] and result["metrics"] is None
    assert q["pairs"][0]["port_checks"][0]["mirror_error"] < 0.02
    assert q["pairs"][0]["fit_diagnostic"]["direction_change_nh"] > 0.05


def test_cli_never_overwrites_control(tmp_path, prediction, capsys):
    spec = sample(tmp_path, prediction)
    spec["zero_controls"] = [control(tmp_path)]
    forecast = tmp_path / "f.json"
    manifest = tmp_path / "m.json"
    forecast.write_text(json.dumps(prediction), encoding="utf-8")
    manifest.write_text(json.dumps(spec), encoding="utf-8")
    for side in ["left", "right"]:
        target = tmp_path / spec["zero_controls"][0][side]["path"]
        original = target.read_bytes()
        assert main(["loop-observe", str(forecast), str(manifest), "-o", str(target)]) == 2
        assert "distinct paths" in capsys.readouterr().err and target.read_bytes() == original


@pytest.mark.parametrize("problem", ["scenario", "metric", "quantity", "agreement", "identity"])
def test_modified_and_rehashed_prediction_is_still_checked(tmp_path, prediction, problem):
    import copy

    r = copy.deepcopy(prediction)
    row = r["rows"][-1]
    if problem == "scenario":
        row["scenario"]["id"] = "unannounced"
    if problem == "metric":
        row["left"]["metrics"]["value_nh"] = 7.8
    if problem == "quantity":
        row["left"]["metrics"]["quantity"] = "via_section_nh"
    if problem == "agreement":
        row["primary"]["left_minus_right_nh"] = -1.0
    if problem == "identity":
        r["input_pair_sha256"][0] = "c" * 64
    r.pop("result_sha256")
    r["result_sha256"] = digest(r)
    spec = sample(tmp_path, r)
    with pytest.raises(ValueError):
        observe(r, spec, base_dir=tmp_path)
