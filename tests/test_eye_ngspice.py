"""Read the archived circuit comparison without requiring a local shared ngspice library."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pytest
from benchmarks.external import eye_spice

from pcbphys.contract import decode, digest
from pcbphys.eye import solve_file
from pcbphys.eye.analysis import eye_code_hash


def test_reference_manifest_and_scope():
    data = decode(eye_spice.OUT.read_bytes())
    assert data["format"] == "pcbphys.eye.ngspice/1"
    assert digest({k: v for k, v in data.items() if k != "result_sha256"}) == data["result_sha256"]
    assert data["solver_code_sha256"] == eye_code_hash()
    driver = Path(eye_spice.__file__).read_bytes().replace(b"\r\n", b"\n")
    assert data["driver_sha256"] == hashlib.sha256(driver).hexdigest()
    engine = Path(eye_spice.__file__).with_name("si_spice.py").read_bytes().replace(b"\r\n", b"\n")
    assert data["engine_sha256"] == hashlib.sha256(engine).hexdigest()
    assert set(data["cases"]) == set(eye_spice.CASES)
    assert "shared nominal" in data["scope"] and "board measurement" in data["scope"]


@pytest.mark.parametrize("name", eye_spice.CASES)
def test_transient_convergence_and_independent_eye_intersection(name):
    data = decode(eye_spice.OUT.read_bytes())["cases"][name]
    report = solve_file(eye_spice.ROOT / "examples/eye" / (name + ".eye"))
    assert data["task_sha256"] == report["provenance"]["input_sha256"]
    assert data["board_sha256"] == report["geometry"]["board_sha256"]
    assert data["mode"] == report["mode"]
    eye_spice.check_levels(data["levels"])
    metrics = eye_spice._metrics(report["eye"]["bits"], np.array(report["eye"]["waveform_v"]))
    for key in ("height_v", "width_ui"):
        assert metrics[key] == pytest.approx(report["metrics"][key], abs=1e-12)
        assert metrics[key] == pytest.approx(data["pcbphys"][key], abs=1e-7)
    for level in data["levels"]:
        assert level["receive_samples_per_period"] == len(report["eye"]["waveform_v"])
        assert level["native_samples"] > 2 * eye_spice.PERIOD_UI * level["pwl_samples_per_ui"]
        assert level["rms_difference_v"] <= level["max_abs_difference_v"]
        for k, err in (("height_v", "height_difference_v"), ("width_ui", "width_difference_ui")):
            assert level[err] == pytest.approx(abs(level["ngspice"][k] - data["pcbphys"][k]), abs=1e-12)


def test_circuit_driver_depends_only_on_sections_source_and_matching():
    report = solve_file(eye_spice.ROOT / "examples/eye/step.eye")
    text, nodes = eye_spice.deck(report, 64)
    assert nodes == ["drive", "a3"]
    assert "Rsrc drive a0 50" in text and "Rload a3 0 50" in text
    assert "T0 a0 0 a1 0 Z0=" in text and "T2 a2 0 a3 0 Z0=" in text
    report["eye"]["waveform_v"] = None
    report["metrics"] = None
    assert eye_spice.deck(report, 64) == (text, nodes)
    report = solve_file(eye_spice.ROOT / "examples/eye/lossy.eye")
    with pytest.raises(ValueError, match="lossless"):
        eye_spice.deck(report, 64)
