"""Check zero-frequency moments without relying on a mesh or a target PCB result."""

from __future__ import annotations

import json
import shutil
from xml.etree import ElementTree as ET

import numpy as np
import pytest
from benchmarks import loop_pulse as pulse


def series_case(delay_s, resistance, inductance_nh, *, full=True):
    """Gaussian current and its analytic derivative, with staggered U/I grids."""
    dt = 1e-12
    t = np.arange(6000) * dt
    tau = 0.15e-9
    signals = {}
    for p, multiplier in ((1, 1), (2, -1)) if full else [(1, 1)]:
        for k, axis in (("it", t + dt / 2), ("ut", t)):
            shift = axis - delay_s
            waveform = np.exp(-0.5 * (shift / tau) ** 2)
            if k == "ut":
                waveform *= 0.5 * (resistance - inductance_nh * 1e-9 * shift / tau**2)
            signals[f"port_{k}_{p}"] = (axis, multiplier * waveform, dt)
    return signals


@pytest.mark.parametrize("full", [True, False])
@pytest.mark.parametrize("delay", [1.5e-9, 3.0e-9, 4.5e-9])
@pytest.mark.parametrize("ohm", [0, 1.3, 47.0])
def test_moment_known_series_with_resistance_and_shift(full, delay, ohm):
    signals = series_case(delay, ohm, 2.3, full=full)
    data = pulse.moment(signals, 6e-9)
    assert data["series_nh"] == pytest.approx(2.3, abs=1e-10)
    assert data["residual_dc_ohm"] == pytest.approx(ohm, abs=1e-10)
    assert data["current_area_ratio"] == pytest.approx(1.0)
    assert pulse.frequencies(signals, pulse.fw.BAND, 6e-9) == pytest.approx(2.3, abs=1e-10)


def test_peak_envelope_uses_negative_peaks_and_clips_display_only():
    t = np.arange(6) * 1e-9
    v = np.array([0, 0, 1, -2, 0.1, -0.2])
    series = pulse.envelope((t, v, 1e-9), 3)
    np.testing.assert_allclose(series, [[0.5, -100], [2.5, 0], [4.5, -20]])
    assert v.min() == -2


def test_moment_vanishing_differential_current():
    case = series_case(2e-9, 0, 1.0)
    case["port_it_2"] = case["port_it_1"]
    with pytest.raises(ArithmeticError, match="vanishing"):
        pulse.moment(case, 6e-9)


def test_moment_tail_contamination_survives_peak_check():
    case = series_case(1.6e-9, 0, 1.0)
    before = pulse.moment(case, 6e-9)
    # A small voltage offset far into the tail changes the first time moment.
    case["port_ut_1"][1][-500:] += 0.02
    after = pulse.moment(case, 6e-9)
    assert abs(before["series_nh"] - after["series_nh"]) > 0.05
    assert pulse.moment(case, 5e-9)["series_nh"] == pytest.approx(before["series_nh"])


@pytest.mark.parametrize(
    "short,tail,matched", [(0.3, 0.3, True), (0.32, 0.3, False), (0.3, 0.306, False)]
)
def test_comparison_keeps_extraction_and_excitation_variations(short, tail, matched):
    a = {"estimates_nh": {"full_moment": 1.3, "early": 1 + tail}}
    b = {"estimates_nh": {"full_moment": 1.0, "early": 1.0}}
    r = pulse.compare(a, b, short)
    assert r["within_repeatability_target"] is matched
    assert r["moment_minus_short_pulse_nh"] == pytest.approx(0.3 - short)
    assert r["max_method_change_nh"] == pytest.approx(abs(tail - 0.3))


@pytest.mark.parametrize(
    "change,reason",
    [
        ("xml", "provenance"),
        ("freq", "time settings"),
        ("clock", "probe clock"),
        ("geometry", "spatial model"),
        ("reference", "provenance"),
        ("pulse", "identity"),
    ],
)
def test_verify_changed_pulse_against_original_geometry(tmp_path, change, reason):
    name = "near2"
    xml = tmp_path / "near2.xml"
    shutil.copyfile(pulse.OUT / xml.name, xml)
    tree = ET.parse(xml)
    path = tmp_path / "near2.json"
    record = json.loads((pulse.OUT / path.name).read_bytes())
    if change == "xml":
        xml.write_bytes(xml.read_bytes() + b"\n")
    elif change == "clock":
        record["probes"]["port_it_1"][0][0] = 0
    elif change == "reference":
        record["original_xml_sha256"] = "0" * 64
    elif change == "pulse":
        record["time_step_s"] *= 1.1
    else:
        if change == "geometry":
            tree.find(".//Metal/Primitives/Cylinder").set("Radius", "0.19")
        else:
            tree.find("FDTD/Excitation").set("fc", "2e9")
        tree.write(xml)
        record["xml_sha256"] = pulse.fw.sha(xml)
    path.write_text(json.dumps(record), encoding="utf-8")
    with pytest.raises(ArithmeticError, match=reason):
        pulse.load(name, tmp_path)
