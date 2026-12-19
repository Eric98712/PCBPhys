"""Periodic NRZ independent checks in time, including fractional delay and later bounces."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import c
from scipy.special import ndtr, ndtri

from pcbphys.eye import EyeTask, load_task, solve, solve_file
from pcbphys.eye.signal import coarsen, make_drive, measure, prbs7
from pcbphys.si.analysis import geometry, prepare
from pcbphys.si.network import Line, modal_network, single_ended
from pcbphys.si.schema import Lossless

EX = Path(__file__).resolve().parents[1] / "examples/eye"


def _raw(name):
    return json.loads((EX / (name + ".eye")).read_bytes())


def _gaussian_bits(bits, t_ui, rise_ui):
    """Direct pulse integral, without FFT or frequency bins. Include adjacent periods."""
    sigma = rise_ui / (2 * ndtri(0.9))
    k = np.floor(t_ui).astype(int)
    value = np.zeros_like(t_ui)
    radius = int(np.ceil(9 * sigma + 1))
    for delta in range(-radius, radius + 1):
        start = k + delta
        pulse = ndtr((t_ui - start) / sigma) - ndtr((t_ui - start - 1) / sigma)
        value += (bits[start % len(bits)] - 0.5) * pulse
    return value


def _line(z, length):
    cap = 2.0 / (z * c)
    return Line(length, 0.35, 0.035, np.array([cap]), np.array([cap]), np.array([cap * z**2]))


def test_prbs_is_maximum_length_and_nonzero_dc_is_retained():
    bits = prbs7()
    assert len(bits) == 127 and int(bits.sum()) == 64
    np.testing.assert_array_equal(np.roll(bits, -7), np.roll(bits, -6) ^ bits)
    assert len({tuple(np.roll(bits, start)[:7]) for start in range(127)}) == 127
    assert tuple(bits[:7]) == (1,) * 7
    drive = make_drive(load_task(EX / "step.eye"))
    assert drive.coefficients[0].real == pytest.approx(0.5 / 127)
    assert np.max(abs(drive.coefficients[127::127])) == 0


@pytest.mark.parametrize("rise_ps", [25.0, 70.0, 260.0, 480.0])
@pytest.mark.parametrize("attenuation", [0.37, 1.0])
def test_analytic_gaussian_pulses_delay_and_attenuation(rise_ps, attenuation):
    raw = _raw("control")
    raw["channel"]["edge"]["rise_ps"] = rise_ps
    job = EyeTask.model_validate(raw)
    drive = make_drive(job)
    delay_ps = 719.175
    h = attenuation * np.exp(-2j * np.pi * drive.frequency_hz * delay_ps * 1e-12)
    for ref in [delay_ps, 0.0, delay_ps + 0.321 * job.ui_ps]:
        y = drive.period(h, ref)
        t_ui = np.arange(len(y)) / drive.samples_per_ui + (ref - delay_ps) / job.ui_ps
        expected = attenuation * _gaussian_bits(drive.bits, t_ui, rise_ps / job.ui_ps)
        assert np.max(abs(y - expected)) < drive.tail_abs
        assert np.mean(y) == pytest.approx(attenuation * 0.5 / 127, abs=1e-13)
        np.testing.assert_allclose(y, expected, rtol=0, atol=3e-8)
    if rise_ps == 25:
        metrics = measure(drive.period(h, delay_ps), drive.bits, job.ui_ps)
        assert metrics["height_v"] == pytest.approx(attenuation, abs=3e-8)
        assert metrics["width_ui"] == pytest.approx(1, abs=1e-7)


@pytest.mark.parametrize("impedance", [32.0, 50.0, 95.0])
def test_uniform_line_eye_against_time_domain_echo_series(impedance):
    job = load_task(EX / "step.eye")
    drive = make_drive(job)
    line = _line(impedance, 42.57)
    matched = Lossless(model="lossless")
    transfer = modal_network([line], drive.frequency_hz, 50, matched)[1][:, 0]
    delay = 2 * line.length_mm * 1e9 / c
    actual = drive.period(transfer, delay)
    gamma = (impedance - 50) / (impedance + 50)
    t = np.arange(len(actual)) / drive.samples_per_ui
    expected = np.zeros_like(t)
    for k in range(13):
        pulses = _gaussian_bits(
            drive.bits, t - 2 * k * delay / job.ui_ps, job.channel.edge.rise_ps / job.ui_ps
        )
        expected += (1 - gamma**2) * gamma ** (2 * k) * pulses
    np.testing.assert_allclose(actual, expected, rtol=0, atol=3e-8)
    measured = measure(actual, drive.bits, job.ui_ps)
    analytic = measure(expected, drive.bits, job.ui_ps)
    assert measured["height_v"] == pytest.approx(analytic["height_v"], abs=6e-8)
    assert measured["width_ui"] == pytest.approx(analytic["width_ui"], abs=6e-8)


def test_center_threshold_and_signed_height_are_separate_metrics():
    bits = np.array([0, 1])
    period = np.array([-0.25, -0.5, -0.5, -0.25, 0.25, 0.5, 0.5, 0.25])
    m = measure(period, bits, 120.0)
    assert m["height_v"] == 1.0
    assert m["sample_margin_v"] == 0.5
    assert m["width_ui"] == 0.875
    assert m["left_ui"] == -0.5 and m["right_ui"] == 0.375
    assert m["width_ps"] == 105.0
    # Both nominal samples can be above zero while the binary-level gap is positive.
    biased = measure(period + 0.65, bits, 120.0)
    assert biased["height_v"] == pytest.approx(1.0)
    assert biased["width_ui"] == 0
    assert biased["left_ui"] is None and biased["right_ui"] is None
    assert biased["sample_margin_v"] == pytest.approx(-0.15)
    assert biased["bits_outside_decision_at_sample"] == 1
    inverted = measure(-period, bits, 120.0)
    assert inverted["height_v"] == 0 and inverted["signed_height_v"] == -1
    assert inverted["width_ui"] == 0
    assert inverted["bits_outside_decision_at_sample"] == 2


def test_first_crossing_per_trajectory_uses_nearest_ringing_event():
    bits = np.array([1, 1, 0])
    # A dip between two valid high intervals determines the opening.
    a = np.array([0, 1, 1, 1, 1, -1, 1, 1.0])
    b = np.array([1, 1, 1, 1, 0.1, -0.9, 1, 1.0])
    c = -np.ones_like(a)
    m = measure(np.concatenate((a, b, c)), bits, 200.0)
    assert m["left_ui"] == -0.5
    assert m["right_ui"] == pytest.approx(0.1 / 8)
    assert m["width_ui"] == pytest.approx(0.5125)


def test_coarsening_uses_both_phases_and_periodic_interpolation():
    x = np.array([10.0, 2.0, 3.0, 6.0, 8.0, 5.0])
    np.testing.assert_allclose(coarsen(x, 0), [10, 6.5, 3, 5.5, 8, 9])
    np.testing.assert_allclose(coarsen(x, 1), [3.5, 2, 4, 6, 5.5, 5])
    with pytest.raises(ValueError):
        measure(x, np.array([1, 0]), 200.0)


@pytest.mark.parametrize("name", ["surface-4", "buried-6"])
def test_differential_eye_matches_antiphase_excitation_of_physical_ports(name):
    task = load_task(EX / (name + ".eye"))
    result = solve(task, base_dir=EX)
    model = prepare(task.channel, geometry(task.channel, EX))
    drive = make_drive(task)
    modes = modal_network(model.lines, drive.frequency_hz, task.channel.reference_ohm, task.channel.loss)
    matrix = single_ended(modes)
    physical = matrix @ np.array([0.5, -0.5, 0.0, 0.0])
    difference = physical[:, 2] - physical[:, 3]
    np.testing.assert_allclose(difference, modes[1][:, 1], rtol=0, atol=3e-16)
    assert result["mode"] == "differential" and result["reference_impedance_ohm"] == 100.0
    eye = result["eye"]
    assert eye["advance_ps"] == pytest.approx(model.delays[1])
    np.testing.assert_allclose(
        eye["waveform_v"],
        task.channel.edge.incident_v * drive.period(difference, model.delays[1]),
        rtol=0,
        atol=1e-13,
    )


def test_model_uses_exact_harmonics_not_coarse_display_sweep():
    raw = _raw("step")
    ref = solve(raw, base_dir=EX)
    raw["channel"]["sweep"] = {"stop_hz": 1e6, "points": 2}
    other = solve(raw, base_dir=EX)
    assert ref["eye"] == other["eye"] and ref["metrics"] == other["metrics"]
    assert ref["quality"]["highest_model_frequency_hz"] > 30e9
    assert ref["quality"]["frequency_bins_including_dc"] == 799
    assert ref["eye"]["harmonic_spacing_hz"] == pytest.approx(5e9 / 127)
    assert ref["provenance"]["input_sha256"] != other["provenance"]["input_sha256"]


def test_refinement_and_amplitude_scaling_are_physical():
    raw = _raw("lossy")
    a = solve(raw)
    raw["samples_per_ui"] = 512
    raw["channel"]["edge"]["incident_v"] = 0.72
    b = solve(raw)
    assert a["status"] == b["status"] == "ok"
    assert b["eye"]["samples_per_ui"] == 2 * a["eye"]["samples_per_ui"]
    np.testing.assert_allclose(
        np.array(a["eye"]["waveform_v"]) * 0.72, b["eye"]["waveform_v"][::2], rtol=0, atol=1e-13
    )
    assert b["metrics"]["height_v"] == pytest.approx(0.72 * a["metrics"]["height_v"], abs=1e-13)
    assert b["metrics"]["width_ui"] == pytest.approx(a["metrics"]["width_ui"], abs=2e-5)
    assert b["quality"]["dc_transmission"] < 1.0
    assert b["quality"]["period_mean_v"] == pytest.approx(0.72 * b["quality"]["dc_transmission"] / 254)
    assert set(b["quality"]["sensitivity"]) == {
        "mesh",
        "extent",
        "lower_band",
        "sampling_0",
        "sampling_1",
    }


def test_open_and_closed_examples():
    opened = solve_file(EX / "control.eye")
    narrow = solve_file(EX / "step.eye")
    closed = solve_file(EX / "closed.eye")
    assert opened["metrics"]["height_v"] > narrow["metrics"]["height_v"] + 0.07
    assert opened["metrics"]["width_ui"] > narrow["metrics"]["width_ui"]
    assert closed["status"] == "ok" and closed["verdict"] == "fail"
    assert closed["metrics"]["height_v"] == closed["metrics"]["width_ui"] == 0
    assert closed["metrics"]["signed_height_v"] < -0.01
    assert closed["metrics"]["bits_outside_decision_at_sample"] == 4
