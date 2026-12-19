"""Checks outside the implementation's cascade and FFT formulation."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import c, mu_0
from scipy.linalg import expm
from scipy.special import ndtr, ndtri

from pcbphys.si import solve
from pcbphys.si.analysis import geometry, prepare
from pcbphys.si.export import accepted_arrays
from pcbphys.si.network import (
    Line,
    _eps_ratio,
    _internal,
    inspect_network,
    modal_network,
    rlgc,
    single_ended,
)
from pcbphys.si.schema import Edge, Lossless, SiTask
from pcbphys.si.time import loaded_victim, time_grid, waveforms

EX = Path(__file__).resolve().parents[1] / "examples/si"
IDEAL = Lossless(model="lossless")


def job(name):
    return json.loads((EX / (name + ".json")).read_bytes())


def _line(z, er, length):
    cap = np.atleast_1d(np.sqrt(er) / (np.array(z) * c))
    return Line(length, 0.2, 0.035, cap, cap * 0.8, cap * np.array(z) ** 2)


def _independent(lines, f, zref, loss):
    """Direct terminal equations in conductor coordinates, no modal cascade."""
    n = lines[0].cm.size
    eye = np.eye(n)
    zero = np.zeros((n, n))
    transfer = np.eye(2 * n, dtype=complex)
    for line in lines:
        params = rlgc(line, np.array([f], float), loss)[0]
        z = np.array(params["r_ohm_m"]) + 2j * np.pi * f * np.array(params["l_h_m"])
        y = np.array(params["g_s_m"]) + 2j * np.pi * f * np.array(params["c_f_m"])
        op = np.block([[zero, z / zref], [y * zref, zero]])
        transfer = transfer @ expm(op * line.length_mm * 1e-3)
    forward = np.vstack([eye, eye])
    backward = np.vstack([eye, -eye])
    return np.linalg.solve(
        np.hstack([backward, -transfer @ forward]), np.hstack([-forward, transfer @ backward])
    )


@pytest.mark.parametrize("lossy", [True, False])
@pytest.mark.parametrize("pair", [True, False])
def test_physical_state_exponential_and_reversal(lossy, pair):
    loss = SiTask.model_validate(job("lossy")).loss if lossy else IDEAL
    lines = (
        [
            _line([63, 41], [3.4, 3.0], 14),
            _line([84, 49], [3.3, 2.98], 28),
            _line([56, 30], [3.74, 2.82], 7),
        ]
        if pair
        else [_line(32, 3.2, 25), _line(57.0, 2.6, 33), _line(95.0, 3, 18)]
    )
    f = np.array([0.0, 1e-6, 1e4, 1.123e6, 2e8, 1.09e9, 8e9])
    s = single_ended(modal_network(lines, f, 47.0, loss))
    np.testing.assert_allclose(s, [_independent(lines, hz, 47.0, loss) for hz in f], rtol=0, atol=2e-12)
    rev = single_ended(modal_network(lines[::-1], f, 47.0, loss))
    idx = [2, 3, 0, 1] if pair else [1, 0]
    np.testing.assert_allclose(s, rev[:, idx, :][:, :, idx], rtol=0, atol=3e-13)
    checks = inspect_network(s, not lossy)
    assert checks["max_singular_value"] < 1 + 1e-12
    assert checks["reciprocity_max_abs"] < 1e-13
    if not lossy:
        assert checks["unitarity_max_abs"] < 1e-12
    assert abs(s[-1, 0, 0] - s[-1, len(idx) // 2, len(idx) // 2]) > 0.01


def test_uniform_matched_and_quarter_wave():
    line = _line(50.0, 4.0, 50.0)
    f = np.linspace(0, 5e9, 1051)
    s = single_ended(modal_network([line], f, 50.0, IDEAL))
    np.testing.assert_allclose(s[:, 0, 0], 0, atol=1e-14)
    np.testing.assert_allclose(s[:, 1, 0], np.exp(-2j * np.pi * f * (0.1 / c)), rtol=0, atol=1e-14)
    high = _line(100.0, 4.0, 50.0)
    quarter = single_ended(modal_network([high], np.array([c / 0.4]), 50.0, IDEAL))
    assert quarter[0, 0, 0] == pytest.approx(0.6)
    assert quarter[0, 1, 0] == pytest.approx(-0.8j)
    stages = [replace(high, length_mm=1.0)] * 50
    np.testing.assert_allclose(
        single_ended(modal_network(stages, f, 50.0, IDEAL)),
        single_ended(modal_network([high], f, 50.0, IDEAL)),
        rtol=0,
        atol=5e-14,
    )


def test_dc_loss_law_anchor_skin_and_deep_attenuation():
    spec = SiTask.model_validate(job("lossy"))
    loss = spec.loss
    dielectric = _eps_ratio(np.array([0.0, 1e9, 1e15]), loss)
    assert dielectric[1] == pytest.approx(1 - 1j * 0.015)
    assert dielectric[0].real > dielectric[1].real > dielectric[2].real
    freq = np.array([0.0, 1e-9, 1e6, 1e9, 10e9])
    w, t = 4e-4, 35e-6
    zi, li = _internal(freq, w, t, loss)
    assert zi[0] == pytest.approx(loss.rho_ohm_m * 1.5 / (w * t))
    assert zi[1].imag / (2 * np.pi * freq[1]) == pytest.approx(li, rel=1e-10)
    assert zi[-1] == pytest.approx(
        (1 + 1j) * 1.5 * np.sqrt(np.pi * freq[-1] * loss.rho_ohm_m * mu_0) / w
    )
    assert np.all(np.diff(zi.real) >= 0)
    line = _line(55, 3.6, 100.0)
    s = single_ended(modal_network([line], freq, 50.0, loss))
    rseries = loss.rho_ohm_m * 1.5 * 0.1 / (0.2e-3 * 35e-6)
    np.testing.assert_allclose(s[0, 0], [rseries / (100 + rseries), 100 / (100 + rseries)], rtol=1e-13)
    verylong = single_ended(
        modal_network([replace(line, length_mm=100000)], np.array([100e9]), 50.0, loss)
    )
    assert np.all(np.isfinite(verylong)) and abs(verylong[0, 1, 0]) < 1e-200


def test_group_delay_and_port_order():
    data = job("uniform")
    first = solve(data)
    z = first["sections"][0]["z_quasistatic_ohm"][0]
    data["reference_ohm"] = z
    result = solve(data)
    accepted_arrays(result)
    np.testing.assert_allclose(
        result["sweep"]["through_group_delay_ps"], result["metrics"]["max_flight_ps"], atol=1e-8
    )
    assert result["metrics"]["max_reflected_fraction"] < 1e-13
    np.testing.assert_allclose(result["time"]["tdr_ohm"], z, rtol=1e-13)


@pytest.mark.parametrize("z", [28.0, 50.0, 90.0])
def test_gaussian_step_against_multiple_bounce_series(z):
    task = SiTask.model_validate(job("uniform"))
    edge = Edge(rise_ps=70.0, incident_v=1.0)
    line = _line(z, 3.75, 50.0)
    delay = float(line.delay_ps[0])
    grid = time_grid(edge, delay)
    waves, q = waveforms([line], task, grid, check_wrap=True)
    rho = (z - 50) / (z + 50)

    def shift(k):
        return ndtr((grid.times_ps - k * delay) * 2 * ndtri(0.9) / edge.rise_ps)

    reflected = rho * shift(0)
    transmitted = np.zeros_like(reflected)
    for k in range(12):
        transmitted += (1 - rho**2) * rho ** (2 * k) * shift(2 * k + 1)
        reflected -= (1 - rho**2) * rho ** (2 * k + 1) * shift(2 * k + 2)
    np.testing.assert_allclose(waves[0], reflected, atol=2e-8, rtol=0)
    np.testing.assert_allclose(waves[1], transmitted, atol=2e-8, rtol=0)
    assert q["wrap_change_abs"] < 1e-7


def test_zero_fext_requires_geometric_mean_matching_for_equal_velocity():
    line = _line([80.0, 40.0], [4.0, 4.0], 40.0)
    freq = np.linspace(0, 2e9, 85)
    s = single_ended(modal_network([line], freq, np.sqrt(80 * 40), IDEAL))
    assert np.max(abs(s[:, 3, 0])) < 1e-14
    assert np.max(abs(s[:, 1, 0])) > 0.2
    unmatched = single_ended(modal_network([line], freq, 50, IDEAL))
    assert np.max(abs(unmatched[:, 3, 0])) > 0.01


def test_coupled_loaded_vs_independent_four_port_closure():
    task = SiTask.model_validate(job("sampling"))
    model = prepare(task, geometry(task, EX))
    f = np.linspace(0, 6e9, 41)
    modal = modal_network(model.lines, f, 50, task.loss)
    s = single_ended(modal)
    h = loaded_victim(modal, f, 50, task.victim)
    for idx, hz in enumerate(f):
        y = 1e-6 + 2j * np.pi * hz * 5e-12
        gamma = np.diag([0, 0, 0, (1 - 50 * y) / (1 + 50 * y)])
        ix = np.eye(4)
        reflected = np.linalg.solve(ix - s[idx] @ gamma, s[idx, :, 0])
        np.testing.assert_allclose(h[:, idx], ((ix + gamma) @ reflected)[[1, 3]], rtol=0, atol=5e-14)
    result = solve(task, base_dir=EX)
    standard = solve(job("pair"), base_dir=EX)
    assert result["sweep"] == standard["sweep"]
    assert result["metrics"]["loaded_far_peak_v"] == pytest.approx(0.04792, abs=0.0002)
    assert result["time"]["loaded_victim"]["signed_peaks"]["far"]["voltage_v"] < 0


def test_matched_victim_is_identical_and_high_impedance_abstains():
    data = job("sampling")
    data["victim"]["far"] = data["victim"]["near"].copy()
    result = solve(data, base_dir=EX)
    assert result["status"] == "ok"
    for wave, side in [("next_v", "near_v"), ("fext_v", "far_v")]:
        np.testing.assert_allclose(
            result["time"][wave], result["time"]["loaded_victim"][side], atol=1e-15
        )
    for side in ["near", "far"]:
        data["victim"][side]["resistance_ohm"] = 1e8
    unresolved = solve(data, base_dir=EX)
    assert unresolved["status"] == "abstain"
    assert "victim_window_too_short" in unresolved["quality"]["reasons"]


def test_shifted_grid_detects_peak_between_old_samples():
    report = solve(job("pair"), base_dir=EX)
    t = report["quality"]["time"]
    assert t["samples_per_rise"] == 64 and t["dt_ps"] == pytest.approx(280 / 64)
    samples = np.abs(report["time"]["fext_v"])
    actual = report["metrics"]["fext_peak_v"]
    assert actual == samples.max()
    assert actual - samples[::4].max() > 0.00010
    sensitivity = actual - min(samples[::2].max(), samples[1::2].max())
    assert 0 < sensitivity < 0.00003
    assert t["peak_sampling_changes"]["fext_peak_v"] == pytest.approx(sensitivity)
    assert report["metric_changes"]["fext_peak_v"] >= sensitivity
