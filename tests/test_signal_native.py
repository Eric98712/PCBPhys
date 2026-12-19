"""Independent line limits, full waveform parity, and screened sampling with the shared solver."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import mu_0
from scipy.special import ndtr

from pcbphys.contract import decode, digest
from pcbphys.si import analysis, network, solve_file, time
from pcbphys.si.schema import Edge, Lossless, SiTask, load_task
from pcbphys.stream import Evaluator
from pcbphys.stream.sampling import Window, read_window

EX = Path(__file__).resolve().parents[1] / "examples"
SI = EX / "si"
LOSSLESS = Lossless(model="lossless")
CASES = [
    f"{group}/{p.stem}"
    for group in ("si", "multilayer")
    for p in sorted((EX / group).glob("*.json"))
    if decode(p.read_bytes()).get("format") == "pcbphys.si/1"
]


def ideal(modes=1):
    # 50 ohm, 200 mm/ns, 50 mm. DC continuation and phase are known analytically.
    ones = np.ones(modes)
    return network.Line(50, 0.4, 0.035, ones * 100e-12, ones * 80e-12, ones * 250e-9)


@pytest.mark.parametrize("modes", [1, 2])
def test_analytic_line_dc_phase_step_and_no_mutual_energy(native_core, modes):
    line = ideal(modes)
    job = load_task(SI / ("uniform.json" if modes == 1 else "sampling.json"))
    f = np.linspace(0, 8e9, 257)
    with native_core.activate():
        modal = network.modal_network([line], f, 50, LOSSLESS)
        waves = network.single_ended(modal)
        q = network.inspect_network(waves, True)
        grid = time.time_grid(job.edge, 250)
        data, checks = time.waveforms([line], job, grid, check_wrap=True)
        tdr = time._tdr(data[0], 50)
    expected = np.exp(-2j * np.pi * f * 250e-12)
    np.testing.assert_allclose(waves[:, modes, 0], expected, atol=2e-13, rtol=0)
    np.testing.assert_allclose(waves[:, :modes, 0], 0, atol=5e-14)
    assert q["max_singular_value"] == pytest.approx(1, abs=1e-13)
    assert max(q["reciprocity_max_abs"], q["unitarity_max_abs"]) < 2e-13
    np.testing.assert_allclose(tdr, 50, atol=1e-11, rtol=0)
    np.testing.assert_allclose(
        data[1], ndtr((grid.times_ps - 250) * 1e-12 / grid.sigma_s), atol=2e-8, rtol=0
    )
    assert checks["wrap_change_abs"] < 5e-8
    if modes == 2:
        np.testing.assert_allclose(data[[2, 3, 6, 7]], 0, atol=1e-13)


def test_broadband_rlgc_analytic_dc_and_anchor_outside_sweep(native_core):
    job = load_task(SI / "lossy.json")
    loss = job.loss.model_copy(update={"reference_hz": 2e12, "high_hz": 1e14})
    pair = replace(
        ideal(2),
        cm=np.array([91, 121]) * 1e-12,
        sub=np.array([73, 94]) * 1e-12,
        lm=np.array([315, 230]) * 1e-9,
    )
    hz = np.array([0.0, 1.0, 33.0, 1e6, 1e9, loss.reference_hz])
    expected = network.rlgc(pair, hz, loss)
    with native_core.activate():
        result = network.rlgc(pair, hz, loss)
    for name, atol in (("r_ohm_m", 1e-12), ("l_h_m", 1e-20), ("g_s_m", 1e-14), ("c_f_m", 1e-22)):
        np.testing.assert_allclose(
            [r[name] for r in result], [r[name] for r in expected], rtol=2e-11, atol=atol
        )
    r0 = (1 + loss.return_factor) * loss.rho_ohm_m / (pair.width_mm * pair.thickness_mm * 1e-6)
    lint = r0 * mu_0 * (pair.thickness_mm * 1e-3 / loss.faces) ** 2 / loss.rho_ohm_m / 3
    np.testing.assert_allclose(result[0]["r_ohm_m"], np.eye(2) * r0, rtol=2e-14)
    np.testing.assert_allclose(
        result[0]["l_h_m"], network._matrix(pair.lm) + np.eye(2) * lint, rtol=2e-14
    )
    np.testing.assert_allclose(result[-1]["c_f_m"], network._matrix(pair.cm), rtol=2e-14)
    np.testing.assert_allclose(
        result[-1]["g_s_m"], network._matrix(pair.sub) * 2 * np.pi * hz[-1] * loss.tan_delta, rtol=2e-14
    )


@pytest.mark.parametrize("case", CASES)
def test_full_si_all_official_boards_status_locations_and_waveforms(native_core, case):
    file = EX / (case + ".json")
    ref = solve_file(file)
    with native_core.activate():
        r = solve_file(file)
    assert r["provenance"]["backend"] == native_core.identity
    assert "backend" not in ref["provenance"]
    assert digest({k: v for k, v in r.items() if k != "result_sha256"}) == r["result_sha256"]
    assert r["quality"]["reasons"] == ref["quality"]["reasons"]
    assert r["status"] == ref["status"]
    assert r["quality"].get("coordinates_mm") == ref["quality"].get("coordinates_mm")
    assert r["geometry"] == ref["geometry"]
    if ref["metrics"] is None:
        assert r["metrics"] is None and "sweep" not in r
        return
    assert r["metrics"] == pytest.approx(ref["metrics"], rel=1e-8, abs=1e-9)
    for k in ("s_real", "s_imag"):
        np.testing.assert_allclose(r["sweep"][k], ref["sweep"][k], rtol=0, atol=1e-10)
    for row, before in zip(r["sections"], ref["sections"], strict=True):
        for k in ("c_f_m", "c_vacuum_f_m", "c_substrate_f_m", "z_quasistatic_ohm", "flight_ps"):
            np.testing.assert_allclose(row[k], before[k], atol=1e-17, rtol=2e-9)
        for a, b in zip(row["rlgc"], before["rlgc"], strict=True):
            for name in ("l_h_m", "c_f_m", "r_ohm_m", "g_s_m"):
                np.testing.assert_allclose(a[name], b[name], rtol=2e-8, atol=1e-19)
    if ref["time"] is None:
        assert r["time"] is None
        return
    for key, trace in ref["time"].items():
        if isinstance(trace, list):
            np.testing.assert_allclose(
                r["time"][key], trace, atol=2e-9 if "ohm" in key else 2e-11, rtol=0
            )
    if "loaded_victim" in ref["time"]:
        for key in ("near_v", "far_v"):
            np.testing.assert_allclose(
                r["time"]["loaded_victim"][key], ref["time"]["loaded_victim"][key], atol=1e-11, rtol=0
            )


def test_no_python_numerical_fallback_or_duplicate_transforms(native_core, monkeypatch):
    native_core.clear_cache()
    calls = []
    step = native_core.signal.waveforms

    def count(*args, **kwargs):
        calls.append(1)
        return step(*args, **kwargs)

    def bypassed(*args, **kwargs):
        pytest.fail("reference solver reached")

    monkeypatch.setattr(native_core.signal, "waveforms", count)
    for module, names in (
        (network, ["_project", "_matrix", "distributed", "modal_section"]),
        (time, ["irfft", "_transfer", "_integrate", "loaded_victim"]),
        (np.linalg, ["eigvalsh"]),
    ):
        for name in names:
            monkeypatch.setattr(module, name, bypassed)
    with native_core.activate():
        e = Evaluator(EX)
        request = {
            "id": "sense",
            "path": "si/sampling.json",
            "sampling_windows": [{"id": "a", "port": "far", "start_ps": 1950.1, "stop_ps": 2050.2}],
        }
        row = e.evaluate(request)
        assert row["status"] == "ok", row
        assert len(calls) == 3
        request["sampling_windows"][0]["stop_ps"] = 2150
        assert e.evaluate(request)["status"] == "ok"
        assert len(calls) == 3 and e.waveform_hits == 1
        assert solve_file(SI / "lossy.json")["status"] == "ok"


@pytest.mark.parametrize("ports", [2, 4])
def test_arbitrary_complex_power_matrix_no_symmetry_assumed(native_core, ports):
    rng = np.random.default_rng(14)
    shape = (23, ports, ports)
    s = rng.normal(size=shape) + 1j * rng.normal(size=shape)
    s[0] = np.eye(ports)
    s[1] = 0
    s[2] = np.ones((ports, ports))
    for raw in (s, s[:1], s[1:2], s[2:3], s[::-2]):
        for lossless in (True, False):
            reference = network.inspect_network(raw, lossless)
            with native_core.activate():
                out = network.inspect_network(raw, lossless)
            if not lossless:
                assert out.pop("unitarity_max_abs") is reference.pop("unitarity_max_abs") is None
            assert out == pytest.approx(reference, abs=1e-13, rel=1e-13)
    with native_core.activate(), pytest.raises(ValueError):
        network.inspect_network(np.full(shape, np.nan), True)


@pytest.mark.parametrize("post", [600.0, 1060.0, 2200.0, 3187.0, 7500.0, 24125.0, 51200.0])
def test_fast_len_and_wrap_grids_match_scipy(native_core, post):
    edge = Edge(rise_ps=100, incident_v=1, window_ps=post)
    ref = time.time_grid(edge, 100)
    with native_core.activate():
        fast = time.time_grid(edge, 100)
    assert ref.nfft == fast.nfft
    np.testing.assert_array_equal(ref.times_ps, fast.times_ps)
    assert fast.sigma_s == pytest.approx(ref.sigma_s, rel=1e-14, abs=0)


def test_odd_half_period_and_lossy_pair_phase(native_core):
    job = load_task(SI / "sampling.json")
    data = job.model_dump()
    data["loss"] = load_task(SI / "lossy.json").loss.model_dump()
    data["edge"].update(rise_ps=120, window_ps=4250, incident_v=3.3)
    job = SiTask.model_validate(data)
    model = analysis.prepare(job, analysis.geometry(job, SI))
    g = time.time_grid(job.edge, max(model.delays))
    assert (g.nfft // 2) % 2
    ref, q = time.waveforms(model.lines, job, g, check_wrap=True)
    with native_core.activate():
        out, checks = time.waveforms(model.lines, job, g, check_wrap=True)
    np.testing.assert_allclose(ref, out, rtol=0, atol=1e-12)
    assert checks == pytest.approx(q, rel=2e-12, abs=5e-13)


def test_tdr_poles_and_rejected_window(native_core):
    rho = np.array([-0.9999999999, -1.0, 0, 0.5, 1.0 - 1e-9, 1.0, 1.5])
    with native_core.activate():
        assert time._tdr(rho, 50) == [None, None, 50.0, 150.0, None, None, None]
        with pytest.raises(ArithmeticError, match="round trip"):
            time.time_grid(Edge(rise_ps=100, incident_v=1, window_ps=200), 100)
        with pytest.raises(ArithmeticError, match="32768"):
            time.time_grid(Edge(rise_ps=100, incident_v=1), 1e6)


def test_nonuniform_closed_windows_extrema_sign_budget_and_decimation(native_core):
    rng = np.random.default_rng(327)
    for n in (1, 2, 3, 4, 11, 32, 127):
        t = np.cumsum(rng.uniform(0.001, 200, n))
        signal = rng.normal(size=n)
        if n > 2:
            signal[:2] = [10, -10]
        traces = [t, signal, signal * 0.997, signal - 0.03, 0.005]
        a, b = sorted(rng.uniform(t[0], t[-1], 2))
        for lo, hi in ((t[0], t[-1]), (t[0], t[0]), (t[-1], t[-1]), (a, b), (a, a)):
            w = Window(id="w", port="near", start_ps=lo, stop_ps=hi, limit_v=1)
            ref = read_window(*traces, w)
            with native_core.activate():
                fast = read_window(*traces, w)
            assert fast["changes"] == pytest.approx(ref.pop("changes"), abs=1e-13)
            del fast["changes"]
            assert fast == pytest.approx(ref, abs=1e-12)
