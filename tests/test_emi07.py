"""Free-space field tests with independent direction, phase and scale checks."""

from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from pcbphys import emi
from pcbphys.contract import decode
from pcbphys.emi.fields import periodic_rms, radiation
from pcbphys.emi.schema import EmiTask

ROOT = Path(__file__).resolve().parents[1] / "examples"


def task():
    return decode((ROOT / "emi/return.json").read_bytes())


def test_periodic_current_against_independent_quadrature():
    data = task()
    drive = emi.from_return(decode((ROOT / "bounce/shared.json").read_bytes()), "IO1")
    assert data["emitters"][0]["drive"] == drive
    wave = EmiTask.model_validate(data).emitters[0].drive.waveform
    harmonic = np.arange(1, 24)
    expected = []
    for h in harmonic:

        def signal(t, h=h):
            u = np.clip(min(t - 2, 7 - t), 0, 1)
            return 0.12 * (3 - 2 * u) * u * u * np.exp(-2j * np.pi * h * t / 10)

        q = quad(signal, 0, 10, points=[2, 3, 6, 7], epsabs=1e-12, complex_func=True)[0]
        expected.append(q * 0.1 * np.sqrt(2))
    np.testing.assert_allclose(periodic_rms(wave, harmonic * 1e8), expected, rtol=1e-10, atol=1e-15)
    with pytest.raises(ValueError, match="driven"):
        emi.from_return(decode((ROOT / "bounce/shared.json").read_bytes()), "ADC.GND")


def test_magnetic_and_electric_fields():
    from benchmarks.external.return_spice import _field

    check = _field()
    assert check["loop_max_relative_error"] < 1e-8
    assert check["element_max_relative_error"] < 1e-8
    report = emi.solve(task())
    emi.verify(report)
    assert report["verdict"] == "risk" and report["compliance"] == "not_assessed"
    assert report["emitters"][0]["vector_area_mm2"] == [0.0, 0.0, 125.0]
    assert len(report["markers"]) == 1 and report["markers"][0]["emitter"] == "IO1"
    assert report["peaks"][1]["screened_uv_m"] < 0.02


@pytest.mark.parametrize("interpolation", ["linear", "smoothstep"])
def test_offset_free_integral_and_large_harmonics(interpolation, native_core):
    data = task()
    wf = data["emitters"][0]["drive"]["waveform"]
    wf["interpolation"] = interpolation
    for p in wf["points"]:
        p["current_a"] = 90000 + 1e-4 * p["current_a"]
    wave = EmiTask.model_validate(data).emitters[0].drive.waveform
    f = 1e8 * np.array([1, 2, 3, 4, 5, 10, 17, 31, 128, 777, 2047, 10000])
    expected = periodic_rms(wave, f)
    assert abs(expected[0]) > 1e-6
    with native_core.activate():
        np.testing.assert_allclose(periodic_rms(wave, f), expected, rtol=1e-9, atol=1e-19)
        for p in wave.points:
            p.current_a = 90000.0
        assert not periodic_rms(wave, f).any()
    assert not periodic_rms(wave, f).any()


def test_edited_validated_task_cannot_bypass_physics_checks():
    job = EmiTask.model_validate(task())
    job.emitters[1].drive.values[0].rms_a = -1.0
    with pytest.raises(ValueError):
        emi.solve(job)


def test_phase_cancellation_and_reversal():
    data = task()
    a = data["emitters"][0]
    b = deepcopy(a)
    b["id"] = "opposite"
    b["vertices_mm"].reverse()
    data["emitters"] = [a, b]
    data["aggregation"] = "coherent"
    r = emi.solve(data)
    assert r["verdict"] == "within_budget"
    assert r["peaks"][0]["rms_uv_m"] < 1e-10
    data["aggregation"] = "upper_bound"
    r = emi.solve(data)
    assert r["verdict"] == "risk" and r["peaks"][0]["bound_uv_m"] > 200


def test_element_distance_and_null():
    path = np.array([[0.0, 0.0, -5.0], [0.0, 0.0, 5.0]])
    f = np.array([2e8])
    v = radiation(path, np.array([20000, 0, 0]), f)
    w = radiation(path, np.array([40000, 0, 0]), f)
    assert np.linalg.norm(v) == pytest.approx(2 * np.linalg.norm(w))
    assert np.linalg.norm(radiation(path, np.array([0, 0, 30000]), f)) == 0


@pytest.mark.parametrize(
    "change",
    [
        lambda t: t["observers"][0].update(at_mm=[5, 0, 5]),
        lambda t: t["emitters"][1]["vertices_mm"][1].__setitem__(2, 150),
        lambda t: t["emitters"][0].update(vertices_mm=[[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 0, 0]]),
    ],
)
def test_model_refusal(change):
    data = task()
    change(data)
    report = emi.solve(data)
    assert report["status"] == report["verdict"] == "abstain"
    assert report["quality"]["reasons"] and not report["peaks"] and not report["markers"]


@pytest.mark.parametrize(
    "change",
    [
        lambda t: t["frequencies_hz"].__setitem__(0, 1.01e8),
        lambda t: t["emitters"][0]["drive"]["waveform"]["points"][-1].update(current_a=0.01),
        lambda t: t["emitters"][0]["vertices_mm"].pop(),
        lambda t: t["emitters"][1]["drive"]["values"].pop(),
        lambda t: t["emitters"][1]["drive"]["values"][0].update(rms_a=-1),
        lambda t: t["observers"][1].update(id="edge"),
        lambda t: t.update(environment="shielded"),
    ],
)
def test_invalid_input(change):
    data = task()
    change(data)
    with pytest.raises(ValueError):
        emi.solve(data)


def test_native_three_dimensional_loop_and_two_observers(native_core):
    data = task()
    data["emitters"][0]["vertices_mm"][1][2] = 0.8
    data["observers"][0]["at_mm"] = [5000, -6000, 4200]
    ref = emi.solve(data)
    with native_core.activate():
        native = emi.solve(data)
    assert native["backend"] == native_core.identity and ref["status"] == native["status"] == "ok"
    for x, y in zip(ref["peaks"], native["peaks"], strict=True):
        for key in x["spectrum"]:
            np.testing.assert_allclose(x["spectrum"][key], y["spectrum"][key], rtol=1e-9, atol=3e-10)
    with pytest.raises(ValueError):
        native_core.transients.radiation(np.zeros((4, 3)), [0, 0, 0], [1e8])
