"""Critical extrema, signed currents, native parity and return attribution."""

from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

from pcbphys import bounce
from pcbphys.bounce.polynomial import extrema, reference, split
from pcbphys.bounce.schema import Waveform
from pcbphys.contract import decode

ROOT = Path(__file__).resolve().parents[1]


def task():
    return decode((ROOT / "examples/bounce/shared.json").read_bytes())


@pytest.mark.parametrize("mode", ["linear", "smoothstep"])
def test_step_extrema_and_reference(mode):
    data = task()
    p = data["ports"]
    p[0]["drive"]["interpolation"] = mode
    p[1]["drive"] = None
    data["network"]["r_mohm"] = np.zeros((3, 3)).tolist()
    report = bounce.solve(data)
    bounce.verify(report)
    q = report["probes"][-1]
    scale = 1.5 if mode == "smoothstep" else 1
    assert q["maximum"]["mv"] == pytest.approx(0.35 * 120 * scale)
    assert q["minimum"]["mv"] == pytest.approx(-0.35 * 120 * scale)
    if mode == "smoothstep":
        assert q["maximum"]["side"] == "interior"
        assert q["maximum"]["time_ns"] == pytest.approx(2.5)
        assert q["reference_current_a"] == pytest.approx(-0.06)
    else:
        assert q["maximum"]["side"] == "right"
        assert q["maximum"]["time_ns"] == 2
        assert q["minimum"]["time_ns"] == 6
    assert report["quality"]["resistive_loss_nj"] == 0
    assert report["status"] == "ok"


def test_quiet_port_attribution_and_staggered_edges():
    data = task()
    before = bounce.solve(data)
    assert before["quality"]["passed"] and before["verdict"] == "fail"
    assert [m["port"] for m in before["markers"]] == ["ADC.GND"]
    port = before["probes"][2]
    assert port["worst"]["time_ns"] == pytest.approx(2.50142855976)
    assert port["worst"]["mv"] == pytest.approx(105.400857138)
    assert sum(p["resistive_mv"] + p["inductive_mv"] for p in port["contributions"]) == pytest.approx(
        port["worst"]["mv"]
    )
    for point in data["ports"][1]["drive"]["points"][1:-1]:
        point["time_ns"] += 1.5
    after = bounce.solve(data)
    assert after["verdict"] == "pass" and after["markers"] == []
    assert after["quality"]["intervals"] == 9
    assert after["probes"][2]["worst"]["mv"] < 65
    assert after["quality"]["energy_balance_relative"] < 1e-12
    assert before["task_sha256"] != after["task_sha256"]


def test_magnetic_energy_for_unfinished_edge():
    data = task()
    for p in data["ports"][:2]:
        p["drive"]["points"] = p["drive"]["points"][:3]
    r = bounce.solve(data)
    stop = np.array([0.12, 0.08, 0])
    assert r["quality"]["stored_change_nj"] == pytest.approx(
        stop @ np.array(data["network"]["l_nh"]) @ stop / 2
    )
    assert r["quality"]["energy_balance_relative"] < 1e-13


def test_polarity_and_inverted_mutual():
    data = task()
    data["network"]["l_nh"] = [[1, 0, -0.4], [0, 1, 0], [-0.4, 0, 1]]
    data["ports"][1]["drive"] = None
    result = bounce.solve(data)
    assert result["probes"][2]["maximum"]["time_ns"] > 6
    assert result["probes"][2]["minimum"]["time_ns"] < 3
    assert result["quality"]["passed"]


def test_linear_one_sided_limit_is_retained():
    data = task()
    data["ports"][1]["drive"] = None
    data["ports"][0]["drive"]["interpolation"] = "linear"
    result = bounce.solve(data)
    peak = result["probes"][2]["maximum"]
    assert peak["side"] == "left" and peak["time_ns"] == 3
    assert peak["mv"] == pytest.approx(42.48)


@pytest.mark.parametrize(
    "key,matrix",
    [
        ("l_nh", [[1, 0, 0], [1, 1, 0], [0, 0, 1]]),
        ("r_mohm", [[1, 2, 0], [2, 1, 0], [0, 0, 1]]),
        ("l_nh", [[0, 0, 0.0001], [0, 0, 0], [0.0001, 0, 0]]),
        ("l_nh", [[1, 0], [0, 1]]),
        ("r_mohm", [[0, 0, 0], [0, float("nan"), 0], [0, 0, 0]]),
    ],
)
def test_invalid_return_network(key, matrix):
    job = task()
    job["network"][key] = matrix
    with pytest.raises(ValueError):
        bounce.solve(job)


@pytest.mark.parametrize(
    "change",
    [
        lambda j: j["ports"][1].update(id="IO1"),
        lambda j: j["network"].update(reference="IO1"),
        lambda j: j["ports"][0]["drive"]["points"][1].update(time_ns=4),
        lambda j: j["ports"][1]["drive"]["points"].pop(),
        lambda j: j.update(ports=j["ports"][2:]),
        lambda j: j.update(core="example.dll"),
    ],
)
def test_invalid_ports(change):
    job = task()
    change(job)
    with pytest.raises(ValueError):
        bounce.solve(job)


def test_edges_outside_model_are_diagnostics_only():
    job = task()
    job["network"]["min_transition_ns"] = 1.1
    r = bounce.solve(job)
    assert r["status"] == r["verdict"] == "abstain"
    assert not r["markers"] and r["quality"]["reasons"]


def test_split_reproduces_smoothstep():
    wave = Waveform.model_validate(task()["ports"][0]["drive"])
    knots = np.unique([0, 1, 2, 2.2, 2.4, 2.9, 3, 5, 6, 7, 8, 10])
    a = split(wave, knots)
    for j in range(2, 6):
        for u in [0, 0.35, 0.91, 1]:
            x = knots[j] - 2 + u * (knots[j + 1] - knots[j])
            assert np.polynomial.polynomial.polyval(u, a[j]) == pytest.approx(0.12 * x * x * (3 - 2 * x))


def test_polynomial_stationary_points():
    p = np.array([[0, 0, 0, 0], [2, 3, 0, 0], [0, 2, -2, 0], [0, 0.48, -1.5, 1], [1, -0.1, 0, -1]])
    x = extrema(p)
    assert x[2, 2:] == pytest.approx([0.5, 0.5])
    assert x[3, 1] == pytest.approx(0.8)
    assert x[3, 3] == pytest.approx(0.2)
    for coeff, values in zip(p, x, strict=True):
        candidates = [
            0,
            1,
            *[
                z.real
                for z in np.polynomial.Polynomial(coeff).deriv().roots()
                if z.imag == 0 and 0 <= z.real <= 1
            ],
        ]
        y = np.polynomial.polynomial.polyval(candidates, coeff)
        assert values[::2] == pytest.approx([y.min(), y.max()])


@pytest.mark.parametrize("count", [1, 2, 5, 12, 32])
def test_native_random_passive_matrix_and_analytic_extrema(native_core, count):
    rng = np.random.default_rng(500 + count)
    b, c = [rng.normal(size=(count, count)) for _ in range(2)]
    r, l = b @ b.T, c @ c.T
    dt = np.exp(rng.uniform(-3, 3, 97))
    a = rng.normal(size=(len(dt), count, 4))
    v, x = native_core.transients.bounce(r, l, dt, a)
    expected = reference(r, l, dt, a)
    np.testing.assert_allclose(v, expected[0], rtol=5e-12, atol=2e-9)
    np.testing.assert_allclose(x, expected[1], rtol=5e-12, atol=5e-9)
    with pytest.raises(ValueError):
        native_core.transients.bounce(-r, l, dt, a)


def test_native_singular_matrix_and_tampering(native_core):
    spec = task()
    spec["network"]["l_nh"] = np.full((3, 3), 0.4).tolist()
    original = deepcopy(spec)
    with native_core.activate():
        report = bounce.solve(spec)
    assert report["backend"] == native_core.identity
    assert spec == original and report["status"] == "ok"
    bounce.verify(report)
    report["probes"][0]["limit_mv"] *= 2
    with pytest.raises(ValueError, match="digest"):
        bounce.verify(report)
