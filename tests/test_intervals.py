"""Protect cached reports, opposing ports, scaling and the vectorized interval API."""

import json
from pathlib import Path

import numpy as np
import pytest

from pcbphys.cli import main
from pcbphys.enclosure import enclose, enclose_file
from pcbphys.evaluate import solve
from pcbphys.limits import EnclosedNetwork, enclosed_ranges

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def strip():
    j = json.loads((EXAMPLES / "strip.json").read_bytes())
    j["probes"] = []
    j["observations"] = [{"id": "v", "positive": "F+", "negative": "F-"}]
    j["settings"].update(max_edge_mm=5, relative_tolerance=0.2)
    return j


def test_opposite_drives_reliably_include_zero():
    j = strip()
    j["ports"].append({"id": "opp", "positive": "F-", "negative": "F+"})
    j["cases"][0]["currents_a"]["opp"] = 2
    r = enclose(solve(j))
    assert r["status"] == "ok"
    case = r["cases"]["load"]
    assert case["power_interval_w"][0] == 0 <= case["power_interval_w"][1]
    assert case["observation_sign"]["v"] is None
    net = EnclosedNetwork.from_report(r)
    a = np.array([0.0, 1.0, 2.0, -10.0, 1e-5, 1000.0])
    bat = net.batch(np.stack((a, a), axis=1))
    assert np.all(bat.power_interval_w[:, 0] == 0)
    assert not bat.voltage_sign.any()
    assert not bat.voltage_interval_v[0].any() and not bat.power_interval_w[0].any()


def test_tiny_voltage_survives_polarization_square():
    j = strip()
    for p, x in zip(j["contacts"], [0, 15]):
        del p["edge_mm"]
        p.update(mode="uniform", outline_mm=[[x, 0], [x + 5, 0], [x + 5, 6], [x, 6]])
    r = enclose(solve(j))
    spec = {
        "format": "pcbphys.dc.range/1",
        "currents_a": {"drive": [1e-170, 1e-170]},
        "targets": [{"kind": "observation", "id": "v", "limit_v": 1.0947e-173}],
    }
    t = enclosed_ranges(r, spec)["targets"][0]
    expected = 1.724e-8 / 35e-6 * (10 + 10 / 3) / 6 * 1e-170
    a, b = t["worst_abs_interval_v"]
    assert a < expected < b and t["budget"] == "undecided"
    # Power in W has no representation at this scale. Do not claim a zero-width result.
    with pytest.raises(ArithmeticError):
        EnclosedNetwork.from_report(r).batch([[1e-170]])


def test_mutable_arrays_cannot_substitute_another_sheet():
    a = solve(strip())
    old = enclose(a)
    a.solution.domain.sheet_s *= 2
    a.board.sheets["F.Cu"].copper.clear()
    assert enclose(a) == old
    a.board.job.copper[0].outline_mm[0][0] += 0.1
    with pytest.raises(ValueError, match="changed"):
        enclose(a)


def test_source_board_rechecked_if_file_changes(tmp_path):
    original = EXAMPLES / "return_coupon"
    path = tmp_path / "return_coupon.kicad_pcb"
    path.write_bytes((original / path.name).read_bytes())
    j = json.loads((original / "return_coupon.json").read_bytes())
    j["settings"]["levels"] = 1
    a = solve(j, base_dir=tmp_path)
    path.write_bytes(path.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="changed"):
        enclose(a)


def test_vectorized_interval_symmetries_and_drive_outputs(tmp_path):
    r = enclose_file(EXAMPLES / "return_coupon/return_coupon.json")
    net = EnclosedNetwork.from_report(r)
    assert net.columns == (
        ("port", "power"),
        ("port", "analog"),
        ("observation", "remote"),
        ("observation", "local"),
    )
    amps = np.array([[row["currents_a"][k] for k in net.ports] for row in r["cases"].values()])
    b = net.batch(amps)
    for i, row in enumerate(r["cases"].values()):
        np.testing.assert_allclose(b.power_interval_w[i], row["power_interval_w"])
        for k, (_, name) in enumerate(net.columns[2:], start=2):
            np.testing.assert_allclose(b.voltage_interval_v[i, k], row["observation_interval_v"][name])
            assert b.voltage_sign[i, k] == (row["observation_sign"][name] or 0)
            assert (
                b.voltage_width_within_tolerance[i, k] == row["observation_width_within_tolerance"][name]
            )
            spec = {
                "format": "pcbphys.dc.range/1",
                "currents_a": {p: [x, x] for p, x in row["currents_a"].items()},
                "targets": [{"kind": "observation", "id": name}],
            }
            ref = enclosed_ranges(r, spec)["targets"][0]["signed_outer_interval_v"]
            np.testing.assert_allclose(b.voltage_interval_v[i, k], ref, atol=1e-17)
    np.testing.assert_allclose(b.voltage_interval_v, -net.batch(-amps).voltage_interval_v[:, :, ::-1])
    assert not net.upper_ohm.flags.writeable and not net.lower_ohm.flags.writeable
    assert b.voltage_sign[0, 3] == -1 and not b.voltage_width_within_tolerance[0, 3]
    p, q, out = (tmp_path / name for name in ("report", "currents", "output"))
    p.write_text(json.dumps(r), encoding="utf8")
    q.write_text(json.dumps({"ports": net.ports, "currents_a": amps.tolist()}), encoding="utf8")
    args = ["batch", str(p), str(q), "-o", str(out)]
    assert main(args) == 0
    saved = json.loads(out.read_bytes())
    assert saved["format"] == "pcbphys.dc.enclosed-batch/1"
    assert saved["voltage_sign"] == b.voltage_sign.tolist()
    q.write_text(json.dumps({"ports": net.ports[::-1], "currents_a": amps.tolist()}), encoding="utf8")
    assert main(args) == 2


def test_vectorized_input_shape_and_nonfinite():
    net = EnclosedNetwork.from_report(enclose(solve(strip())))
    for x in ([1], [[True]], [[None]], [[0, 1]], [[np.nan]], [[np.inf]]):
        with pytest.raises(ValueError):
            net.batch(x)
    assert net.batch(np.empty((0, 1))).power_interval_w.shape == (0, 2)


def test_kelvin_terminal_error_includes_zero_for_all_currents():
    r = enclose_file(EXAMPLES / "kelvin.json", observations=["terminal"])
    net = EnclosedNetwork.from_report(r)
    assert net.columns[-1] == ("kelvin_error", "terminal")
    res = net.batch([[2], [-2], [0], [100]])
    assert not res.voltage_sign[:, -1].any()
    assert (res.voltage_interval_v[:, -1, 0] <= 0).all() and (
        res.voltage_interval_v[:, -1, 1] >= 0
    ).all()
