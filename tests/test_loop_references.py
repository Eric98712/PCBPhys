"""Reference extraction checks independent of the PCB design solver."""

from __future__ import annotations

import json
import shutil
from xml.etree import ElementTree as ET

import numpy as np
import pytest
from benchmarks import loop_fullwave as fw
from benchmarks import loop_vna


def test_recover_symmetric_two_port_with_nonzero_second_incident_wave():
    f = fw.FREQ
    # A true series inductor has S11=Z/(2R+Z), S21=1-S11.
    z = 2j * np.pi * f * 1.7e-9
    r = z / (100 + z)
    t = 1 - r
    a = np.exp(-2j * np.pi * f * 0.2e-9)
    c = 0.015j * a
    b = r * a + t * c
    d = t * a + r * c
    data = {
        "port_ut_1": (a + b) / 2,
        "port_ut_2": (c + d) / 2,
        "port_it_1": (a - b) / 100,
        "port_it_2": (c - d) / 100,
    }
    np.testing.assert_allclose(fw.odd(data), z / 2, atol=1e-12)
    recovered = fw.scattering(data)
    assert recovered["max_a2_over_a1"] == pytest.approx(0.015)
    for name, target in [("s11", r), ("s21", t)]:
        real, imag = np.asarray(recovered[name]).T
        np.testing.assert_allclose(real + 1j * imag, target, atol=1e-12)
    assert fw.intercept(fw._series(fw.odd(data), f)) == pytest.approx(1.7)


def test_transform_uses_distinct_yee_times_and_sample_intervals():
    t = np.arange(160) * 2.0e-12
    tau = 1.3e-13
    signal = np.zeros(len(t))
    signal[100] = 1.0
    probes = {"u": (t, signal, 2e-12), "i": (t + tau, signal, 2e-12)}
    s = 2j * np.pi * fw.FREQ
    d = fw.transform(probes, s)
    np.testing.assert_allclose(d["u"], np.exp(-s * t[100]) * 2e-12, atol=1e-24)
    np.testing.assert_allclose(d["i"] / d["u"], np.exp(-s * tau), atol=1e-14, rtol=1e-14)
    with pytest.raises(ArithmeticError, match="degenerate"):
        fw.odd({"port_it_1": np.zeros(3), "port_ut_1": np.ones(3)})


@pytest.mark.parametrize(
    "change,reason",
    [
        ("xml_hash", "provenance"),
        ("source_hash", "provenance"),
        ("bad_clock", "sampling"),
        ("offset", "Yee offsets"),
        ("wrong_end", "end time"),
        ("sign", "probe sign"),
        ("barrel", "post coordinates"),
        ("antipad", "antipad"),
        ("pad", "pad polygon"),
        ("plane", "plane dimensions"),
    ],
)
def test_reference_integrity_even_when_geometry_is_rehashed(tmp_path, change, reason):
    name = "near2"
    base = fw.REF / "via-fdtd"
    xml = tmp_path / (name + ".xml")
    shutil.copyfile(base / xml.name, xml)
    path = tmp_path / (name + ".json")
    record = json.loads((base / path.name).read_bytes())
    if change == "xml_hash":
        xml.write_bytes(xml.read_bytes() + b"\n")
    elif change == "source_hash":
        record["script_sha256"] = "1" * 64
    elif change == "bad_clock":
        record["probes"]["port_it_1"][21][0] += 0.1 * record["time_step_s"]
    elif change == "offset":
        for row in record["probes"]["port_it_1"]:
            row[0] -= record["time_step_s"] / 2
    elif change == "wrong_end":
        record["iterations"] -= 1
    else:
        tree = ET.parse(xml)
        elem, key, value = {
            "sign": (".//ProbeBox[@Name='port_it_2']", "Weight", "1"),
            "barrel": (".//Metal/Primitives/Cylinder/P2", "Z", "1.3"),
            "antipad": (".//Material/Primitives/Cylinder", "Priority", "1"),
            "pad": (".//Metal/Primitives/Polygon/Vertex", "X1", "0.44"),
            "plane": (".//Metal/Primitives/Box/P1", "Y", "-5.0"),
        }[change]
        tree.find(elem).set(key, value)
        tree.write(xml)
        record["xml_sha256"] = fw.sha(xml)
    path.write_text(json.dumps(record), encoding="utf-8")
    with pytest.raises(ArithmeticError, match=reason):
        fw.read_case(tmp_path, name, via=True)


def test_full_versus_half_domain_and_actual_slot_change():
    half = fw.slot_case("base2")
    full = fw.slot_case("two_port")
    short = fw.slot_case("short_slot")
    assert full["solid"]["stop"] == half["slot"]["stop"] == "time_cap"
    assert full["excess_nh"] == pytest.approx(half["excess_nh"], abs=0.0001)
    assert 1.1 < short["excess_nh"] < 1.2 < half["excess_nh"] < 1.95
    assert full["max_window_change_nh"] < 0.001
    assert full["slot_two_port"]["max_a2_over_a1"] < 0.05


def test_via_change_uses_matching_launch_and_suppresses_cavity():
    data = fw.via_series(2)
    row = data["cases"]["near"]
    assert np.ptp(list(row["rejected_rectangular_window_nh"].values())) > 1
    assert np.ptp(list(row["estimates_nh"].values())) < 0.01
    assert row["total_path_nh"] > 3 * row["fast_barrel_nh"]
    for change in data["changes"].values():
        assert change["stable_extraction"] and change["same_sign"]
        assert change["fdtd_delta_nh"] > 0
    # Agreement on direction need not imply accurate magnitude.
    assert abs(data["changes"]["near-skew"]["barrel_relative_difference"]) > 0.1


def test_stepped_holdout_keeps_copper_geometry_and_board_identity():
    r = fw.coupon_case("thick2")
    assert r["stable_extraction"]
    assert r["slot"]["geometry"]["copper_mm"] == 0.035
    assert r["slot"]["board_sha256"] != r["solid"]["board_sha256"]
    assert r["slot"]["geometry"]["port_offset_mm"] == 25
    assert 0.07 < r["fast_relative_difference"] < 0.15


def test_matched_line_low_band_reference_scale_and_ambiguous_phase():
    f = loop_vna.FREQ
    ctl = loop_vna._synthetic(f)
    for key in ("odd_ps", "forward_ps", "chain_ps"):
        assert ctl[key] == pytest.approx(30.0, abs=1e-5)
    ideal = np.tile((1 - np.eye(2)).astype(complex), (len(f), 1, 1))
    with pytest.raises(ArithmeticError, match="eigenphase"):
        loop_vna._line_methods(f, ideal, ideal, f, 0.005)
    with pytest.raises(ArithmeticError, match="transmission"):
        loop_vna._chain(np.zeros_like(ideal))


def test_held_out_vna_lines_expose_method_dependence():
    pytest.importorskip("skrf")
    record = loop_vna.evaluate()
    assert record["hardware_validation"] == "not_established"
    assert record["held_out_lengths_mm"] == [15.0, 10.0]
    assert record["calibration_lengths_mm"] == [0.0, 2.5, 50.0]
    assert record["odd_intercept_spread_ps"] < 0.001
    for method in record["calibrations"].values():
        f = method["fits"]
        assert method["peak_reflection"] < 0.004
        assert 3.5 < method["odd_minus_chain_ps"] < 4.1
        assert 3.4 < f["reflection_effect"]["intercept_ps"] < 3.8
        assert f["odd"]["peak_residual_ps"] < 0.2
        assert f["chain_eigenphase"]["intercept_ps"] == pytest.approx(32.776, abs=0.02)


@pytest.mark.parametrize(
    "deltas,stable,same,verdict",
    [
        ((0.23, 0.19, 0.21), [True] * 3, [True] * 3, True),
        ((0.23, 0.19, 0.21), [True, False, True], [True] * 3, None),
        ((0.23, 0.19, -0.21), [True] * 3, [True] * 3, None),
        ((0.03, 0.09, 0.03), [True] * 3, [True] * 3, None),
        ((0.23, 0.19, 0.21), [True] * 3, [False, True, True], False),
    ],
)
def test_three_via_meshes_use_total_spread_not_only_last_change(deltas, stable, same, verdict):
    simulated = {
        n: {
            "changes": {
                "case": {
                    "fdtd_delta_nh": d,
                    "max_extraction_change_nh": 0.002,
                    "stable_extraction": s,
                    "same_sign": a,
                }
            }
        }
        for n, d, s, a in zip(("2", "4", "6"), deltas, stable, same, strict=True)
    }
    result = fw.via_controls(simulated)["case"]
    assert result["direction_agrees"] is verdict
    assert result["mesh_range_nh"] == pytest.approx(np.ptp(deltas))
    assert result["observed_spread_nh"] == pytest.approx(np.ptp(deltas) + 0.002)
    assert result["mesh_6_minus_4_nh"] == pytest.approx(deltas[-1] - deltas[-2])


def test_six_cell_xml_accepts_exact_csxcad_rounding_only():
    base = fw.REF / "via-fdtd"
    record = json.loads((base / "near2.json").read_bytes())
    meta = record["geometry"]
    meta["outer_dielectric_cells"] = 6
    tree = ET.parse(base / "near2.xml")
    props = tree.find(".//Properties")
    holes = props.findall("Material/Primitives/Cylinder")
    for i, hole in enumerate(holes):
        for point, sign in [("P1", -1), ("P2", 1)]:
            hole.find(point).set("Z", f"{i + sign * 0.04 / 6:.6e}")
    metal = props.find("Metal/Primitives")
    fw._via_check(props, metal, meta)
    holes[1].find("P2").set("Z", "1.006668e+00")
    with pytest.raises(ArithmeticError, match="antipad"):
        fw._via_check(props, metal, meta)
