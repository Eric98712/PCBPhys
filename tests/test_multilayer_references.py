"""Analytic controls and negative tests for multilayer evidence reduction."""

import json
import shutil
from hashlib import sha256
from xml.etree import ElementTree

import numpy as np
import pytest
from benchmarks import multilayer_dc as dc
from benchmarks import multilayer_sampling as sampler
from benchmarks import multilayer_via as via
from benchmarks import multilayer_wave as wave
from scipy.special import ndtr


def exact_phasors(f, forward, reverse, dx=0.2, z0=47.6, delay_ps=324.2):
    """Independent travelling waves. Nonzero backward component gives a mismatched port."""
    beta = 2 * np.pi * f * delay_ps * 1e-12 / 50
    ph = {}
    for tag, x in wave.SITES.items():
        voltage = forward * np.exp(-1j * beta * x) + reverse * np.exp(1j * beta * x)
        for face in ("t", "b"):
            ph[f"u_{face}_{tag}"] = voltage
    for tag, x in (("l", -dx / 2), ("r", dx / 2)):
        ph["i_" + tag] = (forward * np.exp(-1j * beta * x) - reverse * np.exp(1j * beta * x)) / z0
    return ph


@pytest.mark.parametrize("reverse", [0.0, 0.37 + 0.2j, -0.61j])
@pytest.mark.parametrize("spacing", [3.0, 6.0])
@pytest.mark.parametrize("dx", [0.15, 0.2, 0.3])
def test_recovery_with_reflections_and_half_cell_current(reverse, spacing, dx):
    ph = exact_phasors(wave.FREQ, 1.0, reverse, dx=dx)
    values = wave.from_phasors(ph, wave.FREQ, dx, spacing=spacing)
    np.testing.assert_allclose(values[:, 0], 47.6, rtol=0, atol=1e-10)
    np.testing.assert_allclose(values[:, 1], 324.2, rtol=0, atol=1e-10)


@pytest.mark.parametrize("reverse", [-1, 1])
def test_standing_wave_node_is_not_a_valid_impedance(reverse):
    with pytest.raises(ArithmeticError, match="Vanishing"):
        wave.from_phasors(exact_phasors(wave.FREQ, 1, reverse), wave.FREQ, 0.2)


def test_probe_sign_and_finite_positive_band():
    ph = exact_phasors(wave.FREQ, 1, 0.1)
    for label in ("i_l", "i_r"):
        ph[label] *= -1
    with pytest.raises(ArithmeticError, match="current sign"):
        wave.from_phasors(ph, wave.FREQ, 0.2)
    for invalid in (np.array([0]), np.array([-1]), np.array([np.nan]), np.array([])):
        with pytest.raises(ValueError):
            wave.from_phasors(ph, invalid, 0.2)


def test_retains_distinct_e_and_h_sample_clocks():
    dt = 1e-12
    omega = 2 * np.pi * 1e9
    clock = np.arange(1000) * dt
    current = clock + 0.37 * dt
    records = {
        "t_u": clock,
        "t_i": current,
        "u_test": np.cos(omega * clock),
        "i_test": np.cos(omega * current),
    }
    spectrum = wave._transform(records, np.array([1e9]), 1.0)
    np.testing.assert_allclose(spectrum["u_test"], spectrum["i_test"], rtol=2e-14, atol=0)


@pytest.mark.parametrize("pf", [0, 2, 5, 10, 55])
def test_equal_modes_have_no_crosstalk_with_any_quiet_load(pf):
    times = np.linspace(-100, 1500, 16)
    trace = sampler.samples([[42.1, 332.4], [42.1, 332.4]], pf, times)
    np.testing.assert_array_equal(trace, np.zeros_like(times))


def test_independent_sampling_recovers_two_gaussian_arrivals():
    # Both modal lines are matched at the input. The wave at the victim port
    # is the difference of two delayed Gaussian steps times the far divider.
    t = np.arange(-100, 1201, 5)
    expected = (ndtr((t - 300) / sampler.SIGMA) - ndtr((t - 330) / sampler.SIGMA)) * 1e6 / (1e6 + 50)
    v = sampler.samples([[50.0, 300.0], [50.0, 330.0]], 0, t)
    np.testing.assert_allclose(v, expected, rtol=0, atol=2e-13)
    np.testing.assert_allclose(
        sampler.samples([[50.0, 330.0], [50.0, 300.0]], 0, t), -v, rtol=0, atol=1e-15
    )


@pytest.mark.parametrize(
    "values,pf",
    [
        ([[0, 300], [50, 330]], 0),
        ([[50, 300], [50, float("inf")]], 0),
        ([[50, 300], [50, 330]], -1),
        ([[50, 300]], 3),
    ],
)
def test_sampler_refuses_invalid_modal_inputs(values, pf):
    with pytest.raises(ValueError):
        sampler.loaded_voltage(values, np.array([1.0]), pf)


def copy_record(folder, stem, out):
    for ext in (".json", ".xml", ".npz"):
        shutil.copyfile(folder / (stem + ext), out / (stem + ext))
    return out / (stem + ".json")


@pytest.mark.parametrize(
    "damage",
    ["geometry", "swapped clock", "zero trace", "bad digest", "wrong units", "half cell", "lost probe"],
)
def test_reject_unreliable_wave_inputs_even_if_resigned(tmp_path, damage):
    stem = "buried-6-odd-coarse"
    manifest = copy_record(wave.BASE / "fdtd", stem, tmp_path)
    xml = manifest.with_suffix(".xml")
    raw = manifest.with_suffix(".npz")
    meta = json.loads(manifest.read_bytes())
    if damage == "geometry":
        meta["geometry"]["upper_mm"] *= 1.03
    elif damage in ("wrong units", "half cell"):
        tree = ElementTree.parse(xml)
        if damage == "wrong units":
            tree.find("ContinuousStructure/RectilinearGrid").set("DeltaUnit", "1")
        else:
            tree.find(".//ProbeBox[@Name='i_l']/Primitives/Box/P1").set("X", "0")
        tree.write(xml)
        meta["xml_sha256"] = sha256(xml.read_bytes()).hexdigest()
    elif damage == "bad digest":
        meta["script_sha256"] = "0" * 64
    else:
        with np.load(raw, allow_pickle=False) as f:
            arrays = dict(f)
        if damage == "swapped clock":
            arrays["t_i"] = arrays["t_u"].copy()
        elif damage == "lost probe":
            del arrays["u_t_l"]
        else:
            arrays["u_t_c"][:] = 0
        np.savez_compressed(raw, **arrays)
        meta["npz_sha256"] = sha256(raw.read_bytes()).hexdigest()
    manifest.write_text(json.dumps(meta), encoding="utf8")
    with pytest.raises(ValueError):
        wave._read(tmp_path, "buried-6", "odd", "coarse")


@pytest.mark.parametrize(
    "damage", ["radius", "antipad", "probe", "post", "material", "voltage", "surface", "time", "axis"]
)
def test_check_via_geometry_against_port_and_stack(tmp_path, damage):
    name = "near-2"
    manifest = copy_record(via.BASE / "via-fdtd", name, tmp_path)
    document = manifest.with_suffix(".xml")
    m = json.loads(manifest.read_bytes())
    tree = ElementTree.parse(document)
    node, key, value = {
        "radius": (".//Metal/Primitives/Cylinder[@Priority='8']", "Radius", "0.14"),
        "antipad": (".//Material/Primitives/Cylinder", "Radius", "0.15"),
        "probe": (".//ProbeBox[@Name='port_it_2']", "Weight", "-1"),
        "voltage": (".//ProbeBox[@Name='port_ut_2']", "Weight", "1"),
        "surface": (".//ProbeBox[@Name='port_it_1']/Primitives/Box/P2", "Y", "0.1"),
        "time": (".//Properties/Excitation", "Delay", "1e-10"),
        "axis": (".//Properties/Excitation", "Excite", "1,0,1"),
        "post": (".//Metal/Primitives/Cylinder[@Priority='9']/P2", "Z", "0.5"),
        "material": (".//Material/Property", "Epsilon", "9,1,1"),
    }[damage]
    tree.find(node).set(key, value)
    tree.write(document)
    m["xml_sha256"] = sha256(document.read_bytes()).hexdigest()
    manifest.write_text(json.dumps(m), encoding="utf8")
    with pytest.raises(ValueError):
        via._read("near", 2, tmp_path)


@pytest.mark.parametrize("inductance_nh", [0.13, 2.9, 10.0])
def test_via_opposed_gaussian_pulse_recovers_series_inductance(inductance_nh):
    # V1 - V2 = L dI/dt and I1 = -I2. Sample I and V on staggered clocks.
    dt, sigma, centre = 1.2e-12, 24e-12, 0.2e-9
    t = np.arange(0, 2.5e-9, dt)
    ti = t + 0.04e-12
    current = np.exp(-0.5 * ((ti - centre) / sigma) ** 2)
    du = -(t - centre) / sigma**2 * np.exp(-0.5 * ((t - centre) / sigma) ** 2)
    v = inductance_nh * 1e-9 * du / 2
    records = {
        "port_ut_1": (t, v, dt),
        "port_ut_2": (t, -v, dt),
        "port_it_1": (ti, current, dt),
        "port_it_2": (ti, -current, dt),
    }
    got = via.estimates(records)
    assert max(got["tail_fraction"].values()) == 0
    assert max(got["max_common_over_differential"].values()) == 0
    assert len(got["truncation_nh"]) == len(via.CUTS_NS)
    np.testing.assert_allclose(got["truncation_nh"], inductance_nh, rtol=1e-10, atol=0)
    np.testing.assert_allclose(list(got["estimates_nh"].values()), inductance_nh, rtol=1e-10, atol=0)


def test_via_does_not_hide_change_in_ranking_or_truncated_data():
    a = {"estimates_nh": {"taper_7": 3}, "truncation_nh": [1, 2, 3, 4, 3]}
    b = {"estimates_nh": {"taper_7": 2}, "truncation_nh": [2] * 5}
    comparison = via._difference(a, b)
    assert comparison["ranking_agrees"] and not comparison["truncation_ranking_agrees"]
    assert comparison["truncation_nh"] == [-1, 0, 1, 2, 1]
    b["truncation_nh"][-1] = 1
    with pytest.raises(ValueError, match="inconsistent"):
        via._difference(a, b)
    b["truncation_nh"].pop()
    with pytest.raises(ValueError):
        via._difference(a, b)


def test_via_preserves_residual_oscillation_and_rejects_a_missing_tail():
    _, _, data = via._read("near", 2, via.BASE / "via-fdtd")
    got = via.estimates(data)
    t, v, dt = data["port_ut_1"]
    ratio = max(abs(v[t >= 2.25e-9])) / max(abs(v))
    assert got["tail_fraction"]["port_ut_1"] == ratio
    assert ratio > 0.01
    assert got["truncation_nh"][-1] == got["total_fixture_nh"]
    assert abs(got["total_fixture_nh"] - got["truncation_nh"][0]) > 0.01
    data["port_ut_1"] = (t[:-10], v[:-10], dt)
    with pytest.raises(ValueError, match="shorter"):
        via.estimates(data)


@pytest.mark.parametrize("n", [4, 6])
def test_independent_network_through_cut_and_sense(n):
    # Replace the inner sheet with three equal resistors so the topology
    # and the probe law can be checked independently of any field solver.
    lead = np.array([[1.0, -1.0], [-1.0, 1.0]]) * 100
    plane = np.array([[2.0, -1.0, -1.0], [-1.0, 2.0, -1.0], [-1.0, -1.0, 2.0]]) * 100
    fields = {"lead": {"admittance_s": lead, "probe": [0.5, 0.5]}, "plane": {"admittance_s": plane}}
    data = dc.assemble(fields, n)
    z = np.asarray(data["z_ohm"])
    i = np.asarray(data["via_a_per_a"])
    np.testing.assert_allclose(z, z.T, atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        i[: n - 1] + i[n - 1 :],
        np.column_stack([np.ones(n - 1), np.triu(np.ones((n - 1, n - 2)))]),
        atol=1e-12,
    )
    # Point probes sample the halfway point in each lead. Voltage difference
    # omits half of each 10 mOhm lead drop when both carry current.
    np.testing.assert_allclose(
        z[0] - np.asarray(data["sense_ohm"]), [0.01, *([0.005] * (n - 2))], rtol=0, atol=1e-12
    )
