"""Physical regression tests exercising the complete geometry-to-report path."""

import json
import math
from pathlib import Path

import numpy as np
import pytest
from benchmarks.compare import fixture_job
from benchmarks.reference_fvm import FIXTURE_NAMES, solve_reference

from pcbphys.evaluate import Network, solve, solve_file

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
R_SHEET = 1.724e-8 / 35e-6


def job(name="strip"):
    return json.loads((EXAMPLES / (name + ".json")).read_bytes())


@pytest.mark.parametrize("name", FIXTURE_NAMES)
def test_independent_fvm(name):
    reference = solve_reference(name, 0.125)
    a = solve(fixture_job(name, 0.4, 2))
    final = a.report["quality"]["levels"][-1]
    assert final["checks"]["passed"]
    assert final["copper_area_mm2"] == pytest.approx(reference["area_mm2"])
    for metric, result in [("drive_ohm", a.solution.z), ("transfer_ohm", a.solution.h)]:
        # Coarse-grid CI check, not the finer four-level benchmark.
        assert result[0, 0] == pytest.approx(reference[metric], rel=0.018)


@pytest.mark.parametrize(("temp", "thick"), [(20, 35), (60, 35), (-10, 70), (40, 18)])
def test_strip_scaling_fields_and_thermal_limit(temp, thick):
    j = job()
    j["temperature_c"] = temp
    j["layers"][0]["thickness_um"] = thick
    a = solve(j)
    r = R_SHEET * 35 / thick * (1 + 0.00393 * (temp - 20))
    assert a.report["status"] == "ok"
    assert a.network.z_ohm[0, 0] == pytest.approx(20 / 6 * r, rel=1e-10)
    assert a.network.h_ohm[0, 0] == pytest.approx(14 / 6 * r, rel=1e-10)
    results = a.report["cases"][0]
    assert results["input_power_w"] == pytest.approx(4 * r * 20 / 6, rel=1e-10)
    fields = a.fields("load")
    np.testing.assert_allclose(fields["j_a_per_mm2"][:, 0], 2 / (6 * thick * 1e-3), rtol=1e-9)
    np.testing.assert_allclose(fields["j_a_per_mm2"][:, 1], 0, atol=1e-9)
    assert fields["loss_w"].sum() == pytest.approx(results["input_power_w"], rel=1e-9)
    assert results["power_residual_w"] == pytest.approx(0, abs=1e-11)


def test_observers_are_no_load_even_with_overlapping_footprints():
    j = job()
    original = solve(j)
    j["probes"].extend(
        [
            {
                "id": "area",
                "layer": "F.Cu",
                "net": "PWR",
                "outline_mm": [[1, 1], [5, 1], [5, 4], [1, 4]],
            },
            {
                "id": "area2",
                "layer": "F.Cu",
                "net": "PWR",
                "outline_mm": [[2, 1], [4, 1], [4, 3], [2, 3]],
            },
        ]
    )
    j["observations"].extend(
        [
            {"id": "average", "positive": "area", "negative": "S-"},
            {"id": "difference", "positive": "area2", "negative": "area"},
        ]
    )
    a = solve(j)
    np.testing.assert_array_equal(original.solution.domain.triangles, a.solution.domain.triangles)
    np.testing.assert_array_equal(original.solution.z, a.solution.z)
    assert a.solution.h[1, 0] == pytest.approx(original.solution.h[0, 0], rel=1e-11)
    assert a.solution.h[2, 0] == pytest.approx(0, abs=1e-13)
    assert a.report["provenance"]["geometry_sha256"] == original.report["provenance"]["geometry_sha256"]
    assert a.report["provenance"]["protocol_sha256"] != original.report["provenance"]["protocol_sha256"]


def test_empty_observations_and_implicit_cases():
    j = job()
    for key in ("cases", "observations", "probes"):
        del j[key]
    a = solve(j)
    assert a.report["h_ohm"] == []
    assert a.report["cases"][0]["currents_a"] == {"drive": 1.0}
    response = a.network.batch([[-1.0], [0], [1]])
    assert response.observation_v.shape == (3, 0)
    np.testing.assert_allclose(response.power_w, [R_SHEET * 20 / 6, 0, R_SHEET * 20 / 6])


def test_multiport_power_conjugacy_reciprocity_and_superposition():
    j = job("shared_return")
    j["settings"]["levels"] = 2
    a = solve(j)
    net = a.network
    z = net.z_ohm
    np.testing.assert_allclose(z, z.T, atol=1e-12)
    assert np.linalg.eigvalsh(z)[0] > 0
    assert 0 < z[0, 1] < min(z[0, 0], z[1, 1])
    currents = np.array([[2, 0], [0, 0.02], [2, 0.02], [-2, 0.02]])
    response = net.batch(currents)
    np.testing.assert_allclose(
        response.observation_v[2], response.observation_v[0] + response.observation_v[1]
    )
    np.testing.assert_allclose(response.port_v[3], -response.port_v[0] + response.port_v[1])
    for i, case in enumerate(a.report["cases"]):
        assert response.power_w[i] == pytest.approx(case["dissipated_w"], rel=1e-9)
        np.testing.assert_allclose(response.port_v[i], [case["port_v"][name] for name in net.ports])
        assert case["power_residual_w"] == pytest.approx(0, abs=1e-10)
    assert response.observation_v[0, 0] > 10 * response.observation_v[0, 1]
    first, second = a.report["quality"]["levels"]
    assert second["triangles"] == first["triangles"] * 4
    assert second["checks"]["min_normalized_power_increment"] >= -1e-10


def test_orientation_and_dependent_ports_are_valid():
    j = job()
    j["ports"].append({"id": "reverse", "positive": "F-", "negative": "F+"})
    j["observations"].append({"id": "flip", "positive": "S-", "negative": "S+"})
    a = solve(j)
    signs = np.array([[1, -1], [-1, 1]])
    np.testing.assert_allclose(a.network.z_ohm, signs * R_SHEET * (20 / 6))
    np.testing.assert_allclose(a.network.h_ohm, signs * R_SHEET * (14 / 6))
    assert abs(a.network.batch([[1, 1]]).power_w[0]) < 1e-14


def test_parallel_shunt_branch_normalization_signed_zero_and_offset():
    a = solve(job("kelvin"))
    load, reversed_case, zero = a.report["cases"]
    data = load["kelvin"]
    assert a.report["status"] == "ok"
    assert data["near"]["branch_a"] == pytest.approx(1.8)
    assert data["terminal"]["error_v"] == pytest.approx(0, abs=1e-14)
    assert data["far"]["error_v"] == pytest.approx(2 * 2 * R_SHEET / 5)
    assert data["near"]["error_v"] == pytest.approx(0.1 * data["far"]["error_v"])
    assert data["near"]["error_ohm"] == pytest.approx(data["near"]["error_v"] / 1.8)
    assert reversed_case["kelvin"]["near"]["error_v"] == pytest.approx(-data["near"]["error_v"])
    assert reversed_case["kelvin"]["near"]["error_ohm"] == pytest.approx(data["near"]["error_ohm"])
    assert zero["kelvin"]["near"]["relative_error"] is None
    assert zero["kelvin"]["near"]["error_ohm"] is None
    assert load["input_power_w"] == pytest.approx(load["dissipated_w"], rel=1e-10)
    j = job("kelvin")
    j["observations"][0]["kelvin"]["reference_ohm"] = 0.00101
    corrected = solve(j).report["cases"][0]["kelvin"]["terminal"]
    assert corrected["error_ohm"] == pytest.approx(-10e-6)


def test_series_via_and_pad_adapter():
    a = solve_file(EXAMPLES / "kicad/dc_via.json")
    assert a.report["status"] == "ok"
    assert len(a.report["provenance"]["kicad_sha256"]) == 64
    (link,) = a.report["links"]
    r = 1.724e-8 * 1.565e-3 / (math.pi * (0.5e-3 + 25e-6) * 25e-6)
    assert link["resistance_ohm"] == pytest.approx(r)
    assert link["a_per_a"][0] == pytest.approx(1, abs=1e-9)
    assert a.network.z_ohm[0, 0] > a.network.h_ohm[0, 0] > r
    assert a.report["cases"][0]["links"][0]["loss_w"] == pytest.approx(r, rel=1e-9)
    with pytest.raises(ValueError, match="Unknown load"):
        a.fields("unknown")


def test_parallel_vias_and_tapped_inner_layer():
    j = job("via_pair")
    j["settings"]["levels"] = 2
    a = solve(j)
    assert a.report["status"] == "ok"
    through, split = a.report["cases"]
    assert len(through["links"]) == 4
    np.testing.assert_allclose([x["current_a"] for x in through["links"]], 0.5, atol=1e-8)
    first, second, third, fourth = [x["current_a"] for x in split["links"]]
    assert first + third == pytest.approx(1.2)
    assert second + fourth == pytest.approx(1)
    assert first > third
    assert split["input_power_w"] == pytest.approx(split["dissipated_w"], rel=1e-8)


def test_passed_over_layer_does_not_invent_a_connection():
    j = job("via_pair")
    j["copper"].pop(1)
    j["contacts"].pop(1)
    j["ports"].pop()
    j["cases"].pop()
    j["settings"]["levels"] = 2
    a = solve(j)
    assert len(a.report["links"]) == 2
    assert all(link["layers"] == ["F.Cu", "B.Cu"] for link in a.report["links"])
    assert a.report["cases"][0]["layer_loss_w"]["In1.Cu"] == 0


def test_separate_islands_can_be_driven_independently_and_idle_islands_are_counted():
    j = job()
    j["copper"].extend(
        [
            {"layer": "F.Cu", "net": "PWR", "outline_mm": [[0, 9], [5, 9], [5, 11], [0, 11]]},
            {"layer": "F.Cu", "net": "PWR", "outline_mm": [[7, 9], [9, 9], [9, 10], [7, 10]]},
        ]
    )
    j["contacts"].extend(
        [
            {"id": "left", "layer": "F.Cu", "net": "PWR", "edge_mm": [[0, 9], [0, 11]]},
            {"id": "right", "layer": "F.Cu", "net": "PWR", "edge_mm": [[5, 9], [5, 11]]},
        ]
    )
    j["ports"].append({"id": "alternate", "positive": "left", "negative": "right"})
    a = solve(j)
    assert a.report["quality"]["levels"][-1]["physical_components"] == 3
    assert any("unexcited" in warning for warning in a.report["warnings"])
    np.testing.assert_allclose(a.network.z_ohm, np.diag([R_SHEET * 20 / 6, R_SHEET * 5 / 2]), atol=1e-13)
    np.testing.assert_allclose(a.network.h_ohm, [[R_SHEET * 14 / 6, 0]], atol=1e-13)


@pytest.mark.parametrize(
    "settings",
    [
        {"max_edge_mm": 0.4, "levels": 1},
        {"max_edge_mm": 0.8, "levels": 2, "absolute_tolerance_ohm": 1e-12, "relative_tolerance": 1e-10},
    ],
)
def test_abstention_prevents_batch_reuse(settings):
    j = fixture_job("constriction", 0.8)
    j["settings"] = settings
    a = solve(j)
    assert a.report["status"] == "abstain"
    with pytest.raises(ValueError, match="numerically accepted"):
        Network.from_report(a.report)
