"""Conforming polygon model, sampled sensitivities and independent circuit comparisons."""

from __future__ import annotations

import copy
from pathlib import Path

import jsonschema
import numpy as np
import pytest
from benchmarks import planes_reference as ref
from pydantic import ValidationError

from pcbphys import pdn, planes
from pcbphys.contract import decode, digest
from pcbphys.pdn.cavity import Unsupported
from pcbphys.planes.__main__ import main
from pcbphys.planes.sensitivity import _slope, reference_change


def _job(name="polygon"):
    return decode((ref.JOBS / f"{name}.json").read_bytes())


@pytest.mark.parametrize("name", ["polygon", "rectangle", "sensitivity"])
def test_examples_contract_and_markers(name):
    raw = _job(name)
    before = copy.deepcopy(raw)
    result = planes.solve(raw)
    assert raw == before
    jsonschema.validate(raw, planes.schema_for("request"))
    jsonschema.validate(result, planes.schema_for("result"))
    planes.verify(result)
    assert result["status"] == "ok" and result["verdict"] == "fail"
    assert result["hardware_validation"] == "not_established"
    assert result["task_sha256"] == digest(result["task"])
    assert result["code_sha256"] == planes.code_hash()
    assert result["quality"]["continuous_band_proof"] is False
    assert result["quality"]["max_scaled_residual"] < 1e-9
    assert result["quality"]["reciprocity_error_ohm"] < 1e-9
    loc = {p["id"]: p["at_mm"] for p in raw["pdn"]["ports"]}
    for marker in result["markers"]:
        assert marker["root_cause"] is None
        assert marker["at_mm"] == loc[marker["port"]]
        assert marker["drive_mm"] == loc[marker["drive"]]
        assert marker["magnitude_mohm"] > marker["target_mohm"]
    if name != "sensitivity":
        assert "spatial_indicator_mohm" in result["probes"][0]["curve"]
        assert "spatial_bound_mohm" not in result["probes"][0]["curve"]
        assert result["quality"]["spatial_bound_proven"] is False
        assert result["quality"]["meshes"][0]["nodes"] > result["quality"]["meshes"][1]["nodes"]
        assert result["quality"]["min_hermitian_eigenvalue_ohm"] >= -1e-11
    result["markers"][0]["ratio"] = 0
    with pytest.raises(ValueError, match="Modified"):
        planes.verify(result)


def test_independent_loaded_staircase_circuit_on_chamfered_concave_pair():
    task = planes.load_task(ref.JOBS / "polygon.json")
    run = planes.solve(task)
    fine = run["quality"]["meshes"][0]
    assert fine["area_mm2"] == pytest.approx(64 * 44 - 6 * 6 / 2 - 12 * 16)
    assert fine["reduced_modes"] > fine["check_modes"] > 0
    assert run["quality"]["order_change_relative"] < 1e-7
    assert run["quality"]["mesh_change_relative"] < 0.05
    comparison = ref.compare(task.pdn, run, 0.5)
    assert len(comparison) == 3
    assert max(row["max_relative_complex_difference"] for row in comparison) < 0.02
    assert run["probes"][0]["peak_hz"] == pytest.approx(13.07e6, rel=0.002)
    assert run["probes"][1]["peak_mohm"] == pytest.approx(280.17, rel=0.002)


def test_full_port_matrix_vs_independent_kcl_and_invalid_frequencies():
    task = planes.load_task(ref.JOBS / "polygon.json")
    response = planes.impedance(task, [30e6, 13e6, 1e6, 13e6])
    assert response.z_ohm.shape == response.spatial_indicator_ohm.shape == (4, 5, 5)
    assert response.spatial_check == "empirical_complex_difference"
    assert response.minimum_resistance_ohm >= -1e-11
    np.testing.assert_allclose(response.z_ohm[1], response.z_ohm[3], atol=1e-14)
    np.testing.assert_allclose(response.z_ohm[1], response.z_ohm[1].T, atol=1e-13)
    np.testing.assert_allclose(response.z_ohm[1], ref.circuit(task.pdn, 13e6, 0.5), rtol=0.02)
    rectangle = _job("sensitivity")
    analytic = planes.impedance(rectangle, [13e6])
    assert analytic.spatial_check == "rectangular_truncation_bound"
    np.testing.assert_allclose(analytic.z_ohm, pdn.impedance(rectangle["pdn"], [13e6]).z_ohm)
    for grid in ([], [np.inf], [np.nan], [1], [True], [1e9], [[13e6]], [1e6] * 4097):
        with pytest.raises(ValueError, match="frequencies"):
            planes.impedance(task, grid)
    task.pdn.shunts[0].r_mohm = -1.0
    with pytest.raises(ValidationError):
        planes.impedance(task, [13e6])


def test_rectangle_resonance_agrees_with_independent_cosine_solver():
    reference = pdn.solve(pdn.load_task(ref.ROOT / "examples/pdn/cavity.pdn"))
    task = _job("rectangle")
    result = planes.solve(task)
    expected, actual = reference["probes"][0], result["probes"][0]
    assert actual["peak_hz"] == pytest.approx(expected["peak_hz"], rel=5e-5)
    assert actual["peak_mohm"] == pytest.approx(expected["peak_mohm"], rel=1e-4)
    # Port order and a clockwise ring do not change the physical port definitions.
    task["pdn"]["plane"]["outline_mm"].reverse()
    task["pdn"]["ports"].reverse()
    repeat = planes.solve(task)
    assert repeat["probes"][0]["peak_hz"] == pytest.approx(actual["peak_hz"], rel=1e-7)
    assert repeat["probes"][0]["peak_mohm"] == pytest.approx(actual["peak_mohm"], rel=1e-7)


def test_uniform_port_has_only_sheet_capacitance_and_exact_rlc_limit():
    result = planes.solve(ref.uniform_job())
    assert all(m["reduced_modes"] == 0 for m in result["quality"]["meshes"])
    exact = ref.uniform_reference(result["frequency_hz"])
    np.testing.assert_allclose(ref.values(result)[:, 0], exact, rtol=1e-10, atol=1e-12)
    inductance, resistance = result["sensitivity"]["variables"]
    assert inductance["frequency"]["log_slope"] == pytest.approx(-0.5, abs=1e-4)
    assert inductance["magnitude"]["log_slope"] == pytest.approx(1.0, abs=0.001)
    assert resistance["frequency"]["status"] == "abstain"
    assert resistance["magnitude"]["log_slope"] == pytest.approx(-1.0, abs=0.001)


def test_sensitivity_recomputes_both_sides_of_the_peak_on_existing_rectangular_job():
    task = _job("sensitivity")
    assert task["pdn"] == decode((ref.ROOT / "examples/pdn/shared.pdn").read_bytes())
    result = planes.solve(task)
    assert result["sensitivity"]["causal_attribution"] is False
    rows = {v["parameter"]: v for v in result["sensitivity"]["variables"]}
    assert set(rows) == {"r_mohm", "l_nh", "c_nf"}
    assert rows["r_mohm"]["frequency"]["status"] == "abstain"
    assert rows["r_mohm"]["magnitude"]["direction"] == "decreases"
    capacitor = rows["c_nf"]
    assert capacitor["at_mm"] == [56, 29] and capacitor["root_cause"] is None
    assert capacitor["frequency"]["log_slope"] == pytest.approx(-0.508, abs=0.006)
    assert capacitor["magnitude"]["log_slope"] == pytest.approx(-0.940, abs=0.006)
    samples = capacitor["samples"]
    assert [p["value"] for p in samples] == pytest.approx([95, 97.5, 100, 102.5, 105])
    assert np.all(np.diff([p["peak_hz"] for p in samples]) < 0)
    task["pdn"]["shunts"][-1]["c_nf"] = 105.0
    check = pdn.solve(task["pdn"])["probes"][0]
    assert samples[-1]["peak_hz"] == pytest.approx(check["peak_hz"], rel=1e-7)
    assert samples[-1]["peak_mohm"] == pytest.approx(check["peak_mohm"], rel=1e-7)


def test_no_interior_peak_withholds_all_metrics_and_markers():
    t = ref.uniform_job()
    t["pdn"]["sweep"]["stop_hz"] = 2e7
    result = planes.solve(t)
    assert result["reason"] == "unresolved_peak"
    _assert_refusal(result)
    jsonschema.validate(result, planes.schema_for("result"))


def _assert_refusal(result):
    assert result["status"] == "abstain" and result["verdict"] == "inconclusive"
    assert result["probes"] == [] and result["markers"] == []
    assert not {"frequency_hz", "sensitivity", "quality"}.intersection(result)
    planes.verify(result)


@pytest.mark.parametrize(
    ("settings", "reason"),
    [
        ({"max_nodes": 32}, "mesh_unavailable"),
        ({"steps": 4}, "order_convergence"),
        ({"mesh_rtol": 1e-5}, "mesh_convergence"),
        ({"max_edge_mm": 8}, "wavelength_resolution"),
        ({"max_edge_mm": 5}, "port_resolution"),
    ],
)
def test_refinement_refusals(settings, reason):
    task = _job("rectangle")
    task["pdn"]["settings"].update(settings)
    result = planes.solve(task)
    assert result["reason"] == reason
    _assert_refusal(result)


def test_perforated_concave_pair_matches_independent_loaded_circuit():
    task = planes.load_task(ref.JOBS / "polygon.json")
    task.pdn.plane.holes_mm = [[[30, 20], [35, 20], [35, 42], [30, 42]]]
    task.pdn.settings.max_edge_mm = 0.5
    task.pdn.settings.mesh_rtol = 0.01
    result = planes.solve(task)
    assert result["status"] == "ok", result.get("detail")
    rows = ref.compare(task.pdn, result, 0.25)
    assert max(row["max_relative_complex_difference"] for row in rows) < 0.01


def test_overly_thick_pair_is_rejected():
    task = _job()
    task["pdn"]["plane"]["dielectric_mm"] = 3
    result = planes.solve(task)
    assert result["reason"] == "thin_gap"
    _assert_refusal(result)


@pytest.mark.parametrize(
    "case", ["outside", "overlap", "bowtie", "extra", "unknown", "zero", "duplicate"]
)
def test_invalid_topology_or_perturbation(case):
    task = _job("sensitivity" if case in {"unknown", "zero", "duplicate"} else "polygon")
    if case == "outside":
        # The centre is inside the bounding box. Its footprint crosses the concave boundary.
        task["pdn"]["ports"][2]["at_mm"] = [61.5, 46]
    elif case == "overlap":
        task["pdn"]["ports"][1]["at_mm"] = task["pdn"]["ports"][0]["at_mm"]
    elif case == "bowtie":
        task["pdn"]["plane"]["outline_mm"] = [[0, 0], [100, 100], [0, 100], [100, 0]]
    elif case == "extra":
        task["core"] = "ignored.dll"
    elif case == "unknown":
        task["sensitivity"]["variables"][0]["shunt"] = "missing"
    elif case == "zero":
        task["pdn"]["shunts"][-1]["l_nh"] = 0
    elif case == "duplicate":
        task["sensitivity"]["variables"].append(task["sensitivity"]["variables"][0])
    with pytest.raises(ValidationError):
        planes.solve(task)


def test_switched_peaks_are_not_reported_as_sensitivities():
    f = np.array([5, 9.8, 10, 10.2, 11, 11.8, 12, 12.2, 20])
    a = np.array([1, 5, 10, 6, 2, 5, 8, 5, 1])
    b = a.copy()
    b[[2, 6]] = [8, 10]
    rows = [(f, curve, np.zeros_like(f)) for curve in (a, a, a, b, b)]
    with pytest.raises(Unsupported) as caught:
        reference_change(rows, 0.1)
    assert caught.value.reason == "peak_switch"
    # Ambiguous competing maxima are also withheld before calculating a slope.
    with pytest.raises(Unsupported) as caught:
        reference_change([(f, a, np.full_like(f, 1.1))] * 5, 0.1)
    assert caught.value.reason == "unresolved_peak"


def test_positive_central_secants_cannot_hide_a_turning_point():
    f = np.array([10.0, 19.8, 20.0, 20.2, 30.0])
    curves = [(f, np.array([1.0, 3.0, m, 3.0, 1.0]), np.zeros_like(f)) for m in (8, 9, 12, 10, 11)]
    peaks, _, mag = reference_change(curves, 0.1)
    assert mag[2] > 0
    assert _slope(mag, peaks, 1) == {"status": "abstain", "reason": "nonmonotone_peak_response"}


def test_polygon_sensitivity_withholds_ambiguous_directions():
    task = _job()
    task["sensitivity"] = _job("sensitivity")["sensitivity"]
    task["sensitivity"]["fraction"] = 0.1
    result = planes.solve(task)
    rows = result["sensitivity"]["variables"]
    assert rows[1]["status"] == "abstain" and "samples" not in rows[1]
    assert rows[2]["status"] == "ok" and rows[2]["frequency"]["status"] == "abstain"
    assert rows[2]["magnitude"]["direction"] == "decreases"
    jsonschema.validate(result, planes.schema_for("result"))


def test_pass_and_threshold_ambiguity_remain_distinct():
    task = _job("rectangle")
    t = task["pdn"]["probes"][0]
    t["target_mohm"] = 1e6
    good = planes.solve(task)
    assert good["verdict"] == "pass" and not good["markers"]
    t["target_mohm"] = good["probes"][0]["peak_mohm"]
    report = planes.solve(task)
    assert report["reason"] == "unresolved_threshold"
    _assert_refusal(report)


def test_cli_rejects_aliases_and_duplicate_keys(tmp_path: Path):
    source = tmp_path / "study.json"
    target = tmp_path / "output.json"
    source.write_bytes((ref.JOBS / "polygon.json").read_bytes())
    initial = source.read_bytes()
    assert main([str(source), "-o", str(source)]) == 2
    assert initial == source.read_bytes()
    assert main([str(source), "-o", str(target)]) == 0
    planes.verify(decode(target.read_bytes()))
    assert main(["--schema", "request", "-o", str(target)]) == 0
    assert decode(target.read_bytes()) == planes.schema_for("request")
    source.write_text('{"name":"one","name":"two"}', encoding="utf-8")
    assert main([str(source), "-o", str(target)]) == 2
