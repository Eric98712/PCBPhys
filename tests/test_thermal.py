"""Thermal balance, independent physical limits, DC redistribution and refusal paths."""

from __future__ import annotations

import json
from types import SimpleNamespace

import numpy as np
import pytest
import shapely as sh
from benchmarks.thermal_reference import EXAMPLES, spectral_task, spectrum, strip_solution, strip_task
from jsonschema import Draft202012Validator

from pcbphys.contract import digest
from pcbphys.core import backend
from pcbphys.thermal import load_task, schema_for, site_temperatures, solve, solve_file, verify
from pcbphys.thermal.__main__ import main
from pcbphys.thermal.grid import Grid
from pcbphys.thermal.native import project


def example(name="plate"):
    return load_task(EXAMPLES / (name + ".thermal")).model_dump()


def test_uniform_slab_analytic_and_unequal_cooling_paths():
    job = example()
    report = solve(job, include_field=True)
    verify(report)
    assert report["status"] == "ok" and report["verdict"] == "pass"
    assert report["rth_k_per_w"][0][0] == pytest.approx((1 / 10 + 0.001 / 0.5) / 0.01)
    np.testing.assert_allclose(report["temperature_field_c"], np.full((1, 8, 8), 45.4), atol=1e-10)
    job["boundary"]["top_w_m2k"] = 20
    report = solve(job)
    expected = 1 / (0.01 / 0.052 + 0.01 / 0.102)
    assert report["rth_k_per_w"][0][0] == pytest.approx(expected, rel=1e-10)
    assert report["peak"]["temperature_c"] == pytest.approx(25 + 2 * expected)
    assert "temperature_field_c" not in report
    job["sources"][0]["power_w"] = 1e-16
    tiny = solve(job)
    assert tiny["status"] == "ok"
    assert tiny["quality"]["levels"][-1]["rejected_w"] == pytest.approx(1e-16, abs=1e-24)


@pytest.mark.parametrize("layer_count", (2, 4, 6))
def test_series_laminate_resistance(layer_count):
    job = example()
    original = job["layers"][0]
    extra = [dict(original, id=f"L{k}", thickness_mm=1, k_z_w_mk=0.25) for k in range(1, layer_count)]
    job["layers"].extend(extra)
    report = solve(job)
    expected = (0.002 + (layer_count - 1) * 0.001 / 0.25 + 1 / 10) / 0.01
    assert report["rth_k_per_w"][0][0] == pytest.approx(expected, rel=1e-10)
    assert report["quality"]["levels"][-1]["rejected_w"] == pytest.approx(2)


def test_nonuniform_spatial_solution_matches_independent_cosine_series():
    exact = spectrum(512)
    coarse = solve(spectral_task(8))
    fine = solve(spectral_task(16))
    error = np.abs(np.array(fine["rth_k_per_w"]) - exact).max()
    assert error < 0.55
    assert error < 0.3 * np.abs(np.array(coarse["rth_k_per_w"]) - exact).max()


def test_mutual_heating_via_cooling_replay_and_markers():
    job = example("hotspot")
    report = solve(job)
    assert report["verdict"] == "fail"
    (marker,) = report["markers"]
    assert marker["role"] == "observation" and marker["root_cause"] is None
    assert marker["layer"] == "F.Cu" and marker["at_mm"] == report["peak"]["at_mm"]
    assert marker["temperature_c"] > marker["limit_c"] + marker["decision_margin_k"]
    matrix = np.array(report["rth_k_per_w"])
    np.testing.assert_allclose(matrix, matrix.T, rtol=1e-12)
    assert min(np.linalg.eigvalsh(matrix)) > 0
    assert 0 < matrix[0, 1] < min(matrix.diagonal())
    powers = [[0.75, 0.16], [0.0, 0.1], [0, 0]]
    replay = site_temperatures(report, powers)
    np.testing.assert_allclose(replay[0], report["site_temperature_c"])
    np.testing.assert_allclose(replay[1], 25 + matrix[:, 1] * 0.1)
    np.testing.assert_allclose(replay[2], [25, 25])
    with pytest.raises(ValueError):
        site_temperatures(report, [[True, 0.1]])
    job["vias"] = []
    assert solve(job)["peak"]["temperature_c"] > marker["temperature_c"] + 1


def test_uniform_strip_electrothermal_closed_form_and_constant_resistivity():
    job = strip_task()
    report = solve(job)
    temp, power = strip_solution()
    el = report["electrical"]
    assert report["status"] == "ok" and report["verdict"] == "unrated"
    assert report["peak"]["temperature_c"] == pytest.approx(temp, abs=1e-7)
    assert el["joule_w"] == pytest.approx(power, abs=1e-10)
    assert el["joule_w"] > el["ambient_joule_w"] > 0
    assert el["fixed_point_residual_k"] <= job["settings"]["tolerance_k"]
    with pytest.raises(ValueError, match="thermal-only"):
        site_temperatures(report, [[0.01]])
    job["electrical"]["job"]["material"] = {"alpha_per_k": 0}
    frozen = solve(job)["electrical"]
    assert frozen["joule_w"] == pytest.approx(frozen["ambient_joule_w"], rel=1e-10)
    assert frozen["joule_w"] < el["joule_w"]


def test_feedback_recalculates_current_sharing_and_energy():
    report = solve(example("electrothermal"))
    verify(report)
    el = report["electrical"]
    assert report["quality"]["dc"]["passed"]
    assert el["links"][0]["current_a"] > el["ambient_links"][0]["current_a"] + 0.05
    assert el["links"][0]["current_a"] == pytest.approx(el["links"][1]["current_a"])
    assert el["joule_w"] == pytest.approx(el["input_power_w"], rel=1e-9)
    level = report["quality"]["levels"][-1]
    assert level["injected_w"] == pytest.approx(el["joule_w"] + 0.10, rel=1e-9)
    assert level["rejected_w"] == pytest.approx(level["injected_w"], rel=1e-9)


def test_distributed_interface_heat_conservation():
    job = strip_task()
    electrical = job["electrical"]
    dc = electrical["job"]
    dc.update(probes=[], observations=[])
    electrical["currents_a"] = {"drive": 1.0}
    for c, a, b in zip(dc["contacts"], (0, 18), (2, 20), strict=True):
        c.pop("edge_mm")
        c.update(
            mode="interface",
            contact_ohm_mm2=0.03,
            outline_mm=[[a, 0], [b, 0], [b, 6], [a, 6]],
        )
    report = solve(job)
    assert report["status"] == "ok"
    el = report["electrical"]
    assert sum(el["interface_loss_w"].values()) > 0.005
    assert el["joule_w"] == pytest.approx(el["input_power_w"], rel=1e-9)


def test_model_and_numerical_abstentions():
    tasks = []
    for setting, value, reason in (
        ("max_model_c", 30, "temperature_range"),
        ("nx", 512, "grid_budget"),
    ):
        job = example()
        job["settings"].update(ny=128)
        if setting == "max_model_c":
            job["settings"]["ny"] = 4
        job["settings"][setting] = value
        tasks.append((job, reason))
    job = example()
    job["sources"][0]["rect_mm"] = [0, 0, 1, 1]
    job["sources"][0]["power_w"] = 0
    tasks.append((job, "source_underresolved"))
    job = example()
    job["boundary"]["bottom_w_m2k"] = 0
    tasks.append((job, "no_heat_sink"))
    job = example()
    job["uncertainty_k"] = 15
    tasks.append((job, "threshold_overlap"))
    tasks.append((spectral_task(4), "temperature_mesh_change"))
    job = strip_task()
    job["settings"].update(max_iterations=2, relaxation=1e-12)
    tasks.append((job, "iteration_limit"))
    job = strip_task()
    job["electrical"]["job"]["settings"]["levels"] = 1
    tasks.append((job, "dc_refinement_missing"))
    job = strip_task()
    job["electrical"]["currents_a"]["drive"] = 100
    tasks.append((job, "temperature_range"))
    job = example("kicad-via")
    job["electrical"]["job"]["kicad"]["via_model"] = "shell"
    tasks.append((job, "unsupported_via"))
    schema = Draft202012Validator(schema_for("result"))
    for job, reason in tasks:
        report = solve(job, base_dir=EXAMPLES)
        verify(report)
        schema.validate(report)
        assert report["status"] == "abstain" and report["reason"] == reason
        assert report["verdict"] == "inconclusive" and not report["markers"]


def test_inputs_and_output_integrity():
    job = example()
    report = solve(job)
    for kind in ("request", "result"):
        Draft202012Validator.check_schema(schema_for(kind))
    for path in EXAMPLES.glob("*.thermal"):
        Draft202012Validator(schema_for("request")).validate(json.loads(path.read_text(encoding="utf8")))
    Draft202012Validator(schema_for("result")).validate(report)
    for bad in ([-0.1], [[-0.1]], [[np.nan]], [[True]], [[1000.0]]):
        with pytest.raises(ValueError):
            site_temperatures(report, bad)
    report["rth_k_per_w"][0][0] = -1
    with pytest.raises(ValueError, match="digest"):
        verify(report)
    report.pop("result_sha256")
    report["result_sha256"] = digest(report)
    with pytest.raises(ValueError, match="resistance"):
        verify(report)
    with pytest.raises(ValueError):
        solve(dict(job, core="untrusted.dll"))
    with pytest.raises(ValueError):
        solve(dict(job, sources=job["sources"] * 2))
    job["sources"][0]["rect_mm"][0] = -1
    with pytest.raises(ValueError, match="outside"):
        solve(job)
    job = example("hotspot")
    job["vias"][1]["at_mm"] = job["vias"][0]["at_mm"]
    with pytest.raises(ValueError, match="Overlapping"):
        solve(job)
    job = example("kicad-via")
    job["layers"][1]["thickness_mm"] = 1.2
    with pytest.raises(ValueError, match="spacings"):
        solve(job, base_dir=EXAMPLES)
    job = example("electrothermal")
    job["electrical"]["resistor_sites"] = {}
    with pytest.raises(ValueError, match="site"):
        solve(job)


def test_cli_output_guards_schemas_and_exit_status(tmp_path):
    path, dest = tmp_path / "task.json", tmp_path / "result.json"
    job = example()
    path.write_text(json.dumps(job), encoding="utf-8")
    original = path.read_bytes()
    assert main([str(path), "-o", str(path)]) == 2
    assert path.read_bytes() == original
    assert main([str(path), "--field", "-o", str(dest)]) == 0
    assert "temperature_field_c" in json.loads(dest.read_bytes())
    job["boundary"]["bottom_w_m2k"] = 0
    path.write_text(json.dumps(job), encoding="utf-8")
    assert main([str(path), "-o", str(dest)]) == 3
    assert json.loads(dest.read_bytes())["reason"] == "no_heat_sink"
    assert main(["--schema", "result", "-o", str(dest)]) == 0
    assert json.loads(dest.read_bytes()) == schema_for("result")
    path.write_text('{"name":"x","name":"y"}', encoding="utf-8")
    assert main([str(path), "-o", str(dest)]) == 2


def test_old_core_is_not_silently_replaced():
    with (
        backend(SimpleNamespace(identity="old", lib=object())),
        pytest.raises(ValueError, match="Missing thermal support"),
    ):
        solve(example())


@pytest.mark.parametrize("name", ("plate", "hotspot", "electrothermal", "kicad-via"))
def test_native_matches_python_and_kicad_provenance(native_core, name):
    path = EXAMPLES / (name + ".thermal")
    ref = solve_file(path, include_field=True)
    with native_core.activate():
        actual = solve_file(path, include_field=True)
    verify(actual)
    assert actual["status"] == ref["status"] == "ok"
    assert actual["verdict"] == ref["verdict"]
    assert actual["backend"] == native_core.identity
    assert actual["task_sha256"] == ref["task_sha256"]
    for key in ("rth_k_per_w", "temperature_field_c", "site_temperature_c"):
        np.testing.assert_allclose(actual[key], ref[key], rtol=1e-9, atol=1e-9)
    if ref["electrical"]:
        assert actual["electrical"]["joule_w"] == pytest.approx(ref["electrical"]["joule_w"], rel=1e-9)
    if name == "kicad-via":
        assert len(actual["dc_provenance"]["kicad_sha256"]) == 64
        (link,) = actual["electrical"]["links"]
        assert link["kind"] == "via" and link["current_a"] == pytest.approx(2)
        assert link["loss_w"] > actual["electrical"]["ambient_links"][0]["loss_w"]


def test_native_triangle_partition_against_independent_polygon_intersection(native_core):
    grid = Grid(load_task(EXAMPLES / "plate.thermal"), 1)
    rng = np.random.default_rng(7051)
    triangles = rng.uniform(0, 100, (80, 3, 2))
    triangles[0] = [[0, 0], [100, 0], [0, 100]]
    triangles[1] = [[50, 25], [25, 25], [50, 75]]
    k, j, area = project(native_core, triangles, grid, len(triangles) * grid.plane)
    calculated = np.zeros((len(triangles), grid.plane))
    np.add.at(calculated, (k, j), area)
    polys = sh.polygons(triangles)
    reference = sh.area(sh.intersection(polys[:, None], grid.cells[None, :]))
    np.testing.assert_allclose(calculated, reference, atol=2e-11, rtol=1e-11)
