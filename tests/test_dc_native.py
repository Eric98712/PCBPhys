"""C++ P1 sheet, shell and contact response, geometry reuse and refusal behavior."""

from __future__ import annotations

import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from hashlib import sha256
from math import tanh
from pathlib import Path

import jsonschema
import numpy as np
import pytest
from benchmarks.compare import fixture_job
from benchmarks.dc_native import _compare

from pcbphys import bounds, elements, flux, system
from pcbphys.dc_mesh import MeshCache
from pcbphys.dc_native import _Input, _Output
from pcbphys.discretize import discretize
from pcbphys.evaluate import solve
from pcbphys.geometry import prepare
from pcbphys.report_schema import report_schema
from pcbphys.schema import load_job

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def _task(name="strip"):
    job = load_job(EXAMPLES / (name + ".json"))
    job.settings.levels = 2
    return job


def _stats(core):
    return core.dc.stats()["dc_mesh"]


@pytest.mark.parametrize(
    "name",
    [
        "strip",
        "underresolved",
        "shared_return",
        "kelvin",
        "via_pair",
        "kicad/dc_via_shell",
        "multilayer/supply-4",
        "multilayer/supply-6-shell",
    ],
)
def test_native_dc_end_to_end(native_core, monkeypatch, name):
    path = EXAMPLES / (name + ".json")
    job = _task(name)
    reference = solve(job, base_dir=path.parent)

    def unexpected(*args, **kwargs):
        raise AssertionError("Unexpected Python numerical fallback")

    monkeypatch.setattr(system, "_assemble", unexpected)
    monkeypatch.setattr(system, "_loss_grams", unexpected)
    monkeypatch.setattr(bounds, "splu", unexpected)
    monkeypatch.setattr(flux, "_interior_edges", unexpected)
    monkeypatch.setattr(elements, "_midpoints", unexpected)
    native_core.dc.clear()
    with native_core.activate():
        result = solve(job, base_dir=path.parent)
    assert result.solution.native is native_core.dc
    before, after = reference.report, result.report
    assert "backend" not in before["provenance"]
    assert after["provenance"]["backend"] == native_core.identity
    assert after["status"] == before["status"]
    assert after["quality"]["reasons"] == before["quality"]["reasons"]
    jsonschema.Draft202012Validator(report_schema()).validate(after)
    _compare(reference.solution, result.solution)
    for attr in ("xy", "triangles", "tri_layers", "dof", "area", "grad"):
        np.testing.assert_array_equal(
            getattr(reference.solution.domain, attr), getattr(result.solution.domain, attr)
        )
    for key in ("lower_power_matrix_ohm", "upper_power_matrix_ohm"):
        bounds_ref = before["quality"]["variational_bounds"]
        if bounds_ref["available"]:
            np.testing.assert_allclose(
                after["quality"]["variational_bounds"][key], bounds_ref[key], atol=1e-11
            )
    if after["status"] != "ok":
        with pytest.raises(ValueError, match="numerically accepted"):
            _ = result.network
    else:
        np.testing.assert_allclose(result.network.z_ohm, reference.network.z_ohm, atol=1e-11)
    # Fields are intentionally requested after leaving the activation context.
    case = after["cases"][-1]["id"]
    expected, actual = reference.fields(case), result.fields(case)
    assert expected.keys() == actual.keys()
    for key, values in actual.items():
        if values.dtype.kind == "f":
            tol = 1e-6 if key.endswith("j_a_per_mm2") else 1e-10
            np.testing.assert_allclose(values, expected[key], atol=tol, rtol=2e-8)
        else:
            np.testing.assert_array_equal(values, expected[key])


def test_contact_mass_and_dependent_drive_against_analytic_solution(native_core):
    # Two one-square transfer lengths at the ends of a 20 x 6 mm sheet.
    job = _task().model_dump()
    resistance = 1.724e-8 / 35e-6
    for contact, x in zip(job["contacts"], (0.0, 19.0), strict=True):
        contact.update(
            mode="interface",
            edge_mm=None,
            outline_mm=[[x, 0], [x + 1, 0], [x + 1, 6], [x, 6]],
            contact_ohm_mm2=resistance,
        )
    job["ports"].append({"id": "reverse", "positive": "F-", "negative": "F+"})
    job["settings"]["max_edge_mm"] = 0.34
    reference = solve(job)
    with native_core.activate():
        result = solve(job)
    _compare(reference.solution, result.solution)
    expected = resistance * (18 + 2 / tanh(1.0)) / 6
    np.testing.assert_allclose(result.solution.z, expected * np.array([[1, -1], [-1, 1]]), rtol=3e-4)
    assert min(gram[0, 0] for gram in result.solution.interface_loss.values()) > 0
    assert abs(result.solution.checks["min_symmetric_eigenvalue_ohm"]) < 1e-12


def test_nonnumerical_input_and_abi_guards(native_core):
    kernel = native_core.dc
    assert kernel._solve(None, None) == 1
    assert kernel._solve(ct.byref(_Input()), ct.byref(_Output())) == 1
    job = _task()
    board = prepare(job)
    d = discretize(board, 0.8)
    with pytest.raises(ValueError, match="32 million|Too many simultaneous"):
        kernel.solve(board, replace(d, n=32_000_001), [])
    invalid = d.triangles.copy()
    invalid[0, 1] = len(d.xy)
    with pytest.raises(ValueError, match="Invalid native DC"):
        kernel.solve(board, replace(d, triangles=invalid), [])
    with pytest.raises(ValueError, match="shape"):
        kernel.solve(board, replace(d, grad=d.grad[:-1]), [])
    bad = d.sheet_s.copy()
    bad[0] = np.nan
    with pytest.raises(ValueError, match="Invalid native DC"):
        kernel.solve(board, replace(d, sheet_s=bad), [])
    with pytest.raises(ValueError, match="shorted"):
        kernel.solve(board, replace(d, taps={**d.taps, "F-": d.taps["F+"]}), [])


def test_high_contrast_bridge_and_residual_refinement(native_core):
    # The large offset of the second copper island challenges G @ X.
    job = _task("kelvin")
    job.settings.levels = 1
    job.resistors = job.resistors[:1]
    job.resistors[0].resistance_ohm = 1000
    with native_core.activate():
        result = solve(job)
    checks = result.solution.checks
    expected = 1000 + 4 * 1.724e-8 / 35e-6
    assert result.solution.z[0, 0] == pytest.approx(expected, rel=1e-9)
    assert checks["passed"] and checks["max_kcl_a_per_unit_a"] < 1e-7
    assert 0 <= checks["iterative_refinements"] <= 3
    if checks["iterative_refinements"]:
        assert checks["max_kcl_a_per_unit_a"] < checks["initial_matrix_residual_a"]
    assert "mesh_refinement_missing" in result.report["quality"]["reasons"]


def test_maximum_dependent_columns_and_empty_observation(native_core):
    job = _task().model_dump()
    job.update(probes=[], observations=[])
    job["settings"].update(max_edge_mm=10, levels=1)
    signs = [1]
    for k in range(1, 128):
        a, b = ("F+", "F-") if k % 2 else ("F-", "F+")
        job["ports"].append({"id": f"p{k}", "positive": a, "negative": b})
        signs.append(1 if k % 2 else -1)
    with native_core.activate():
        result = solve(job)
    assert result.solution.h.shape == (0, 128)
    assert result.solution.checks["passed"]
    expected = np.outer(signs, signs) * (20 / 6 * 1.724e-8 / 35e-6)
    np.testing.assert_allclose(result.solution.z, expected, atol=1e-13)


@pytest.mark.parametrize("invalid", ["port", "observation", "idle", "kelvin", "valid"])
def test_island_labels_and_rejections(native_core, invalid):
    job = _task().model_dump()
    job["copper"].append(
        {"layer": "F.Cu", "net": "PWR", "outline_mm": [[22, 0], [24, 0], [24, 6], [22, 6]]}
    )
    for name, x in (("left", 22), ("right", 24)):
        job["contacts"].append({"id": name, "layer": "F.Cu", "net": "PWR", "edge_mm": [[x, 0], [x, 6]]})
    if invalid == "port":
        job["ports"][0]["positive"] = "left"
    if invalid == "observation":
        job["observations"][0]["positive"] = "left"
    if invalid == "idle":
        job["observations"][0].update(positive="left", negative="right")
    if invalid == "kelvin":
        job["resistors"].append(
            {"id": "R", "positive": "left", "negative": "right", "resistance_ohm": 0.001}
        )
        job["observations"][0]["kelvin"] = {"resistor": "R"}
    if invalid == "valid":
        with native_core.activate():
            result = solve(job)
        assert result.solution.stats["physical_components"] == 2
        assert result.solution.stats["driven_components"] == 1
        assert any("unexcited" in warning for warning in result.report["warnings"])
        return
    with pytest.raises(ValueError) as before:
        solve(job)
    with native_core.activate(), pytest.raises(ValueError) as after:
        solve(job)
    assert str(after.value) == str(before.value)


def test_no_cached_numerics_and_exact_node_budget(native_core):
    job = _task()
    native_core.dc.clear()
    with native_core.activate():
        first = solve(job)
        original = first.solution.z[0, 0]
        first.solution.x[:] = np.nan
        first.solution.domain.xy[:] = np.nan
        first.solution.domain.triangles[:] = -1
        job.temperature_c = 60
        job.probes[0].at_mm[0] += 1.0
        second = solve(job)
        assert _stats(native_core)["hits"] == 2
        assert second.solution.z[0, 0] == pytest.approx(original * (1 + 0.00393 * 40), rel=1e-10)
        assert second.solution.h[0, 0] == pytest.approx(second.solution.z[0, 0] * 13 / 20, rel=1e-10)
        job.settings.max_nodes = len(second.solution.domain.xy) - 1
        with pytest.raises(ValueError, match="max_nodes"):
            solve(job)
        native_core.dc.clear()
        with pytest.raises(ValueError, match="max_nodes"):
            solve(job)


@pytest.mark.parametrize(
    ("edit", "hits"),
    [
        ("copper", 4),
        ("electrode", 4),
        ("drill", 0),
        ("thickness", 4),
        ("edge", 0),
        ("plating", 0),
        ("via", 0),
        ("sides", 0),
        ("via_model", 0),
    ],
)
def test_incremental_mesh_changes_match_fresh_solution(native_core, edit, hits):
    job = _task("via_pair")
    job.settings.max_edge_mm = 0.55
    native_core.dc.clear()
    with native_core.activate():
        solve(job)
        if edit == "copper":
            job.copper[0].outline_mm[2][0] += 0.25
        elif edit == "electrode":
            job.contacts[1].edge_mm[1][0] -= 0.5
        elif edit == "drill":
            job.vias[0].drill_mm += 0.05
        elif edit == "thickness":
            job.layers[0].thickness_um = 18
        elif edit == "edge":
            job.settings.max_edge_mm = 0.54
        elif edit == "plating":
            job.vias[0].plating_um = 18
        elif edit == "via":
            job.vias[1].at_mm[0] += 0.05
        elif edit == "sides":
            job.settings.via_sides = 64
        elif edit == "via_model":
            job.vias[0].model = "shell"
        warm = solve(job)
        assert _stats(native_core)["hits"] == hits
        native_core.dc.clear()
        fresh = solve(job)
        assert fresh.report == warm.report
        np.testing.assert_array_equal(fresh.solution.x, warm.solution.x)


def test_kicad_same_path_changed_bytes_invalidate_only_affected_layers(native_core, tmp_path):
    job = _task("kicad/dc_via")
    path = tmp_path / job.kicad.path
    raw = (EXAMPLES / "kicad" / job.kicad.path).read_bytes()
    native_core.dc.clear()
    with native_core.activate():
        previous = []
        for data, hits in (
            (raw, 0),
            (raw.replace(b"fixture", b"sample!"), 4),
            (raw.replace(b"(width 1)", b"(width 0.9)", 1), 2),
            (raw.replace(b"(drill 0.5)", b"(drill 0.4)"), 0),
        ):
            path.write_bytes(data)
            count = _stats(native_core)["hits"]
            result = solve(job, base_dir=tmp_path)
            assert path.read_bytes() == data
            assert result.report["provenance"]["kicad_sha256"] == sha256(data).hexdigest()
            assert _stats(native_core)["hits"] - count == hits
            previous.append(result.solution.z[0, 0])
    assert previous[1] == previous[0] and previous[2] > previous[0] and previous[3] != previous[0]


def test_refinement_lineage_and_immutable_snapshots(native_core):
    board = prepare(_task())
    cache = native_core.dc.meshes
    native_core.dc.clear()
    with native_core.activate():
        meshes = {}
        discretize(board, 0.8, meshes=meshes)
        nested = discretize(board, 0.4, meshes=meshes)
        assert cache.stats()["entries"] == 2
        # A fresh base at the same nominal edge is not its nested counterpart.
        direct = discretize(board, 0.4)
        assert cache.stats()["entries"] == 3
        assert len(nested.xy) != len(direct.xy)
        reused = {}
        discretize(board, 0.8, meshes=reused)
        with pytest.raises(ValueError):
            reused["F.Cu"].xy_mm.flags.writeable = True
        assert cache.stats()["hits"] == 1


def test_lru_limits_and_clear(native_core, monkeypatch):
    kernel = native_core.dc
    monkeypatch.setattr(kernel, "meshes", MeshCache(max_entries=1))
    with native_core.activate():
        solve(_task())
    stats = _stats(native_core)
    assert (stats["entries"], stats["evictions"]) == (1, 1)
    assert 0 < stats["bytes"] <= stats["max_bytes"]
    kernel.clear()
    assert all(_stats(native_core)[k] == 0 for k in ("entries", "bytes", "hits", "misses"))
    monkeypatch.setattr(kernel, "meshes", MeshCache(max_bytes=1))
    with native_core.activate():
        solve(_task())
    assert _stats(native_core)["oversized"] == 2
    assert _stats(native_core)["entries"] == 0


def test_parallel_native_geometry_and_sparse_solve(native_core):
    tasks = [fixture_job(name, 0.8, 2) for name in ("strip", "slot", "side_notch", "constriction")]

    def run(i):
        with native_core.activate():
            return solve(tasks[i]).report["result_sha256"]

    expected = [run(i) for i in range(4)]
    native_core.dc.clear()
    indices = [0, 0, 1, 3, 2, 1, 3, 2, 0, 1, 2, 3]
    with ThreadPoolExecutor(max_workers=4) as pool:
        assert list(pool.map(run, indices)) == [expected[i] for i in indices]
    assert _stats(native_core)["entries"] == 8
