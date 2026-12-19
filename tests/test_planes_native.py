"""C++17 polygon reduction and sensitivity parity, ownership and refusal checks."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from benchmarks import planes_reference as ref

from pcbphys import planes
from pcbphys.contract import decode
from pcbphys.pdn.cavity import Unsupported
from pcbphys.planes import analysis, fem
from pcbphys.planes.__main__ import main


@pytest.mark.parametrize("case", ["polygon", "rectangle", "sensitivity", "uniform"])
def test_native_matches_reference_without_numerical_fallback(case, native_core, monkeypatch):
    task = ref.uniform_job() if case == "uniform" else planes.load_task(ref.JOBS / (case + ".json"))
    expected = planes.solve(task)

    def unexpected(*args, **kwargs):
        raise AssertionError("Unexpected fallback to a Python plane or sensitivity kernel")

    monkeypatch.setattr(analysis, "reference_model", unexpected)
    monkeypatch.setattr(analysis, "reference_change", unexpected)
    monkeypatch.setattr(analysis, "prepare", unexpected)
    monkeypatch.setattr(fem, "_assemble", unexpected)
    monkeypatch.setattr(fem, "_krylov", unexpected)
    with native_core.activate():
        result = planes.solve(task)
    planes.verify(result)
    assert result["backend"] == native_core.identity
    assert expected["status"] == result["status"] == "ok"
    assert expected["verdict"] == result["verdict"]
    assert result["task_sha256"] == expected["task_sha256"]
    for p, q in zip(expected["probes"], result["probes"], strict=True):
        assert p["verdict"] == q["verdict"]
        assert p["peak_mohm"] == pytest.approx(q["peak_mohm"], rel=5e-7)
        assert p["peak_hz"] == pytest.approx(q["peak_hz"], rel=1e-5)
    if "sensitivity" in result:
        rows = result["sensitivity"]["variables"]
        for a, b in zip(expected["sensitivity"]["variables"], rows, strict=True):
            for key in ("frequency", "magnitude"):
                assert a[key]["status"] == b[key]["status"]
                if b[key]["status"] == "ok":
                    assert b[key]["log_slope"] == pytest.approx(a[key]["log_slope"], abs=1e-5)
                    assert a[key]["direction"] == b[key]["direction"]
    if case == "uniform":
        exact = ref.uniform_reference(result["frequency_hz"])
        np.testing.assert_allclose(ref.values(result)[:, 0], exact, rtol=1e-10)
    elif case == "polygon":
        comparison = ref.compare(task.pdn, result, 0.5)
        assert max(row["max_relative_complex_difference"] for row in comparison) < 0.02


def test_native_immutable_geometry_cache_and_concurrent_termination_changes(native_core):
    task = planes.load_task(ref.JOBS / "polygon.json")
    kernel = native_core.planes
    kernel.clear_cache()
    jobs = []
    for value in (95.0, 100.0, 105.0):
        changed = task.model_copy(deep=True)
        changed.pdn.shunts[-1].c_nf = value
        jobs.append(changed)

    def run(t):
        with native_core.activate():
            result = planes.solve(t)
            return result["probes"][0]["peak_hz"], result["result_sha256"]

    expected = [run(t) for t in jobs]
    assert np.all(np.diff([v[0] for v in expected]) < 0)
    assert kernel.model.cache_info().misses == 2
    with ThreadPoolExecutor(max_workers=3) as pool:
        assert list(pool.map(run, jobs * 2)) == expected * 2
    assert kernel.model.cache_info().hits >= 16
    native_core.clear_cache()
    assert kernel.model.cache_info().currsize == 0


def test_native_rejects_peak_switch_and_boundary_ambiguity(native_core):
    f = np.array([5, 9.8, 10, 10.2, 11, 11.8, 12, 12.2, 20])
    a = np.array([1, 5, 10, 6, 2, 5, 8, 5, 1])
    b = a.copy()
    b[[2, 6]] = [8, 10]
    rows = [(f, amp, np.zeros_like(f)) for amp in (a, a, a, b, b)]
    with pytest.raises(Unsupported) as caught:
        native_core.planes.sensitivity(rows, 0.1)
    assert caught.value.reason == "peak_switch"
    with pytest.raises(Unsupported) as caught:
        native_core.planes.sensitivity([(f, a, np.full_like(f, 1.1))] * 5, 0.1)
    assert caught.value.reason == "unresolved_peak"


def test_native_mesh_and_rom_refusals(native_core):
    task = planes.load_task(ref.JOBS / "rectangle.json")
    with native_core.activate():
        task.pdn.settings.steps = 4
        assert planes.solve(task)["reason"] == "order_convergence"
        task.pdn.settings.steps = 8
        task.pdn.settings.mesh_rtol = 1e-5
        assert planes.solve(task)["reason"] == "mesh_convergence"


def test_native_full_matrix_matches_python_at_common_points(native_core):
    task = planes.load_task(ref.JOBS / "polygon.json")
    frequencies = np.geomspace(1e4, 3e7, 101)
    expected = planes.impedance(task, frequencies)
    with native_core.activate():
        actual = planes.impedance(task, frequencies)
    np.testing.assert_allclose(expected.z_ohm, actual.z_ohm, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(
        expected.spatial_indicator_ohm, actual.spatial_indicator_ohm, rtol=1e-8, atol=1e-12
    )


def test_native_cli(native_core, tmp_path):
    path = tmp_path / "study.json"
    args = [str(ref.JOBS / "polygon.json"), "--core", str(native_core.path), "-o", str(path)]
    assert main(args) == 0
    result = decode(path.read_bytes())
    assert result["backend"] == native_core.identity
    planes.verify(result)
