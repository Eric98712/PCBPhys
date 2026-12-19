"""The C++ backend is optional. Default tests never execute an untrusted job library."""

from __future__ import annotations

import ctypes as ct
import decimal
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import jsonschema
import numpy as np
import pytest
from benchmarks import pdn_adaptive, pdn_backend, pdn_standalone
from benchmarks.pdn_backend import JOBS, stress
from tools.build_pdn import build

from pcbphys.contract import decode, digest
from pcbphys.pdn import PdnTask, analysis, impedance, load_task, solve
from pcbphys.pdn.analysis import _code_hash
from pcbphys.pdn.cavity import prepare, sheet, terminations
from pcbphys.pdn.contract import schema_for, verify
from pcbphys.pdn.native import NativeTermination
from pcbphys.pdn.sweep import target
from pcbphys.review.stream import Reviewer

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def native(tmp_path_factory):
    if not any(shutil.which(cc) for cc in ("g++", "clang++", "cl")):
        pytest.skip("C++17 is optional. Use a compiler to exercise the native ABI")
    dll = build(directory=tmp_path_factory.mktemp("test-pdn-lib"))
    backend = NativeTermination(dll)
    try:
        yield backend
    finally:
        backend.clear_cache()
        # The handle must not prevent temporary directory cleanup on Windows.
        if os.name == "nt":
            import _ctypes

            _ctypes.FreeLibrary(backend.lib._handle)


def test_backend_rejects_arbitrary_job_path(tmp_path):
    path = tmp_path / "settings.pdn"
    path.write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError):
        NativeTermination(path)


def test_standalone_record_binds_native_sources_and_fixtures():
    saved = decode((ROOT / "artifacts/pdn/standalone.json").read_bytes())
    assert saved["source_sha256"] == pdn_standalone.sources()
    assert saved["code_sha256"] == _code_hash()
    assert saved["result_sha256"] == digest({k: v for k, v in saved.items() if k != "result_sha256"})
    for name, case in saved["cases"].items():
        job = load_task(JOBS / (name + ".pdn"))
        assert case["task_sha256"] == digest(job.model_dump(mode="json"))
        assert case["entries"] == len(job.ports) ** 2 * pdn_standalone.CASES[name]
        assert sum(case["matched_limits"].values()) == case["samples"]
        assert case["max_complex_difference_ohm"] < 1e-11


def test_standalone_driver_from_an_unrelated_working_directory(tmp_path, monkeypatch):
    if not any(shutil.which(cc) for cc in ("g++", "clang++", "cl")):
        pytest.skip("C++17 compiler required to reproduce the standalone demonstration")
    monkeypatch.chdir(tmp_path)
    program = build(directory=tmp_path / "C++ plane demo", example=True)
    report = pdn_standalone.run(program)
    control = decode((ROOT / "artifacts/pdn/standalone.json").read_bytes())["cases"]
    assert sum(c["entries"] for c in report["cases"].values()) == 91029
    for name, case in report["cases"].items():
        assert case["matched_limits"] == control[name]["matched_limits"]
        assert case["peak_mohm"] == pytest.approx(control[name]["peak_mohm"], rel=1e-8)
        assert case["max_complex_difference_ohm"] < 1e-10
        for p in case["adaptive"]["probes"]:
            assert sum(p["matched_limits"].values()) == case["adaptive"]["frequencies"]
            assert p["max_complex_difference_ohm"] < 1e-10
    variants = report["cases"]["shared"]["variants"]["sense"]
    assert len(variants) == 9 and all(p["verdict"] == "fail" for p in variants)
    assert [(p["c_nf"], p["l_nh"]) for p in variants if p["point_limit"] == "below"] == [(140, 1.2)]
    assert report["cases"]["cavity"]["peak_hz"] != report["cases"]["cavity"]["worst_hz"]
    assert report["cases"]["shared"]["matched_limits"]["inconclusive"] == 1
    bad = subprocess.run([str(program), "unknown"], capture_output=True, timeout=20, check=False)
    assert bad.returncode == 2 and b"Usage:" in bad.stderr
    assert not list(tmp_path.glob("*.csv"))


def test_abi_native_shapes_and_invalid_status(native):
    s = np.ones((3, 4, 4))
    d = np.ones((3, 4))
    c = np.ones(3)
    for bad in ((d, d, c), (s, d[:, :1], c), (s, d, c[:-1]), (s[:, :, :2], d, c)):
        with pytest.raises(ValueError):
            native(*bad)
    with pytest.raises(ArithmeticError):
        native(s, 0 * d, 0 * c)
    s[0, 0, 0] = np.nan
    with pytest.raises(ArithmeticError):
        native(s, d, c)
    assert native.run(0, 1, None, None, None, None, ct.byref(ct.c_double())) == 1


def test_port_counts_and_alternating_threads(native):
    report = stress(native)
    assert len(report["cases"]) == 16
    assert max(v["max_delta_ohm"] for v in report["cases"]) < 1e-10
    assert sum(v["matrix_entries"] for v in report["cases"]) == 37 * sum(n * n for n in range(1, 17))
    assert report["shared_instance_thread_calls"] == 16


@pytest.mark.parametrize("name", ["shared", "cavity", "budget"])
def test_accepted_outputs_match_native(native, name):
    job = load_task(JOBS / (name + ".pdn"))
    f = np.geomspace(job.sweep.start_hz, job.sweep.stop_hz, 620)
    expansion = prepare(job)
    z, y = sheet(job.plane, f)
    d = terminations(job, f)
    with pytest.raises(ValueError):
        native.block(expansion, z[:-1], y, d)
    with pytest.raises(ArithmeticError):
        native.block(expansion, z * 1e14, y, d)
    for a in [expansion.low_weights, expansion.moments, expansion.omitted_energy]:
        assert not a.flags.writeable
    py = impedance(job, f)
    cp = impedance(job, f, solver=native)
    assert py.accepted and cp.accepted
    np.testing.assert_allclose(py.z_ohm, cp.z_ohm, atol=1e-11, rtol=2e-10)
    np.testing.assert_allclose(py.truncation_ohm, cp.truncation_ohm, atol=1e-12, rtol=2e-9)
    r, b = solve(job), solve(job, solver=native)
    assert r["verdict"] == b["verdict"] and r["task_sha256"] == b["task_sha256"]
    assert b["backend"].startswith("cpp17/2:")
    assert b["quality"]["frequency_backend"] == "cpp17_adaptive_v1"
    assert b["quality"]["passivity_check"] == "shifted_hermitian_cholesky"
    assert "min_hermitian_eigenvalue_ohm" not in b["quality"]
    assert not b["quality"]["continuous_band_proof"]
    verify(b)
    jsonschema.validate(b, schema_for("result"))
    hz = np.array(b["frequency_hz"])
    assert hz[0] == job.sweep.start_hz and hz[-1] == job.sweep.stop_hz and np.all(np.diff(hz) > 0)
    assert len(hz) == b["quality"]["points"] > b["quality"]["base_points"]
    matrix = impedance(job, hz)
    assert matrix.accepted
    ids = [p.id for p in job.ports]
    for p, q, spec in zip(r["probes"], b["probes"], job.probes, strict=True):
        assert p["verdict"] == q["verdict"]
        assert p["peak_mohm"] == pytest.approx(q["peak_mohm"], rel=1e-9)
        assert p["worst_ratio"] == pytest.approx(q["worst_ratio"], rel=1e-9)
        c = q["curve"]
        obs, drive = ids.index(spec.observe), ids.index(spec.drive)
        actual = np.array(c["real_mohm"]) + 1j * np.array(c["imag_mohm"])
        np.testing.assert_allclose(actual, matrix.z_ohm[:, obs, drive] * 1000, atol=1e-8, rtol=1e-9)
        np.testing.assert_allclose(c["target_mohm"], target(spec, hz), rtol=1e-13)
        np.testing.assert_allclose(
            c["spatial_bound_mohm"], matrix.truncation_ohm[:, obs, drive] * 1000, atol=1e-9, rtol=1e-8
        )
        if isinstance(spec.target_mohm, list):
            assert all(k.hz in hz for k in spec.target_mohm)
        above = np.abs(actual) > c["target_mohm"]
        for band in q["sampled_excess_bands"]:
            start = np.searchsorted(hz, band["first_sample_hz"])
            end = np.searchsorted(hz, band["last_sample_hz"])
            assert above[start : end + 1].all()
            assert band["previous_in_limit_hz"] == (hz[start - 1] if start else None)
            assert band["next_in_limit_hz"] == (hz[end + 1] if end + 1 < len(hz) else None)
            assert start == 0 or not above[start - 1]
            assert end + 1 == len(hz) or not above[end + 1]
    if name == "cavity":
        assert q["peak_hz"] != q["worst_hz"]


def test_complete_native_scan_skips_python_geometry_and_legacy_fallback(native, monkeypatch):
    job = load_task(JOBS / "shared.pdn")
    old_library = SimpleNamespace(
        **{
            name: getattr(native.lib, name)
            for name in ("pcbphys_pdn_abi", "pcbphys_pdn_block", "pcbphys_pdn_terminate")
        }
    )
    # Simulate a base ABI 2 library without the extension.
    with monkeypatch.context() as m:
        m.setattr(ct, "CDLL", lambda _: old_library)
        old = NativeTermination(native.lib._name)
    assert old.sweep is None
    plain = solve(job, include_curves=False, solver=old)
    assert "frequency_backend" not in plain["quality"]

    def unexpected(*args):
        pytest.fail("Adaptive native path must own geometry and frequency selection")

    monkeypatch.setattr(analysis, "sweep", unexpected)
    monkeypatch.setattr(analysis, "prepare", unexpected)
    native.clear_cache()
    result = solve(job, include_curves=False, solver=native)
    assert result["verdict"] == plain["verdict"] == "fail"
    assert "frequency_hz" not in result
    for a, b in zip(plain["markers"], result["markers"], strict=True):
        assert a["frequency_hz"] == pytest.approx(b["frequency_hz"])
        assert a["drive_mm"] == b["drive_mm"] and a["at_mm"] == b["at_mm"]


@pytest.mark.parametrize("ppd", [16, 17, 21, 64])
def test_native_narrow_loaded_pole(native, ppd):
    d = load_task(JOBS / "shared.pdn").model_dump()
    d["plane"]["tan_delta"] = 0
    d["ports"] = [{"id": "A", "at_mm": [42, 32], "size_mm": [64, 44]}]
    d["shunts"] = [dict(d["shunts"][0], port="A", r_mohm=1e-4, l_nh=1000)]
    d["probes"] = [{"id": "self", "drive": "A", "observe": "A", "target_mohm": 1e9}]
    d["sweep"].update(start_hz=1e6, points_per_decade=ppd)
    result = solve(d, solver=native)
    p = result["probes"][0]
    cap = 8.8541878188e-12 * 4.1 * 0.064 * 0.044 / 0.00015
    assert p["peak_hz"] == pytest.approx(1 / (2 * np.pi * np.sqrt(1e-6 * cap)), rel=2e-10)
    assert p["peak_mohm"] == pytest.approx(1e4 / cap, rel=2e-5)
    assert p["peak_stable"] and result["verdict"] == "fail" and len(result["markers"]) == 1


def test_cache_tracks_geometry_but_reuses_branch_variants(native):
    job = load_task(JOBS / "shared.pdn").model_dump()
    native.clear_cache()
    a = solve(job, solver=native)
    job["shunts"][2].update(c_nf=140, l_nh=1.2)
    job["probes"][1]["target_mohm"] = 1000
    b = solve(job, solver=native)
    assert native.sweep.model.cache_info().hits == 1
    assert a["probes"][1]["peak_mohm"] != b["probes"][1]["peak_mohm"]
    assert b["probes"][1]["verdict"] == "pass" and len(b["markers"]) == 1
    job["ports"][2]["at_mm"][0] -= 2
    job["probes"][1]["target_mohm"] = 25
    job["probes"].append(dict(job["probes"][1], id="reverse", drive="SENSE", observe="LOAD"))
    c = solve(job, solver=native)
    assert native.sweep.model.cache_info().misses == 2
    assert c["probes"][1]["peak_mohm"] == pytest.approx(c["probes"][2]["peak_mohm"])
    assert c["markers"][1]["at_mm"] == c["markers"][2]["drive_mm"] == [50, 46]
    # A new snapshot must never overwrite a previous reply.
    verify(a)
    verify(b)


def test_native_and_python_close_knots_preserve_the_frequency_ratio(native):
    # At 1.4 MHz these valid target endpoints are separated by about 1.4 mHz.
    d = load_task(JOBS / "budget.pdn").model_dump()
    a, b = 1.4e6, 1.4e6 * (1 + 1.001e-9)
    d["probes"][1]["target_mohm"] = [
        {"hz": f, "mohm": v} for f, v in ((1e4, 160), (a, 160), (b, 1.6), (3e6, 1.6))
    ]
    job = PdnTask.model_validate(d)
    samples, *_ = native.sweep(job)
    hz = samples.f
    interior = np.flatnonzero((hz > a) & (hz < b))
    assert len(interior) >= 1
    py = target(job.probes[1], hz)
    np.testing.assert_allclose(samples.goals[:, 1], py, atol=0, rtol=1e-13)
    with decimal.localcontext() as context:
        context.prec = 55
        left, right = map(decimal.Decimal.from_float, (a, b))
        for i in interior:
            t = (decimal.Decimal.from_float(float(hz[i])) / left).ln() / (right / left).ln()
            expected = decimal.Decimal(160) * decimal.Decimal("0.01") ** t
            assert py[i] == pytest.approx(float(expected), rel=1e-13, abs=0)


@pytest.mark.parametrize("last", [67, 68, 69, 70, 71, 72])
def test_modal_groups_and_partial_tail_match_independent_numpy_grid(native, last):
    d = load_task(JOBS / "cavity.pdn").model_dump()
    d["plane"]["size_mm"] = [100, 100]
    d["settings"]["modes"] = last
    job = PdnTask.model_validate(d)
    samples, quality, *_ = native.sweep(job)
    assert quality["highest_mode_xy"] == [last, last]
    expected = impedance(job, samples.f)
    assert expected.accepted
    np.testing.assert_allclose(samples.z[:, 0] * 1e-3, expected.z_ohm[:, 1, 0], rtol=2e-10, atol=1e-11)
    np.testing.assert_allclose(
        samples.delta[:, 0] * 1e-3, expected.truncation_ohm[:, 1, 0], rtol=2e-9, atol=1e-12
    )


def test_parallel_sweeps_can_evict_geometry_while_other_threads_are_reading(native):
    jobs = []
    for i in range(13):
        job = load_task(JOBS / "shared.pdn").model_dump()
        job["ports"][2]["at_mm"][0] -= 0.7 * i
        job["shunts"][2]["c_nf"] += 8 * i
        job["settings"]["modes"] = 96
        jobs.append(PdnTask.model_validate(job))

    def evaluate(job):
        return solve(job, solver=native, include_curves=False)["result_sha256"]

    expected = list(map(evaluate, jobs))
    assert len(set(expected)) == len(jobs)
    native.clear_cache()
    with ThreadPoolExecutor(max_workers=4) as pool:
        assert list(pool.map(evaluate, jobs * 4)) == expected * 4
    info = native.sweep.model.cache_info()
    assert info.currsize == info.maxsize == 8 and info.misses >= len(jobs)


@pytest.mark.parametrize("reason", ["modal_budget", "thin_gap"])
def test_native_model_exclusions_abstain_without_markers(native, reason):
    d = load_task(JOBS / "shared.pdn").model_dump()
    if reason == "modal_budget":
        d["settings"]["modes"] = 16
        d["sweep"]["stop_hz"] = 1e10
    else:
        d["plane"]["dielectric_mm"] = 2
    for args in ({}, {"solver": native}):
        r = solve(d, **args)
        assert r["status"] == "abstain" and r["reason"] == reason
        assert not r["markers"] and not r["probes"]


def test_ambiguous_native_limit_withholds_feedback(native):
    job = load_task(JOBS / "budget.pdn").model_dump()
    peak = solve(job, solver=native)["probes"][0]["peak_mohm"]
    job["probes"] = [{"id": "self", "observe": "LOAD", "drive": "LOAD", "target_mohm": peak}]
    r = solve(job, solver=native)
    assert r["status"] == "abstain" and r["probes"][0]["ambiguous_samples"] > 0
    assert not r["markers"]
    short = Reviewer(JOBS, solver=native).review({"id": "near", "task": job})
    assert short["metrics"] is None and short["verdict"] == "inconclusive"
    assert short["reasons"] == ["unresolved_threshold_or_peak"]


@pytest.mark.parametrize("invalid", [("pass", 0, -1), ("fail", 0, -1), ("fail", 0, 0)])
def test_disagreeing_second_native_probe_withdraws_first_marker(native, invalid):
    def inconsistent(job):
        samples, quality, changes, decisions = native.sweep(job)
        decisions[1] = invalid
        return samples, quality, changes, decisions

    result = solve(load_task(JOBS / "shared.pdn"), solver=SimpleNamespace(sweep=inconsistent))
    assert result["reason"] == "native_limit_mismatch" and result["status"] == "abstain"
    assert not result["markers"] and not result["probes"] and "frequency_hz" not in result


def test_native_review_reads_board_without_edits(native):
    ex = ROOT / "examples/jlceda"
    files = [p for p in (ex / "Probe").rglob("*") if p.is_file()]
    before = {p: p.read_bytes() for p in files}
    req = {"id": "pdn", "path": "plane.jlc"}
    py = Reviewer(ex).review(req)
    cpp = Reviewer(ex, solver=native).review(req)
    assert cpp["quality"]["frequency_backend"] == "cpp17_adaptive_v1"
    assert cpp["source"]["task_sha256"] == py["source"]["task_sha256"]
    assert cpp["verdict"] == py["verdict"] == "fail"
    for a, b in zip(py["markers"], cpp["markers"], strict=True):
        for k in ("port", "pad_id", "drive_pad_id", "at_mm", "drive_mm", "root_cause"):
            assert a[k] == b[k]
        assert b["frequency_hz"] == pytest.approx(a["frequency_hz"])
    assert before == {p: p.read_bytes() for p in (ex / "Probe").rglob("*") if p.is_file()}


def test_archived_source_and_timing():
    doc = decode((ROOT / "artifacts/pdn/backend.json").read_bytes())
    assert doc["result_sha256"] == digest({k: v for k, v in doc.items() if k != "result_sha256"})
    assert doc["source_sha256"] == pdn_backend.sources()
    assert doc["code_sha256"] == _code_hash()
    assert doc["trials"] >= 31
    for row in doc["timing"]:
        assert row["max_delta_ohm"] < 1e-10
        for name in ["adaptive_summary", "rebuild_summary", "fixed_620"]:
            t = row[name]
            assert t["median_speedup"] == pytest.approx(t["numpy_median_ms"] / t["cpp_median_ms"])
            if name != "fixed_620":
                assert t["speedup_over_block"] == pytest.approx(
                    t["block_median_ms"] / t["cpp_median_ms"]
                )


def test_native_adaptive_parameter_sweep_and_closed_form_replay(native):
    saved = decode((ROOT / "artifacts/pdn/adaptive.json").read_bytes())
    assert saved["source_sha256"] == pdn_adaptive.sources() and saved["code_sha256"] == _code_hash()
    assert saved["result_sha256"] == digest({k: v for k, v in saved.items() if k != "result_sha256"})
    for (name, job), archived in zip(pdn_adaptive.fixtures(), saved["cases"], strict=True):
        row = pdn_adaptive.compare(name, job, native)
        for key in ("id", "task_sha256", "verdict", "markers", "probes"):
            assert row[key] == archived[key], (key, name)
        if "analytic" in row:
            assert row["analytic"]["max_relative_complex_difference"] < 1e-5
