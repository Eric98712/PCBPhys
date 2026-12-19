"""The C++ backend is optional. Default tests never execute an untrusted job library."""

from __future__ import annotations

import ctypes as ct
import hashlib
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from benchmarks import pdn_standalone
from benchmarks.pdn_backend import JOBS, stress
from tools.build_pdn import build

from pcbphys.contract import decode, digest
from pcbphys.pdn import impedance, load_task, solve
from pcbphys.pdn.analysis import _code_hash
from pcbphys.pdn.cavity import prepare, sheet, terminations
from pcbphys.pdn.native import NativeTermination

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def native(tmp_path_factory):
    if not any(shutil.which(cc) for cc in ("g++", "clang++", "cl")):
        pytest.skip("C++17 is optional. Use a compiler to exercise the native ABI")
    dll = build(directory=tmp_path_factory.mktemp("test-pdn-lib"))
    backend = NativeTermination(dll)
    yield backend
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
    for p, q in zip(r["probes"], b["probes"], strict=True):
        assert p["verdict"] == q["verdict"]
        assert p["peak_mohm"] == pytest.approx(q["peak_mohm"], rel=1e-9)


def test_archived_source_and_timing():
    doc = decode((ROOT / "artifacts/pdn/backend.json").read_bytes())
    assert doc["result_sha256"] == digest({k: v for k, v in doc.items() if k != "result_sha256"})
    for file in [
        ROOT / "native/pdn/pcbphys_pdn.cpp",
        ROOT / "native/pdn/pcbphys_pdn.h",
        ROOT / "benchmarks/pdn_backend.py",
    ]:
        assert (
            hashlib.sha256(file.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            == doc["source_sha256"][file.name]
        )
    assert doc["trials"] >= 31
    for row in doc["timing"]:
        assert row["max_delta_ohm"] < 1e-10
        for name in ["adaptive_summary", "fixed_620"]:
            t = row[name]
            assert t["median_speedup"] == pytest.approx(t["numpy_median_ms"] / t["cpp_median_ms"])
