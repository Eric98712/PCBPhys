"""Native unknown-load kernels, independently checked denominators and shared receivers."""

from __future__ import annotations

import ctypes as ct
import io
import json
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from importlib import import_module
from pathlib import Path

import numpy as np
import pytest
from jsonschema import Draft202012Validator

from pcbphys.caprange import RESULT as RANGE_RESULT
from pcbphys.caprange import evaluate
from pcbphys.contract import digest
from pcbphys.core import current
from pcbphys.coupling import CouplingTask, solve
from pcbphys.coupling.export import accepted_arrays
from pcbphys.loads import LoadCase, LoadStudy, _prepare
from pcbphys.loads.dominance import compare_disk
from pcbphys.loads.native import _Fixed, _network, _ptr, _Scan
from pcbphys.loads.network import RC, Reduced, parallel_rc, passive_disk, reduce_ports
from pcbphys.loads.paired import compare_range
from pcbphys.loads.report import RESULT
from pcbphys.loads.schema import CapRange, Passive
from pcbphys.loads.stream import RESPONSE, run

ROOT = Path(__file__).resolve().parents[1] / "examples"
EX = ROOT / "coupling"
SI = ROOT / "si"


def _read(name):
    return json.loads((EX / name).read_bytes())


def _job(name):
    return LoadStudy(_read(name + ".json"), base_dir=EX)


def _scenario(name="band"):
    return _read("loads/" + name + ".load")


def _request(name="pair"):
    return json.loads((SI / f"near100-{name}.range").read_bytes())


def _check(report, schema=RESULT):
    assert digest({k: v for k, v in report.items() if k != "result_sha256"}) == report["result_sha256"]
    schema.validate_python(report)
    Draft202012Validator(schema.json_schema()).validate(report)
    assert report["hardware_validation"] == "not_established"
    assert (report["status"] == "ok") == (report["metrics"] is not None)


def _same(ref, actual, atol=5e-13, rtol=1e-10):
    if isinstance(ref, dict):
        assert set(ref) == set(actual)
        for name in ref:
            _same(ref[name], actual[name], atol, rtol)
    elif isinstance(ref, (list, tuple)):
        for a, b in zip(ref, actual, strict=True):
            _same(a, b, atol, rtol)
    elif isinstance(ref, float):
        assert actual == pytest.approx(ref, abs=atol, rel=rtol)
    else:
        assert actual == ref


def _fixed_network(seed):
    # Contractive four-ports with phase rotations, high impedance loads and DC.
    rng = np.random.default_rng(seed)
    f = np.linspace(0, 12.3e9, 115)
    a = rng.normal(size=(len(f), 4, 4)) + 1j * rng.normal(size=(len(f), 4, 4))
    a = a + a.transpose(0, 2, 1)
    a *= 0.93 / np.linalg.svdvals(a)[:, 0, None, None]
    a[0] = np.eye(4)[::-1] * 0.5
    a[0, [0, 3]] = 0
    variants = np.array([a, a * (1 + 2e-6j), a * (1 - 1e-5)])
    cfg = _scenario()
    cfg.update(
        receiver=("near2", "far2")[seed % 2],
        source_ohm=(2.3, 42.1, 77.7, 1e5)[seed % 4],
        other_victim={"r_ohm": 9000.0, "c_pf": 3.2},
        far1={"r_ohm": 79.0, "c_pf": 0.9},
    )
    return f, variants, LoadCase.model_validate(cfg)


@pytest.mark.parametrize("seed", range(8))
def test_fixed_shunts_and_all_load_extrema(native_core, seed):
    kernel = native_core.loads
    f, matrices, case = _fixed_network(seed)
    expected = reduce_ports(f, matrices, 50.0, case)
    # Deliberately non-contiguous. Receiver port is checked both near and far.
    source = np.asfortranarray(matrices)
    native = kernel.reduce_ports(f, source, 50.0, case)
    assert np.array_equal(source, matrices)
    np.testing.assert_allclose(native.alpha, expected.alpha, atol=2e-14, rtol=1e-12)
    np.testing.assert_allclose(native.beta, expected.beta, atol=2e-14, rtol=1e-12)
    _same(expected.checks, native.checks)
    for resistance, lo, hi in ((None, 0, 0), (0.1, 1, 3), (500, 0, 8), (1e12, 0.1, 5)):
        interval = CapRange(kind="parallel_rc", r_ohm=resistance, min_pf=lo, max_pf=hi)
        ref, q, curve = parallel_rc(expected, interval)
        got, diag, native_curve = kernel.parallel_rc(native, interval)
        _same(ref, got)
        _same(q, diag)
        _same(curve.window(lo, hi), native_curve.window(lo, hi))
        _same(curve.point(hi), native_curve.point(hi))
        # Solve directly for total voltages at the returned optimum.
        peak = got["worst"]
        ix = np.where(f == peak["frequency_hz"])[0][0]
        y = np.zeros(4, dtype=complex)
        k = 1 if case.receiver == "near2" else 3
        omega = 2j * np.pi * f[ix] * 1e-12
        y[0] = 1 / case.source_ohm
        y[2] = 1 / case.far1.r_ohm + omega * case.far1.c_pf
        y[4 - k] = 1 / case.other_victim.r_ohm + omega * case.other_victim.c_pf
        y[k] = (1 / resistance if resistance else 0) + omega * peak["c_pf"]
        s = source[0, ix]
        a = np.linalg.solve(
            np.eye(4) - s + 50 * y[:, None] * (np.eye(4) + s),
            np.array([50 / case.source_ohm, 0, 0, 0]),
        )
        assert ((np.eye(4) + s) @ a)[k] == pytest.approx(complex(*peak["transfer_ri"]), abs=1e-12)
    for radius in (0, 1e-18, 0.4, 1):
        disk = Passive(kind="passive_disk", max_reflection=radius)
        ref, q, _ = passive_disk(expected, disk)
        got, diag, _ = kernel.passive_disk(native, disk)
        _same(ref, got)
        _same(q, diag)
        g = complex(*got["worst"]["reflection_ri"])
        assert abs(g) == pytest.approx(radius, rel=1e-12, abs=1e-30)


def test_rc_interior_reversal_requires_coverage(native_core):
    f = np.array([1, 2, 3])
    v = np.ones(3, dtype=complex)
    left = RC(f, 0.1 * v, v, np.zeros_like(v), 0.0)
    right = RC(f, 0.12 * v, (1 - 3.5j) * v, 10j * v, 0.0)
    case = CapRange(kind="parallel_rc", r_ohm=None, min_pf=0, max_pf=1)
    kernel = native_core.loads
    for a, b, budget in ((left, right, 1), (left, right, 255), (right, left, 255), (left, left, 255)):
        ref = compare_range(a, b, case, budget=budget)
        _same(ref, kernel.compare_range(a, b, case, budget=budget))
    result, reasons, checks = kernel.compare_range(left, right, case)
    assert result is None and reasons == ["load_reversal"]
    assert [w["direction"] for w in checks["witnesses"]] == ["lower", "higher"]
    assert 0.25 < checks["witnesses"][1]["c_pf"] < 0.49
    with pytest.raises(ValueError):
        kernel.compare_range(left, replace(right, f=f + 1), case)
    with pytest.raises(ValueError):
        kernel.compare_range(left, right, case, budget=True)


@pytest.mark.parametrize("rho", [0, 0.35, 1])
def test_passive_dominance_and_singular_limits(native_core, rho):
    kernel = native_core.loads
    f = np.linspace(0, 2e9, 9)
    arr = np.ones((3, len(f)), dtype=complex)
    arr[:, 0] = 0
    weak = Reduced(f, 50.0, 0.05 * arr, 0.02 * arr, {})
    strong = Reduced(f, 50.0, 0.22 * arr, 0.15 * arr, {})
    for a, b in ((weak, strong), (strong, weak), (weak, weak)):
        _same(compare_disk(a, b, rho), kernel.compare_disk(a, b, rho))
    out, _, diag = kernel.compare_disk(strong, weak, rho)
    assert out["direction"] == "never_higher"
    assert diag["dc_tie"] and diag["positive_points_including_midpoints"] == 8
    a = weak.beta.copy()
    a[1, 0] = 0.1
    with pytest.raises(ArithmeticError, match="galvanic"):
        kernel.compare_disk(replace(weak, beta=a), strong, rho)
    with pytest.raises(ValueError):
        kernel.compare_disk(weak, replace(strong, z=25), rho)
    with pytest.raises(ValueError):
        kernel.compare_disk(weak, replace(strong, beta=arr[:, :-1]), rho)
    bad = replace(weak, alpha=arr)
    with pytest.raises(ArithmeticError, match="pole"):
        kernel.passive_disk(bad, Passive(kind="passive_disk", max_reflection=1))
    with pytest.raises(ArithmeticError, match="pole"):
        kernel.parallel_rc(bad, CapRange(kind="parallel_rc", min_pf=0, max_pf=5, r_ohm=None))
    with pytest.raises(ArithmeticError, match="pole"):
        kernel.compare_disk(weak, bad, 1)


def test_abi_rejects_bad_lengths_and_nonfinite_payloads(native_core):
    kernel = native_core.loads
    f, s, cfg = _fixed_network(1)
    a = np.zeros((3, len(f)), dtype=np.complex128)
    b = np.empty_like(a)
    args = _Fixed(50, 35, 50, 0, 50, 0, 1)
    with pytest.raises(ValueError, match="dimension"):
        kernel._call(
            kernel._reduce,
            args,
            _ptr(f),
            len(f),
            3,
            _ptr(s),
            2 * s.size - 1,
            _ptr(a),
            _ptr(b),
            2 * a.size,
            (ct.c_double * 2)(),
        )
    bad = _network(Reduced(f, 50, a, a, {}))
    bad.each_ri -= 1
    with pytest.raises(ValueError):
        kernel._call(kernel._disk, bad, 0.5, _Scan())
    with pytest.raises(ValueError):
        kernel._call(kernel._range, None, None, 0, None, 0, None)
    s[0, 0, 0, 0] = np.nan
    with pytest.raises(ValueError, match="Nonfinite"):
        kernel.reduce_ports(f, s, 50, cfg)
    s[:] = 0
    s[:, :, 3, 3] = 1.2
    with pytest.raises(ArithmeticError, match="reflection"):
        kernel.reduce_ports(f, s, 50, cfg)
    cfg.source_ohm = 150
    s[:] = 0
    s[:, :, 0, 0] = 2
    with pytest.raises(ArithmeticError, match="condition"):
        kernel.reduce_ports(f, s, 50, cfg)


@pytest.mark.parametrize(
    ("a", "b", "case", "direction"),
    [
        ("contiguous", "separated", "band", None),
        ("partial-4", "partial-4-wide", "spacing", "lower"),
        ("partial-4-wide", "partial-4", "passive", "never_lower"),
        ("partial-4", "partial-4-slot", "spacing", None),
    ],
)
def test_frozen_studies_keep_backend(native_core, a, b, case, direction, monkeypatch):
    conditions = _scenario(case)
    py_a, py_b = _job(a), _job(b)
    ref = py_a.compare(py_b, conditions)
    with native_core.activate():
        left, right = _job(a), _job(b)
        assert "load_code_mismatch" in left.compare(py_a, conditions)["quality"]["reasons"]

    def unexpected(*args, **kwargs):
        raise AssertionError("The native study must not dispatch to the Python load algorithms")

    for name in ("reduce_ports", "parallel_rc", "passive_disk", "compare_disk", "compare_range"):
        monkeypatch.setattr("pcbphys.loads." + name, unexpected)
    out = left.compare(right, conditions)
    assert out["backend"] == native_core.identity
    _check(out)
    assert ref["status"] == out["status"]
    assert ref["quality"]["reasons"] == out["quality"]["reasons"]
    assert (out["metrics"] or {}).get("direction") == direction
    _same(ref["metrics"], out["metrics"], atol=2e-9, rtol=1e-7)
    for side in ("baseline", "candidate"):
        if out[side]:
            _check(out[side])
            _same(ref[side]["metrics"], out[side]["metrics"], atol=2e-9, rtol=1e-7)


def test_stream_and_shared_thread_snapshots(native_core):
    with native_core.activate():
        a, b = _job("partial-4"), _job("partial-4-wide")
    assert current() is None
    source = (EX / "loads/requests.jsonl").read_bytes()
    dest = io.BytesIO()
    assert run(io.BytesIO(source), dest, a, b) == {"ok": 3, "abstain": 1, "invalid": 0, "total": 4}
    for item in dest.getvalue().splitlines():
        answer = json.loads(item)
        RESPONSE.validate_python(answer)
        assert answer["result"]["backend"] == native_core.identity

    def compare(index):
        settings = _scenario("spacing")
        settings["source_ohm"] = 30 + index
        return a.compare(b, settings)["result_sha256"]

    expected = [compare(i) for i in range(12)]
    assert len(set(expected)) == len(expected)
    with ThreadPoolExecutor(4) as pool:
        assert list(pool.map(compare, list(range(12)) * 3)) == expected * 3


@pytest.mark.parametrize("name", ["contiguous", "inner-6", "partial-4", "partial-4-slot"])
def test_snapshot_uses_three_sweeps_and_matches_full_report(native_core, monkeypatch, name):
    task = CouplingTask.model_validate(_read(name + ".json"))
    coupling = import_module("pcbphys.coupling.solve")
    calls = []
    scatter = coupling.scattering

    def capture(chain, grid, *, lane):
        calls.append((lane, len(grid)))
        return scatter(chain, grid, lane=lane)

    with native_core.activate():
        report = solve(task, base_dir=EX)
        monkeypatch.setattr(coupling, "scattering", capture)
        model = LoadStudy(task, base_dir=EX)
    assert model._design["result_sha256"] == report["result_sha256"]
    if report["status"] == "abstain":
        assert calls == [] and not hasattr(model, "_s")
        assert model.evaluate(_scenario())["metrics"] is None
        return
    assert calls == [(lane, 2 * task.sweep.points - 1) for lane in ("load", "load_mesh", "load_extent")]
    assert not model._f.flags.writeable and not model._s.flags.writeable
    freq, spectrum = accepted_arrays(report)
    np.testing.assert_array_equal(model._f[::2], freq)
    np.testing.assert_array_equal(model._s[0, ::2], spectrum)
    # Rebuild the three complete grids with the separate NumPy path.
    reference = solve(task, base_dir=EX)
    full_f, full_s = _prepare(task, reference)
    np.testing.assert_array_equal(model._f, full_f)
    np.testing.assert_allclose(model._s, full_s, rtol=1e-8, atol=1e-9)


@pytest.mark.parametrize("name", ["pair", "wide"])
def test_complete_capacitance_scan_and_witness_replay(native_core, name, monkeypatch):
    job = _request(name)
    ref = evaluate(job, base_dir=SI)

    def unexpected(*args, **kwargs):
        raise AssertionError("Native search must own subdivision, closure, integration and screens")

    monkeypatch.setattr("pcbphys.caprange.Search", unexpected)
    with native_core.activate():
        result = evaluate(job, base_dir=SI)
    _check(result, RANGE_RESULT)
    assert result["provenance"]["backend"] == native_core.identity
    assert result["status"] == "ok" and result["quality"]["peak_replay_change_v"] < 1e-12
    _same(ref["metrics"], result["metrics"], atol=5e-11, rtol=1e-7)
    assert result["metrics"]["worst_case_budget"] == ("exceeded" if name == "pair" else "within")
    assert job["min_pf"] < result["metrics"]["peak_witness_pf"] < job["max_pf"]


@pytest.mark.parametrize(
    "mode", ["lossy", "stripline", "single_instant", "nominal_at_edge", "odd_half_grid"]
)
def test_caprange_load_variants(native_core, mode):
    raw = _request()
    task = raw["task"]
    del task["kicad"]
    task["segments"] = [
        {"length_mm": 22, "width_mm": 0.4, "gap_mm": 0.65},
        {"length_mm": 28, "width_mm": 0.38, "gap_mm": 0.67},
    ]
    raw["window"].update(start_ps=1003.1, stop_ps=1003.1 if mode == "single_instant" else 1142.8)
    raw.update(min_pf=0, resolution_v=1e-5)
    if mode == "lossy":
        task["loss"] = json.loads((SI / "lossy.json").read_bytes())["loss"]
    if mode == "stripline":
        task["stackup"].update(kind="stripline", thickness_mm=0)
        task["edge"]["window_ps"] = 11000
    if mode == "nominal_at_edge":
        raw["min_pf"] = task["victim"]["far"]["capacitance_pf"]
        raw["window"]["port"] = "near"
    if mode == "odd_half_grid":
        # The even-bin half-period sum has 5,625 samples on this grid.
        # The optimized folded waveform must not assume divisibility by four.
        task["edge"]["window_ps"] = 2300 * task["edge"]["rise_ps"] / 64
    ref = evaluate(raw)
    with native_core.activate():
        native = evaluate(raw)
    assert ref["status"] == native["status"] == "ok"
    _same(ref["metrics"], native["metrics"], atol=5e-11, rtol=1e-7)
    _check(native, RANGE_RESULT)


@pytest.mark.parametrize(
    "reason",
    [
        "capacitance_subdivision_limit",
        "sampling_window_outside_record",
        "upstream_si",
    ],
)
def test_incomplete_interval_search_abstains(native_core, reason):
    job = _request()
    if reason == "capacitance_subdivision_limit":
        job["max_intervals"] = 2
    elif reason == "sampling_window_outside_record":
        job["window"]["stop_ps"] = 9000.5
    else:
        job["max_pf"] = 5000
    with native_core.activate():
        native = evaluate(job, base_dir=SI)
    _check(native, RANGE_RESULT)
    assert native["status"] == "abstain" and native["metrics"] is None
    assert native["quality"]["reasons"] == [reason]
