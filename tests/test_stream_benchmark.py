"""Protect the workload definition and non-interchangeability of cold and replay numbers."""

from __future__ import annotations

from hashlib import sha256
from itertools import pairwise

import pytest
from benchmarks import stream_throughput as bench
from tools.stream_audit import _stats
from tools.stream_replay import EXPECTED

from pcbphys.contract import decode
from pcbphys.stream import Request


def test_unique_designs_are_real_geometry_changes_and_all_are_computed():
    source = bench.candidates()
    tasks = [Request.model_validate(decode(line)).task for line in source.splitlines()]
    assert len(tasks) == 32
    result = bench.measure(source, "distinct", repeats=1)
    assert result["cache_size"] == 0
    assert result["counts"]["ok"] == result["counts"]["cache_misses"] == len(tasks)
    assert result["counts"]["cache_hits"] == 0
    assert set(result["families"]) == set(bench.GROUPS)
    assert len(result["row_ms"][0]) == len(tasks)
    readings = result["readings"]
    for i in range(bench.N):
        analytic = 1.724e-8 * (18 + 0.5 * i) / (35e-6 * 6)
        assert readings[f"dc_strip-{i}"]["drive_resistance_ohm"] == pytest.approx(analytic, rel=1e-8)
        assert tasks[4 * i + 1].segments[0].gap_mm == pytest.approx(0.3 + 0.06 * i)
    for row, field, sign in [
        ("si_sampling", "loaded_far_peak_v", -1),
        ("slot", "slot_excess_nh", -1),
        ("via", "via_section_nh", 1),
    ]:
        values = [readings[f"{row}-{i}"][field] for i in range(bench.N)]
        assert all((b - a) * sign > 0 for a, b in pairwise(values))


def test_identical_inputs_with_and_without_warm_responses():
    source = bench.EXAMPLE.read_bytes()
    first = bench.measure(source, "first_pass", repeats=1)
    hot = bench.measure(source, "hot", repeats=2)
    assert hot["counts"]["cache_hits"] == first["counts"]["total"] == 9
    assert first["counts"] == EXPECTED
    assert first["input_sha256"] == hot["input_sha256"] == sha256(source).hexdigest()
    assert first["output_sha256"] == hot["output_sha256"]
    with pytest.raises(ValueError):
        bench.measure(source, "unknown", repeats=1)


@pytest.mark.parametrize(
    "key", ["cache_size", "input_bytes", "median_ms", "rows_per_second_at_median", "counts"]
)
def test_bad_timing_record_never_relabels_cold_mixed_work_as_replayed(key):
    sample = bench.EXAMPLE.read_bytes()
    stats = {
        "input_sha256": sha256(sample).hexdigest(),
        "input_bytes": len(sample),
        "output_bytes": 20,
        "per_pass_ms": [90.0] * bench.REPEATS,
        "repetitions": bench.REPEATS,
        "min_ms": 90.0,
        "median_ms": 90.0,
        "max_ms": 90.0,
        "cache_size": 64,
        "waveform_hits": 0,
        "counts": EXPECTED,
        "median_per_request_ms": 10.0,
        "rows_per_second_at_median": 100.0,
    }
    table = {"first_pass": stats}
    assert _stats(table, "first_pass", sample, EXPECTED) == stats
    stats[key] = 0
    with pytest.raises(ValueError):
        _stats(table, "first_pass", sample, EXPECTED)


def test_timing_scan_counts_one_solve_for_128_unique_queries():
    data = bench.measure(bench.phase_scan(), "phase", repeats=1)
    assert data["counts"] == {
        "total": 128,
        "ok": 128,
        "invalid": 0,
        "abstain": 0,
        "cache_hits": 0,
        "cache_misses": 128,
    }
    assert data["waveform_hits"] == 127
    assert len(data["readings_v"]) == 128
    assert data["readings_v"][10] > 0.047
    assert data["readings_v"][90] == pytest.approx(0.000235862, rel=1e-5)
    assert data["readings_v"][-1] < 1e-4
