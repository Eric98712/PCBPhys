"""A sampling interval tests the loaded victim, never the unloaded or peak-only result."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from benchmarks import stream_windows as checks
from jsonschema import Draft202012Validator
from pydantic import ValidationError

from pcbphys.contract import decode, digest
from pcbphys.si import solve_file
from pcbphys.si.board import UnsupportedBoard
from pcbphys.stream import Evaluator, Request, result_schema
from pcbphys.stream.result import RESULT
from pcbphys.stream.sampling import Window, budget, clip, read_window, values

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"


def window(t0=1950, t1=2050, **kw):
    return {"id": "w", "port": "far", "start_ps": t0, "stop_ps": t1, "limit_v": 1e-3, **kw}


def request(*windows, name="si/sampling.json"):
    return {"id": "select", "path": name, "sampling_windows": list(windows)}


@pytest.fixture(scope="module")
def evaluator():
    return Evaluator(EX)


@pytest.mark.parametrize(
    "bad",
    [
        window(5, 3),
        window(0, 1e-10),
        window(0, 1e11),
        window(0, float("inf")),
        window(0, 1, limit_v=0),
        window(0, 1, limit_v=-1),
        window(port="match"),
        window(0, 1, id=""),
        window(0, 1, unit="ps"),
    ],
)
def test_reject_bad_windows(evaluator, bad):
    with pytest.raises(ValidationError):
        Window.model_validate(bad)
    r = evaluator.evaluate(request(bad))
    assert r["status"] == "invalid" and r["metrics"] is None
    assert r["id"] == "select"


@pytest.mark.parametrize(
    "name", ["si/pair.json", "si/uniform.json", "si/split.json", "loop/via-skew.json", "strip.json"]
)
def test_requires_a_coupled_loaded_job(evaluator, name):
    r = evaluator.evaluate(request(window(), name=name))
    assert r["status"] == "invalid" and r["metrics"] is None
    assert "sampling" not in r


def test_windows_must_be_unambiguous(evaluator):
    cases = [
        request(window(), window(2, 3)),
        request(*(window(id=str(n)) for n in range(33))),
        {**request(window()), "local_check_hz": 1e8},
    ]
    for case in cases:
        assert evaluator.evaluate(case)["status"] == "invalid"
    ok = evaluator.evaluate(request(*(window(id=str(n)) for n in range(32))))
    assert len(ok["sampling"]["readings"]) == 32


@pytest.mark.parametrize(
    "bad", [window(-1121, -1119), window(-2000, -2000), window(8999, 9001), window(9500, 9800)]
)
def test_never_clip_or_extend_requested_interval(evaluator, bad):
    r = evaluator.evaluate(request(window(id="valid"), bad))
    assert r["status"] == "abstain" and r["metrics"] is None and "sampling" not in r
    assert r["quality"]["reasons"] == ["sampling_window_outside_record"]
    assert r["provenance"]["board_sha256"] and len(r["provenance"]["sampling_windows"]) == 2
    RESULT.validate_python(r)


def test_upstream_model_refusal_hides_every_voltage(evaluator):
    row = decode((EX / "sampling-windows.jsonl").read_bytes().splitlines()[0])
    row["task"]["edge"]["window_ps"] = 2000
    row["task"]["victim"]["near"]["resistance_ohm"] = 1e6
    out = evaluator.evaluate(row)
    assert out["status"] == "abstain" and "victim_window_too_short" in out["quality"]["reasons"]
    assert "sampling" not in out and "metric_changes" not in out["quality"] and out["metrics"] is None
    RESULT.validate_python(out)


def test_both_terminals_use_the_correct_waveform_and_clock(evaluator):
    r = evaluator.evaluate(
        request(window(-1120, 9000, id="near", port="near"), window(-1120, 9000, limit_v=None))
    )
    truth = solve_file(EX / "si/sampling.json")
    a, b = r["sampling"]["readings"]
    assert (
        a["worst_abs_v"] == r["metrics"]["loaded_near_peak_v"] == truth["metrics"]["loaded_near_peak_v"]
    )
    assert b["worst_abs_v"] == r["metrics"]["loaded_far_peak_v"] == truth["metrics"]["loaded_far_peak_v"]
    assert b["worst_abs_v"] != r["metrics"]["fext_peak_v"]
    assert b["worst_case_budget"] == "not_requested" and b["sign_over_window"] == "unresolved"
    for x in (a, b):
        ref = truth["time"]["loaded_victim"]["signed_peaks"][x["port"]]
        assert x["worst_at_ps"] == ref["time_ps"] and x["worst_signed_v"] == ref["voltage_v"]
        assert x["observed_change_v"] == sum(x["changes"].values())


def test_time_window_is_part_of_cache_key_and_response_hash():
    engine = Evaluator(EX)
    original = engine.evaluate(request(window()))
    hit = engine.evaluate({**request(window()), "id": "another"})
    outside = engine.evaluate(request(window(12000, 12000)))
    baseline = engine.evaluate(request())
    instant = engine.evaluate(request(window(2000, 2000)))
    budget_change = engine.evaluate(request(window(limit_v=1e-8)))
    assert engine.hits == 1 and engine.misses == 5
    assert hit == {**original, "id": "another"}
    assert (
        len({r["evaluation_sha256"] for r in (original, outside, baseline, instant, budget_change)}) == 5
    )
    assert "sampling" not in baseline and "sampling" not in outside
    assert outside["status"] == "abstain" and baseline["metrics"] == original["metrics"]
    assert original["sampling"]["readings"][0]["worst_case_budget"] == "within"
    assert budget_change["sampling"]["readings"][0]["worst_case_budget"] == "exceeded"
    same = engine.evaluate(request(window(limit_v=original["sampling"]["readings"][0]["worst_abs_v"])))
    assert same["sampling"]["readings"][0]["worst_case_budget"] == "uncertain"
    assert same["status"] == "ok"  # valid numbers, decision still unresolved


def test_only_absolute_voltage_metrics_scale_with_incident_step(evaluator):
    example = decode((EX / "sampling-windows.jsonl").read_bytes().splitlines()[0])
    first = evaluator.evaluate(example)
    example["task"]["edge"]["incident_v"] = 0.25
    lower = evaluator.evaluate(example)
    for a, b in zip(first["sampling"]["readings"], lower["sampling"]["readings"], strict=True):
        for key in (
            "uniform_mean_v",
            "worst_abs_v",
            "worst_signed_v",
            "observed_change_v",
            "max_v",
            "min_v",
        ):
            assert b[key] == pytest.approx(a[key] * 0.25, abs=1e-13)
        assert a["worst_at_ps"] == b["worst_at_ps"] and a["limit_v"] == b["limit_v"]


@pytest.mark.parametrize(
    "start,stop", [(0, 0), (1, 2), (0, 3), (0.25, 0.75), (0.1, 1), (0.5, 2.55), (2.1, 2.1), (2.75, 3)]
)
def test_spline_integral_and_boundary_extrema_on_irregular_grid(start, stop):
    t = np.array([0.0, 1.0, 1.4, 2.3, 3.0])
    v = np.array([0.0, 2.0, -2.0, -1.0, 5.0])
    w = Window.model_validate(window(start, stop))
    knots = clip(t, w)
    reference = checks.independent_window(t, v, start, stop)
    got = values(knots, np.interp(knots, t, v))
    assert got == pytest.approx(reference, abs=1e-13)
    if start == stop:
        assert got["uniform_mean_v"] == got["worst_signed_v"]
    assert knots[0] == start and knots[-1] == stop
    assert len(knots) == 1 or min(np.diff(knots)) > 0


@pytest.mark.parametrize("span", [(-1, 0), (0, 9)])
def test_clipping_has_no_implicit_interpolation_padding(span):
    with pytest.raises(UnsupportedBoard):
        clip(np.arange(5), Window.model_validate(window(*span)))


def test_signed_average_cannot_mask_a_major_excursion_or_cancel_numerical_changes():
    t = np.arange(3.0)
    v = np.array([-0.01, 0, 0.01])
    w = Window.model_validate(window(0.5, 1.5))
    row = read_window(t, v, v + 0.001, v - 0.0005, 0.0001, w)
    assert row["worst_abs_v"] == pytest.approx(0.005)
    assert row["uniform_mean_v"] == pytest.approx(0)
    assert row["worst_at_ps"] == 0.5 and row["worst_signed_v"] == -0.005
    assert row["sign_over_window"] == "unresolved"
    assert row["worst_case_budget"] == "exceeded"
    assert row["observed_change_v"] == pytest.approx(0.0016)
    assert row["changes"]["decimation_v"] == pytest.approx(0)


def test_decimation_checks_both_sampling_phases():
    t = np.arange(5.0)
    w = Window.model_validate(window(0, 4))
    for k in (1, 2):
        v = np.zeros(5)
        v[k] = 1.0
        read = read_window(t, v, v, v, 0, w)
        assert read["changes"]["decimation_v"] == 1.0
        assert read["worst_case_budget"] == "uncertain"


@pytest.mark.parametrize(
    "value,u,limit,expected",
    [
        (1.0, 1.0, 2.0, "within"),
        (3.0, 1.0, 2.0, "uncertain"),
        (3.1, 1.0, 2.0, "exceeded"),
        (2.0, 0.0, 2.0, "within"),
        (2.0, 1.0, 2.0, "uncertain"),
        (2.0, 0.0, None, "not_requested"),
    ],
)
def test_budget_is_for_peak_absolute_voltage(value, u, limit, expected):
    assert budget(value, u, limit) == expected


def test_public_window_examples_replay_against_native_ladders():
    blob = checks.stream_rows()
    request_doc = Draft202012Validator(Request.model_json_schema())
    result_doc = Draft202012Validator(result_schema())
    for request_line, line in zip(
        (EX / "sampling-windows.jsonl").read_bytes().splitlines(), blob.splitlines(), strict=True
    ):
        request_doc.validate(decode(request_line))
        result_doc.validate(decode(line))
    report, graphs = checks.evaluate(blob, display=True)
    data = report["summary"]
    assert data["windows"] == data["matching_budget_count"] == 24
    assert data["max_abs_peak_difference_v"] < 6e-6
    assert data["max_abs_mean_difference_v"] < 1e-5
    assert data["max_abs_late_peak_difference_v"] < 3e-8
    assert data["late_budget_by_gap"] == {
        "gap30": ["within", "within", "exceeded"],
        "gap80": ["within"] * 3,
    }
    for tag in checks.LABELS:
        low, mid, high = (report["cases"][f"{tag}-{c}pF"] for c in checks.CAPS)
        assert low["peak_v"] > mid["peak_v"] > high["peak_v"]
        assert (
            low["windows"]["late"]["si"]["worst_abs_v"]
            < mid["windows"]["late"]["si"]["worst_abs_v"]
            < high["windows"]["late"]["si"]["worst_abs_v"]
        )
    assert len(graphs) == 6 and len(graphs["gap30-2pF"]["main"]) > 750
    rows = [decode(row) for row in blob.splitlines()]
    a = rows[0]
    a["sampling"]["readings"][0]["uniform_mean_v"] = 42
    a["evaluation_sha256"] = digest({k: v for k, v in a.items() if k not in ("id", "evaluation_sha256")})
    with pytest.raises(ValueError, match="uniform_mean_v"):
        checks.evaluate(b"\n".join(json.dumps(row).encode() for row in rows))


def test_recheck_deck_requires_correct_values_and_identity():
    source = "line\n* SI result foo\nL1 a b 1.4e-8\n"
    checks._decode_deck(source, source, "foo")
    checks._decode_deck(source, source.replace("1.4e-8", "1.4000000001e-8"), "foo")
    with pytest.raises(ValueError):
        checks._decode_deck(source, source, "wrong")
    with pytest.raises(ValueError):
        checks._decode_deck(source, source.replace("1.4e-8", "1.4e-9"), "foo")


def test_change_timing_reuses_only_the_waveform(monkeypatch):
    from pcbphys import stream

    engine = Evaluator(EX)
    first = engine.evaluate(request(window()))
    early = Evaluator(EX, cache_size=0).evaluate(request(window(350, 450)))
    original = first["metrics"]["loaded_far_peak_v"]
    first["metrics"]["loaded_far_peak_v"] = 42
    first["quality"]["metric_changes"]["loaded_far_peak_v"] = 123
    first["conditions"]["victim"]["far"]["capacitance_pf"] = 0
    with monkeypatch.context() as m:
        m.setattr(stream, "_signal", lambda *args: pytest.fail("Resolved an unchanged waveform"))
        bad = engine.evaluate(request(window(9999, 9999)))
        actual = engine.evaluate(request(window(350, 450)))
        assert actual == early
        assert bad["status"] == "abstain" and bad["metrics"] is None
        assert actual["metrics"]["loaded_far_peak_v"] == original
        assert engine.waveform_hits == 2 and engine.hits == 0
        assert engine.evaluate(request(window(350, 450))) == early
        assert engine.waveform_hits == 2 and engine.hits == 1


def test_change_board_does_not_reuse_waveform(tmp_path):
    engine = Evaluator(tmp_path)
    task = decode((EX / "si/sampling.json").read_bytes())
    task["kicad"]["path"] = "line.kicad_pcb"
    board = tmp_path / "line.kicad_pcb"
    points = []
    for i, label in enumerate(["pair", "pair", "wide", "wide"]):
        board.write_bytes((EX / f"si/boards/{label}.kicad_pcb").read_bytes())
        req = {"id": str(i), "task": task, "sampling_windows": [window(id=str(i))]}
        row = engine.evaluate(req)
        points.append(row["sampling"]["readings"][0]["worst_abs_v"])
        assert row["status"] == "ok" and row == Evaluator(tmp_path, cache_size=0).evaluate(req)
    assert points[0] == points[1] > points[2] == points[3]
    assert engine.hits == 0 and engine.waveform_hits == 2


@pytest.mark.parametrize("capacity,expected", [(0, 0), (1, 0), (2, 1)])
def test_waveform_key_separates_port_load_and_is_bounded(capacity, expected):
    runner = Evaluator(EX, cache_size=capacity)
    req = decode((EX / "sampling-windows.jsonl").read_bytes().splitlines()[0])
    for i, c in enumerate([2, 10, 2]):
        req["sampling_windows"] = [window(id=str(i))]
        req["task"]["victim"]["far"]["capacitance_pf"] = c
        assert runner.evaluate(req) == Evaluator(EX, cache_size=0).evaluate(req)
    assert runner.hits == 0 and runner.waveform_hits == expected
    assert len(runner._captures) <= capacity


def test_waveform_cache_does_not_skip_invalid_board_bytes_or_rejected_si(tmp_path):
    engine = Evaluator(tmp_path)
    task = decode((EX / "si/sampling.json").read_bytes())
    task["kicad"]["path"] = "line.kicad_pcb"
    board = tmp_path / "line.kicad_pcb"
    board.write_bytes((EX / "si/boards/pair.kicad_pcb").read_bytes())
    req = {"id": "a", "task": task, "sampling_windows": [window(9500, 9500)]}
    assert engine.evaluate(req)["status"] == "abstain"
    req["sampling_windows"] = [window()]
    assert engine.evaluate(req)["status"] == "ok" and engine.waveform_hits == 1
    board.write_bytes(b"damaged")
    assert engine.evaluate(req)["status"] == "invalid"
    board.unlink()
    assert engine.evaluate(req)["status"] == "invalid"
    assert engine.hits == 0 and engine.waveform_hits == 1
