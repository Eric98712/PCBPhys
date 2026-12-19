"""A continuous nuisance-parameter check must not mistake endpoints for extrema."""

import json
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
from jsonschema import Draft202012Validator
from pydantic import ValidationError

from pcbphys.caprange import RESULT, Request, evaluate
from pcbphys.caprange.transfer import closest, make_transfer
from pcbphys.contract import decode, digest
from pcbphys.si.analysis import geometry, prepare
from pcbphys.si.network import modal_network
from pcbphys.si.time import loaded_victim, time_grid
from pcbphys.stream import Evaluator

EX = Path(__file__).resolve().parents[1] / "examples/si"


def request(name="pair"):
    return decode((EX / f"near100-{name}.range").read_bytes())


@pytest.fixture(scope="module")
def pair():
    return evaluate(request(), base_dir=EX)


@pytest.mark.parametrize(
    "case,decision,low,high,peak",
    [
        ("pair", "exceeded", 2.75, 2.85, 0.00105589),
        ("wide", "within", 5.7, 6, 0.00039399),
    ],
)
def test_interior_peaks(case, decision, low, high, peak, pair):
    req = request(case)
    r = pair if case == "pair" else evaluate(req, base_dir=EX)
    assert r["status"] == "ok" and r["hardware_validation"] == "not_established"
    assert r["result_sha256"] == digest({k: v for k, v in r.items() if k != "result_sha256"})
    assert r["provenance"]["input_sha256"] == digest(Request.model_validate(req).model_dump())
    assert len(r["provenance"]["board_sha256"]) == 64
    assert r["quality"]["peak_replay_change_v"] < 1e-12
    m = r["metrics"]
    assert m["worst_case_budget"] == decision and low < m["peak_witness_pf"] < high
    assert abs(m["peak_lower_v"] - peak) < 1e-7
    assert 0 < m["peak_upper_v"] - m["peak_lower_v"] <= req["resolution_v"]
    controls = [p["peak_v"] + p["observed_change_v"] for p in m["points"] if p["pf"] in (2, 5, 10)]
    assert len(controls) == 3 and max(controls) < 1e-3
    assert m["screened_floor_v"] > 1e-3 if decision == "exceeded" else m["screened_ceiling_v"] < 1e-3
    assert len(m["intervals"]) + 1 == len(m["points"])
    for cell, start, stop in zip(m["intervals"], m["points"][:-1], m["points"][1:], strict=True):
        assert cell["lo_pf"] == start["pf"] < stop["pf"] == cell["hi_pf"]
        assert max(start["peak_v"], stop["peak_v"]) + cell["chord_change_v"] == pytest.approx(
            cell["upper_v"]
        )
        assert cell["time_screen"] <= r["quality"]["screen_limit"]
    Draft202012Validator(Request.model_json_schema()).validate(req)
    Draft202012Validator(RESULT.json_schema()).validate(r)


@pytest.mark.parametrize("rn,cn,rf", [(50, 0, 1e6), (100, 0, 1e6), (25, 1.4, 1000), (389, 3.9, 310)])
@pytest.mark.parametrize("half", [False, True])
def test_physical_port_and_interpolation_identity(rn, cn, rf, half):
    job = Request.model_validate(request()).task
    job.victim.near.resistance_ohm = rn
    job.victim.near.capacitance_pf = cn
    job.victim.far.resistance_ohm = rf
    model = prepare(job, geometry(job, EX))
    g = time_grid(job.edge, max(model.delays))
    curve = make_transfer(model.lines, job, g, 0, 16, half=half)
    modal = modal_network(model.lines, curve.freq, job.reference_ohm, job.loss)
    for pf in [0, 0.05, 2.3, 7, 16]:
        job.victim.far.capacitance_pf = pf
        plain = loaded_victim(modal, curve.freq, job.reference_ohm, job.victim)
        np.testing.assert_allclose(curve.response(pf), plain, rtol=1e-10, atol=1e-13)
    for lo, hi in [(0, 16), (0, 0.4), (2.5, 2.575), (9, 10)]:
        left, right = curve.wave(lo, g), curve.wave(hi, g)
        err = curve.residual(lo, hi)
        for ratio in [0.01, 0.35, 0.5, 0.95]:
            wave = curve.wave(lo + ratio * (hi - lo), g)
            chord = left * (1 - ratio) + right * ratio
            assert np.max(abs(wave - chord)) <= err


def test_closest_denominator_interior_and_flat():
    a = np.array([2 + 3j, -1 + 1j, -10 + 1j, 4 + 5j])
    b = np.array([1j, 1, 1, 0])
    np.testing.assert_allclose(closest(a, b, 0, 4), [np.sqrt(13), 1, np.sqrt(37), np.sqrt(41)])


@pytest.mark.parametrize("pf", [2, 2.30, 2.85, 4.35, 5.76, 6.4219, 7.6, 10])
def test_stream_point_within_leaf(pair, pf):
    req = request()
    req["task"]["victim"]["far"]["capacitance_pf"] = pf
    r = Evaluator(EX).evaluate({"id": "same", "task": req["task"], "sampling_windows": [req["window"]]})
    w = r["sampling"]["readings"][0]
    m = pair["metrics"]
    cell = next(i for i in m["intervals"] if i["lo_pf"] <= pf <= i["hi_pf"])
    assert w["worst_abs_v"] <= cell["upper_v"] <= m["peak_upper_v"]
    assert (
        w["worst_abs_v"] + w["observed_change_v"] <= cell["screened_upper_v"] <= m["screened_ceiling_v"]
    )


@pytest.mark.parametrize(
    "override",
    [
        {"max_pf": 1},
        {"max_pf": 4.99},
        {"min_pf": 6},
        {"min_pf": 10},
        {"min_pf": -1},
        {"source": ""},
        {"max_intervals": 4097},
        {"resolution_v": 0},
        {"max_pf": float("inf")},
        {"min_pf": True},
        {"resolution_v": "0.003"},
        {"junction_pf": 9},
    ],
)
def test_invalid(override):
    with pytest.raises(ValidationError):
        evaluate({**request(), **override}, base_dir=EX)


def test_no_victim():
    r = request()
    r["task"].pop("victim")
    with pytest.raises(ValidationError):
        evaluate(r, base_dir=EX)


@pytest.mark.parametrize(
    "option,reason",
    [
        ("budget", "capacitance_subdivision_limit"),
        ("window", "sampling_window_outside_record"),
        ("overlap", "sampling_window_outside_record"),
        ("slow", "upstream_si"),
        ("frequency", "upstream_si"),
    ],
)
def test_refusals(option, reason):
    r = request()
    if option == "budget":
        r["max_intervals"] = 2
    elif option == "window":
        r["window"]["stop_ps"] = 9000.5
    elif option == "overlap":
        r["window"]["start_ps"] = -1120.01
    elif option == "slow":
        r["max_pf"] = 5000
    elif option == "frequency":
        r["task"]["sweep"]["stop_hz"] = 60e9
    z = evaluate(r, base_dir=EX)
    assert z["status"] == "abstain" and z["metrics"] is None
    assert z["quality"]["reasons"] == [reason]
    Draft202012Validator(RESULT.json_schema()).validate(z)


def test_budget_overlap_and_no_budget(pair):
    req = request()
    req["window"]["limit_v"] = pair["metrics"]["peak_lower_v"]
    r = evaluate(req, base_dir=EX)
    assert r["metrics"]["worst_case_budget"] == "uncertain"
    req["window"].pop("limit_v")
    assert evaluate(req, base_dir=EX)["metrics"]["worst_case_budget"] == "not_requested"


@pytest.mark.parametrize("port", ["near", "far"])
def test_scaling_and_alternate_geometry(port):
    req = request()
    req["min_pf"] = 0
    job = req["task"]
    job.pop("kicad")
    job["victim"]["near"]["capacitance_pf"] = 1.25
    job["segments"] = [
        {"length_mm": 22, "width_mm": 0.4, "gap_mm": 0.65},
        {"length_mm": 28, "width_mm": 0.38, "gap_mm": 0.67},
    ]
    req["window"].update(start_ps=1000, stop_ps=1000, port=port)
    base = deepcopy(req)
    r = evaluate(req)
    assert req == base and r["status"] == "ok"
    assert r["provenance"]["board_sha256"] is None
    job["edge"]["incident_v"] *= 0.5
    req["resolution_v"] *= 0.5
    scaled = evaluate(req)
    for key in ["peak_lower_v", "peak_upper_v", "screened_floor_v", "screened_ceiling_v"]:
        assert r["metrics"][key] == pytest.approx(2 * scaled["metrics"][key], rel=1e-9)


def test_schema_rejects_uncovered_leaf_and_scored_refusal(pair):
    broken = deepcopy(pair)
    broken["metrics"]["intervals"][1]["lo_pf"] += 1e-5
    with pytest.raises(ValidationError):
        RESULT.validate_python(broken)
    with pytest.raises(ValidationError):
        RESULT.validate_python({**pair, "status": "abstain"})
    wrong = deepcopy(pair)
    wrong["metrics"]["worst_case_budget"] = "within"
    with pytest.raises(ValidationError):
        RESULT.validate_python(wrong)


def test_cli_file_and_duplicate_json(tmp_path, monkeypatch):
    from pcbphys.caprange.__main__ import main

    out = tmp_path / "case" / "control.json"
    monkeypatch.setattr("sys.argv", ["caprange", str(EX / "near100-pair.range"), "-o", str(out)])
    assert main() == 0 and decode(out.read_bytes())["metrics"]["worst_case_budget"] == "exceeded"
    f = tmp_path / "bad.range"
    raw = '{"max_pf":9,"max_pf":0}'
    f.write_text(raw)
    monkeypatch.setattr("sys.argv", ["caprange", str(f), "-o", str(out)])
    assert main() == 2
    monkeypatch.setattr("sys.argv", ["caprange", str(f), "-o", str(f)])
    assert main() == 2 and f.read_text() == raw
    req = {**request(), "max_intervals": 2}
    req["task"].pop("kicad")
    req["task"]["segments"] = [{"length_mm": 50, "width_mm": 0.4, "gap_mm": 0.3}]
    f.write_text(json.dumps(req))
    assert main() == 2
    monkeypatch.setattr("sys.argv", ["caprange", str(f), "-o", str(out)])
    assert main() == 3 and decode(out.read_bytes())["metrics"] is None


def test_cli_protects_referenced_board(tmp_path, monkeypatch):
    from pcbphys.caprange.__main__ import main

    task = tmp_path / "example.range"
    task.write_bytes((EX / "near100-pair.range").read_bytes())
    board = tmp_path / "boards/pair.kicad_pcb"
    board.parent.mkdir()
    raw = (EX / "boards/pair.kicad_pcb").read_bytes()
    board.write_bytes(raw)
    monkeypatch.setattr("sys.argv", ["caprange", str(task), "-o", str(board)])
    assert main() == 2 and board.read_bytes() == raw


@pytest.mark.parametrize("i", range(8))
def test_multisection_mixed_loss_and_endpoints(i):
    r = decode((EX / "near100-wide.range").read_bytes())
    j = r["task"]
    j.pop("kicad")
    j["segments"] = [
        {"length_mm": 24 + i, "width_mm": 0.31, "gap_mm": 0.27},
        {"length_mm": 15, "width_mm": 0.39, "gap_mm": 0.47},
    ]
    if i % 4 == 0:
        j["stackup"]["kind"] = "stripline"
    if i % 4 in (0, 1):
        j["loss"] = decode((EX / "lossy.json").read_bytes())["loss"]
    if i % 4 == 2:
        j["stackup"]["kind"] = "stripline"
        j["stackup"]["thickness_mm"] = 0
    if i % 4 == 3:
        j["stackup"]["thickness_mm"] = 0
    j["victim"]["near"]["resistance_ohm"] = [35, 84, 120, 67][i % 4]
    j["victim"]["near"]["capacitance_pf"] = 0.83
    j["victim"]["far"]["resistance_ohm"] = [120, 2000, 1e6, 50000][i % 4]
    j["edge"].update(incident_v=0.25 * 2 ** (i % 4), rise_ps=300.0, window_ps=15000)
    j["reference_ohm"] = 44 + i * 2
    r["window"].update(port="near" if i >= 4 else "far", start_ps=1083, stop_ps=1171)
    r["min_pf"] = 0
    r["max_pf"] = 12.5
    r["resolution_v"] = 1e-5
    z = evaluate(r)
    assert z["status"] == "ok"
    m = z["metrics"]
    assert m["peak_upper_v"] - m["peak_lower_v"] <= r["resolution_v"]
    if i in [0, 5]:
        assert m["peak_witness_pf"] == r["max_pf"]
    elif i == 2:
        assert m["peak_witness_pf"] == 0
    else:
        assert 0 < m["peak_witness_pf"] < r["max_pf"]
    eng = Evaluator()
    for pf in (0, 1.72, 4.525, 8.172, 11.31, 12.5):
        j["victim"]["far"]["capacitance_pf"] = pf
        cp = eng.evaluate({"id": "pilot", "task": j, "sampling_windows": [r["window"]]})
        assert cp["status"] == "ok", cp["quality"]
        sample = cp["sampling"]["readings"][0]
        cell = next(c for c in m["intervals"] if c["lo_pf"] <= pf <= c["hi_pf"])
        assert (
            sample["worst_abs_v"] <= cell["upper_v"]
            and sample["worst_abs_v"] + sample["observed_change_v"] <= cell["screened_upper_v"]
        )
