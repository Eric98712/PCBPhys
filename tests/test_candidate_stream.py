"""A layout may change. Baseline, operating conditions and the meaning of a decision may not."""

from __future__ import annotations

import json
from copy import deepcopy
from io import BytesIO

import pytest
from jsonschema import Draft202012Validator
from tools.coupling_replay import EX, read

from pcbphys.contract import decode, digest
from pcbphys.coupling import CouplingTask
from pcbphys.feedback import CouplingStudy
from pcbphys.feedback.stream import MAX_LINE, REQUEST, RESPONSE, CandidateStudy, _decision, run
from pcbphys.feedback.stream.__main__ import main
from pcbphys.loads import LoadStudy

F = {"model": "rectangular_conformal", "er": 3.4, "thickness_mm": 0.015, "source": "Assumed 15 um"}
BOARDS = EX / "boards"
INPUTS = EX / "candidates"
BASE = EX / "partial-4.json"
LONG = EX / "contiguous.json"
VALIDATOR = Draft202012Validator(RESPONSE.json_schema())


def validate(row):
    VALIDATOR.validate(row)
    assert RESPONSE.validate_python(row).model_dump() == row
    r = row["result"]
    if row["status"] == "invalid":
        assert r is None and row["error"]
        return
    assert not row["error"]
    assert r["hardware_validation"] == "not_established"
    assert r["result_sha256"] == digest({k: v for k, v in r.items() if k != "result_sha256"})
    assert (r["metrics"] is not None) == (row["status"] == "ok") == (not r["reasons"])
    return r


def rows(study, name):
    requests = (INPUTS / (name + ".jsonl")).read_bytes().splitlines()
    validator = Draft202012Validator(REQUEST.json_schema())
    for line in requests:
        validator.validate(decode(line))
    answers = [study.evaluate(line) for line in requests]
    results = [validate(a) for a in answers]
    assert [decode(line)["id"] for line in requests] == [a["id"] for a in answers]
    assert len({r["session_sha256"] for r in results}) == 1
    return results


def test_board_results_keep_coordinates_and_distinguish_port_changes():
    s = CandidateStudy(read(BASE), base_dir=EX, metric="next", boards=BOARDS, additional_coatings=[F])
    same, slot, changed, wide = rows(s, "boards")
    assert same["reasons"] == ["within_numerical_sensitivity"]
    assert slot["reasons"] == ["candidate_abstained"]
    for r in slot["scenarios"]:
        assert r["candidate"]["coordinates_mm"] == [125, 76]
        assert r["candidate"]["affected_reference"] == "In1.Cu"
        assert r["candidate"]["reasons"] == ["reference_gap"]
        assert r["change"] is None
    assert set(changed["reasons"]) == {"line_lengths_mm_mismatch", "port_geometry_mismatch"}
    assert wide["metrics"]["direction"] == "lower"
    assert wide["metrics"]["delta_max"] == pytest.approx(-0.0566180462)
    assert wide["metrics"]["delta_min"] == pytest.approx(-0.0617714169)
    one = CouplingStudy(read(BASE), base_dir=EX, metric="next", additional_coatings=[F])
    job = read(BASE)
    job["kicad"]["path"] = "partial-4-wide.kicad_pcb"
    reference = one.evaluate(job, base_dir=BOARDS)
    assert wide["comparisons_sha256"] == [reference["result_sha256"]]
    assert wide["metrics"] == reference["metrics"]


@pytest.mark.parametrize("key", ["spacing", "passive"])
def test_shared_load_across_both_films_and_boards(key):
    case = read(EX / "loads" / (key + ".load"))
    s = CandidateStudy(read(BASE), base_dir=EX, load=case, boards=BOARDS, additional_coatings=[F])
    same, slot, changed, wide = rows(s, "boards")
    assert same["metrics"] is slot["metrics"] is changed["metrics"] is None
    assert slot["scenarios"][0]["candidate"]["reasons"] == ["reference_gap"]
    assert "port_geometry_mismatch" in changed["reasons"]
    expected = []
    for coating, row in zip((None, F), wide["scenarios"], strict=True):
        base = read(BASE)
        base["coating"] = coating
        dest = deepcopy(base)
        dest["kicad"]["path"] = "partial-4-wide.kicad_pcb"
        r = LoadStudy(base, base_dir=EX).compare(LoadStudy(dest, base_dir=BOARDS), case)
        expected.append(r["result_sha256"])
        assert row["change"] == r["metrics"] and row["coating"] == coating
    assert wide["comparisons_sha256"] == expected
    if key == "passive":
        assert wide["metric"] == "passive_transfer" and wide["units"] == "1"
        assert wide["metrics"]["direction"] == "never_higher"
        assert wide["metrics"]["smaller_over_larger_max"] == pytest.approx(0.75483271228)
    else:
        assert wide["metric"] == "loaded_peak" and wide["units"] == "V/V"
        assert wide["metrics"]["delta_window_v_per_v"] == pytest.approx([-0.01647197783, -0.00071727158])


def test_reversal_of_the_shared_rc_is_preserved_not_an_average():
    s = CandidateStudy(read(LONG), load=read(EX / "loads/band.load"))
    closer, split, wide = rows(s, "sections")
    assert closer["metrics"]["direction"] == "higher" and wide["metrics"]["direction"] == "lower"
    assert split["reasons"] == ["load_reversal"]
    assert split["scenarios"][0]["change"] is None
    witnesses = split["scenarios"][0]["witnesses"]
    assert {r["direction"] for r in witnesses} == {"lower", "higher"}
    for r in witnesses:
        assert r["baseline"]["c_pf"] == r["candidate"]["c_pf"] == r["c_pf"]


def test_reversal_of_material_survives_a_stream_of_revisions():
    s = CandidateStudy(read(EX / "ranking/length-44.json"), metric="next", additional_coatings=[F])
    first, _, reversed_, last = rows(s, "lengths")
    assert first["metrics"]["direction"] == last["metrics"]["direction"] == "higher"
    assert reversed_["reasons"] == ["scenario_reversal"]
    assert [v["change"]["direction"] for v in reversed_["scenarios"]] == ["lower", "higher"]


@pytest.mark.parametrize(
    "metric", ["integrated_cm_pf", "integrated_lm_nh", "max_k_c", "max_k_l", "next", "fext"]
)
def test_matching_direct_metric_without_reusing_input_or_output_objects(metric):
    raw = read(LONG)
    if metric not in ("next", "fext"):
        del raw["reference_ohm"], raw["sweep"]
    baseline = CouplingTask.model_validate(raw)
    s = CandidateStudy(baseline, metric=metric)
    baseline.sections[1].gap_mm = 0.40
    req = decode((INPUTS / "sections.jsonl").read_bytes().splitlines()[-1])
    direct = CouplingStudy(raw, metric=metric).evaluate({**raw, "sections": req["sections"]})
    r = validate(s.evaluate(req))
    assert r["comparisons_sha256"] == [direct["result_sha256"]]
    assert r["metrics"] == direct["metrics"]
    if metric.startswith("integrated"):
        assert r["sweep"] is None and r["reference_ohm"] is None
    r["scenarios"][0]["candidate"]["reasons"].append("edit")
    if r["sweep"]:
        r["sweep"]["points"] = 2
    again = validate(s.evaluate({**req, "id": "again"}))
    assert r["result_sha256"] == again["result_sha256"]


def test_changes_to_load_and_films_do_not_escape_into_later_responses():
    condition = read(EX / "loads/spacing.load")
    original = deepcopy(condition)
    film = deepcopy(F)
    s = CandidateStudy(read(LONG), load=condition, additional_coatings=[film])
    req = decode((INPUTS / "sections.jsonl").read_bytes().splitlines()[-1])
    condition["unknown"]["max_pf"] = 200
    film["er"] = 3.7
    r = validate(s.evaluate(req))
    assert r["load"] == original and r["scenarios"][1]["coating"] == F
    r["load"]["unknown"]["max_pf"] = 300
    r["scenarios"][1]["coating"]["er"] = 2.2
    assert validate(s.evaluate(req))["result_sha256"] == r["result_sha256"]
    t = CandidateStudy(read(LONG), load=original)
    assert validate(t.evaluate(req))["session_sha256"] != r["session_sha256"]


@pytest.fixture(scope="module")
def explicit():
    return CandidateStudy(read(LONG), metric="next")


@pytest.mark.parametrize(
    "bad",
    [
        b"{",
        b"\xff",
        b'{"id":"a","id":"a"}',
        b'{"id":"x","sections": NaN}',
        b'{"id":"\\ud800","sections":[]}',
        b"[]",
        b'{"id":"ok","sections":[]}',
        {"id": "x", "board": "x.kicad_pcb"},
        {"id": "x", "sections": read(LONG)["sections"], "sweep": None},
        {"id": "x", "sections": read(LONG)["sections"], "coating": F},
        {"id": "x", "sections": read(LONG)["sections"], "load": {}},
        {"id": "x", "sections": read(LONG)["sections"], "settings": {"resolution": 8}},
        {"id": "x", "sections": read(LONG)["sections"], "board": "x.kicad_pcb"},
        {"id": "x", "sections": [read(LONG)["sections"][0]]},
        {"id": "x", "sections": [dict(read(LONG)["sections"][1], gap_mm=200)]},
    ],
)
def test_malformed_or_changed_conditions_are_not_abstentions(explicit, bad):
    assert validate(explicit.evaluate(bad)) is None


@pytest.mark.parametrize(
    "board",
    [
        "../a.kicad_pcb",
        r"..\a.kicad_pcb",
        "a/b.kicad_pcb",
        "D:a.kicad_pcb",
        "//example/x.kicad_pcb",
        "a.json",
        "absent.kicad_pcb",
        " a.kicad_pcb",
    ],
)
def test_only_basenames_from_the_selected_directory(board, tmp_path):
    s = CandidateStudy(read(BASE), base_dir=EX, metric="next", boards=tmp_path)
    r = s.evaluate({"id": "x", "board": board})
    assert r["error"] in {"invalid_request", "invalid_geometry"}
    assert validate(r) is None


def test_drains_long_row_and_flushes_whole_replies(explicit):
    class Sink(BytesIO):
        flushes = 0

        def flush(self):
            super().flush()
            self.flushes += 1

    line = (INPUTS / "sections.jsonl").read_bytes().splitlines()[-1]
    sink = Sink()
    counts = run(BytesIO(b"X" * (3 * MAX_LINE) + b"\n{\n" + line + b"\n" + line), sink, explicit)
    assert counts == {"ok": 2, "abstain": 0, "invalid": 2, "total": 4}
    assert sink.flushes == 4
    a, b, c, d = [decode(r) for r in sink.getvalue().splitlines()]
    assert a["error"] == "line_too_long" and b["error"] == "invalid_request"
    assert validate(c) == validate(d)


def test_baseline_and_board_directory_required(tmp_path):
    for arg in (
        {},
        {"metric": "next", "load": read(EX / "loads/spacing.load")},
        {"metric": "next", "boards": tmp_path},
        {"metric": "next", "additional_coatings": [F, F]},
    ):
        with pytest.raises(ValueError):
            CandidateStudy(read(LONG), **arg)
    with pytest.raises(ValueError):
        CandidateStudy(read(BASE), metric="next", base_dir=EX)
    with pytest.raises(ValueError):
        CandidateStudy(read(BASE), metric="next", base_dir=EX, boards=BASE)


def test_abstained_scenario_cannot_be_overruled_by_another_material():
    ok = {"change": {"direction": "never_higher", "smaller_over_larger_max": 0.1}, "reasons": []}
    failure = {"change": None, "reasons": ["passive_dominance_unresolved"]}
    reverse = {"change": {"direction": "never_lower", "smaller_over_larger_max": 0.1}, "reasons": []}
    assert _decision([ok, failure]) == (None, failure["reasons"])
    assert _decision([ok, reverse]) == (None, ["scenario_reversal"])
    with pytest.raises(ArithmeticError):
        _decision([ok, {"change": None, "reasons": []}])


def test_cli_stats_schemas_and_exit_codes(capfd, tmp_path):
    for name, adapter in (("request", REQUEST), ("result", RESPONSE)):
        assert main(["--schema", name]) == 0
        payload = decode(capfd.readouterr().out)
        assert payload == adapter.json_schema()
        Draft202012Validator.check_schema(payload)
    flags = [str(LONG), "--load", str(EX / "loads/band.load"), "--stats", "--input"]
    assert main([*flags, str(INPUTS / "sections.jsonl")]) == 3
    out, err = capfd.readouterr()
    assert json.loads(err) == {"ok": 2, "abstain": 1, "invalid": 0, "total": 3}
    assert [json.loads(r)["status"] for r in out.splitlines()] == ["ok", "abstain", "ok"]
    f = tmp_path / "ok.jsonl"
    f.write_bytes((INPUTS / "sections.jsonl").read_bytes().splitlines()[0])
    assert main([*flags, str(f)]) == 0
    capfd.readouterr()
    f.write_bytes(b"")
    assert main([*flags, str(f)]) == 2
    capfd.readouterr()
    f.write_bytes(b"bad\n")
    assert main([*flags, str(f)]) == 2
    out, err = capfd.readouterr()
    assert json.loads(out)["error"] == "invalid_request" and json.loads(err)["invalid"] == 1


def test_failed_fixed_baseline_skips_new_solves_and_preserves_the_failed_diagnostic(monkeypatch):
    load = read(EX / "loads/band.load")
    s = CandidateStudy(read(LONG), load=load, additional_coatings=[F])

    def unexpected(*args, **kwargs):
        raise AssertionError("must skip new field preparations for this fixed baseline")

    monkeypatch.setattr("pcbphys.feedback.stream.LoadStudy", unexpected)
    outputs = rows(s, "sections")
    for out in outputs:
        assert out["reasons"] == ["baseline_load_abstained"]
        assert out["metrics"] is None and not out["candidate_evaluated"]
        assert not out["comparisons_sha256"] and out["resolution"] == 12
        assert all(row["candidate"] is None and row["change"] is None for row in out["scenarios"])
        details = out["scenarios"][1]["baseline"]
        assert details["load_sensitivity_v_per_v"] > load["max_change_v_per_v"]
        assert details["reasons"] == ["load_numerical_sensitivity"]
    assert len({r["candidate_input_sha256"] for r in outputs}) == 3
    assert validate(s.evaluate({"id": "bad", "sections": []})) is None


def test_only_explicit_resolution_change_can_start_a_new_comparison():
    opts = {"load": read(EX / "loads/band.load"), "additional_coatings": [F]}
    coarse = CandidateStudy(read(LONG), **opts)
    fine = CandidateStudy(read(LONG), **opts, resolution=24)
    req = decode((INPUTS / "sections.jsonl").read_bytes().splitlines()[-1])
    a, b = (validate(s.evaluate(req)) for s in (coarse, fine))
    assert a["session_sha256"] != b["session_sha256"]
    assert not a["candidate_evaluated"] and b["candidate_evaluated"]
    assert b["resolution"] == 24
    assert b["load"] == a["load"] and b["sweep"] == a["sweep"]
    assert b["scenarios"][1]["baseline"]["load_sensitivity_v_per_v"] < 0.001
    assert b["metrics"]["direction"] == "lower"
    assert validate(coarse.evaluate(req)) == a


@pytest.mark.parametrize("bad", [True, 0, 7, 11, 33, "12"])
def test_resolution_is_a_declared_fixed_setting(bad):
    with pytest.raises(ValueError):
        CandidateStudy(read(LONG), metric="next", resolution=bad)


def test_failed_kicad_baseline_never_reports_a_candidate_score(monkeypatch):
    s = CandidateStudy(read(EX / "partial-4-slot.json"), base_dir=EX, metric="next", boards=BOARDS)

    def unexpected(*args, **kwargs):
        raise AssertionError("Rejected baseline")

    monkeypatch.setattr(CouplingStudy, "evaluate", unexpected)
    out = validate(s.evaluate({"id": "first", "board": "partial-4-wide.kicad_pcb"}))
    assert out["reasons"] == ["baseline_abstained"] and not out["candidate_evaluated"]
    assert out["scenarios"][0]["baseline"]["coordinates_mm"] == [125, 76]
    assert out["scenarios"][0]["candidate"] is None
