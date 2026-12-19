"""A reusable baseline should never award a missing or scenario-dependent metric."""

from copy import deepcopy
from pathlib import Path

import pytest

from pcbphys import feedback
from pcbphys.contract import decode, digest
from pcbphys.coupling import CouplingTask
from pcbphys.feedback import METRICS, CouplingStudy
from pcbphys.feedback.__main__ import main

EX = Path(__file__).resolve().parents[1] / "examples/coupling"
FILM = {"model": "rectangular_conformal", "thickness_mm": 0.015, "er": 3.4, "source": "Assumed 15 um"}


def job(name="partial-4"):
    return decode((EX / f"{name}.json").read_bytes())


def check(r, reason=None):
    assert r["hardware_validation"] == "not_established"
    assert r["result_sha256"] == digest({k: v for k, v in r.items() if k != "result_sha256"})
    if reason:
        assert r["metrics"] is None and r["status"] == "abstain" and not r["quality"]["passed"]
        assert reason in r["quality"]["reasons"]
    else:
        assert r["status"] == "ok" and r["metrics"] and r["quality"] == {"passed": True, "reasons": []}


@pytest.mark.parametrize("key", METRICS)
def test_same_scope_spacing(key):
    study = CouplingStudy(job(), metric=key, base_dir=EX, additional_coatings=[FILM])
    r = study.evaluate(job("partial-4-wide"))
    check(r)
    assert r["metrics"]["direction"] == "lower"
    assert r["metrics"]["delta_min"] <= r["metrics"]["delta_max"] < 0
    for v in r["scenarios"]:
        b = v["baseline"]["readout"]
        a = v["candidate"]["readout"]
        assert v["change"]["delta"] == a["value"] - b["value"]
        assert v["change"]["combined_sensitivity_abs"] == a["sensitivity_abs"] + b["sensitivity_abs"]
        assert v["change"]["delta"] < -v["change"]["combined_sensitivity_abs"]
        assert v["candidate"]["context"]["coating"] == v["coating"]
        assert v["baseline"]["board_sha256"] != v["candidate"]["board_sha256"]


def test_reversal_not_a_global_winner():
    a, b = job("ranking/length-44"), job("ranking/length-46")
    bare = CouplingStudy(a, metric="next").evaluate(b)
    check(bare)
    assert bare["metrics"]["direction"] == "lower"
    r = CouplingStudy(a, metric="next", additional_coatings=[FILM]).evaluate(b)
    check(r, "scenario_reversal")
    assert [s["change"]["direction"] for s in r["scenarios"]] == ["lower", "higher"]
    assert r["scenarios"][0]["change"]["delta"] < -0.020
    assert r["scenarios"][1]["change"]["delta"] > 0.026


def test_study_keeps_an_immutable_baseline(monkeypatch):
    a = job("contiguous")
    b = job("separated")
    film = deepcopy(FILM)
    seen = []
    solve = feedback.solve

    def recording(task, **kwargs):
        seen.append(task.name)
        return solve(task, **kwargs)

    monkeypatch.setattr(feedback, "solve", recording)
    study = CouplingStudy(a, metric="next", additional_coatings=[film])
    a["sections"][1]["gap_mm"] = 1
    film["er"] = 1.5
    r = study.evaluate(b)
    check(r)
    expected = deepcopy(r)
    r["scenarios"][0]["baseline"]["readout"]["value"] = 12
    r["conditions"]["stackup"]["er"] = 12
    r["additional_coatings"][0]["er"] = 12
    assert study.evaluate(CouplingTask.model_validate(b)) == expected
    assert seen == ["contiguous"] * 2 + ["separated"] * 4


@pytest.mark.parametrize(
    "field,value",
    [
        ("reference_ohm", 75),
        ("sweep", {"stop_hz": 1e9, "points": 161}),
        ("coating", FILM),
        ("settings", {"resolution": 14}),
        ("kicad", {**job()["kicad"], "nets": ["VIC", "AGG"]}),
        ("kicad", {**job()["kicad"], "clearance_mm": 1.9}),
        ("kicad", {**job()["kicad"], "port_inset_mm": 0.9}),
    ],
)
def test_incompatible_settings_cannot_be_ranked(field, value):
    study = CouplingStudy(job(), metric="next", base_dir=EX)
    r = study.evaluate({**job(), field: value})
    check(r, field + "_mismatch")
    assert not r["scenarios"]


def test_stacks_and_length_guard():
    a = job("intrinsic")
    b = deepcopy(a)
    study = CouplingStudy(a, metric="integrated_cm_pf")
    b["sections"][0]["length_mm"] = 10
    check(study.evaluate(b), "line_lengths_mm_mismatch")
    allowed = CouplingStudy(a, metric="integrated_cm_pf", allow_length_change=True)
    check(allowed.evaluate(b))
    b["stackup"]["er"] = 3.9
    check(allowed.evaluate(b), "stackup_mismatch")
    with pytest.raises(ValueError, match="explicit"):
        CouplingStudy(job(), metric="next", allow_length_change=True, base_dir=EX)


def test_near_and_exact_ties():
    x = job("intrinsic")
    study = CouplingStudy(x, metric="integrated_lm_nh")
    check(study.evaluate(x), "within_numerical_sensitivity")
    x["sections"][0]["gap_mm"] += 1e-6
    r = study.evaluate(x)
    check(r, "within_numerical_sensitivity")
    assert r["scenarios"][0]["change"]["delta"] < 0


def test_refusals_have_evidence_but_no_aggregate():
    for a, b, side in [
        ("partial-4", "partial-4-slot", "candidate"),
        ("partial-4-slot", "partial-4", "baseline"),
    ]:
        r = CouplingStudy(job(a), metric="next", base_dir=EX).evaluate(job(b))
        check(r, side + "_abstained")
        v = r["scenarios"][0]
        assert v["change"] is None
        assert v[side]["reasons"] == ["reference_gap"]
        assert v[side]["coordinates_mm"] == [125, 76]
        assert v[side]["affected_reference"] == "In1.Cu"


def test_unresolvable_extra_material_is_not_silently_ignored():
    thick = {**FILM, "thickness_mm": 0.2}
    r = CouplingStudy(job(), metric="next", base_dir=EX, additional_coatings=[thick]).evaluate(
        job("partial-4-wide")
    )
    check(r, "candidate_abstained")
    assert r["scenarios"][0]["change"]["direction"] == "lower"
    assert r["scenarios"][1]["change"] is None


def test_change_between_scenarios_detected(monkeypatch):
    solve = feedback.solve

    def altered(task, **kwargs):
        r = solve(task, **kwargs)
        if task.coating:
            r["provenance"]["board_sha256"] = "f" * 64
        return r

    monkeypatch.setattr(feedback, "solve", altered)
    with pytest.raises(ValueError, match="board changed"):
        CouplingStudy(job(), metric="next", base_dir=EX, additional_coatings=[FILM])


def test_invalid_model_pairing():
    with pytest.raises(ValueError, match="wave metric"):
        CouplingStudy(job("intrinsic"), metric="next")
    with pytest.raises(ValueError, match="Choose"):
        CouplingStudy(job(), metric="reward")
    with pytest.raises(ValueError, match="Repeated"):
        CouplingStudy(job(), metric="next", additional_coatings=[FILM, {**FILM, "source": "different"}])
    with pytest.raises(ValueError, match="uncoated"):
        CouplingStudy({**job(), "coating": FILM}, metric="next", additional_coatings=[FILM])
    with pytest.raises(TypeError):
        CouplingStudy(job(), metric="next", additional_coatings=FILM)


def test_cli_files_do_not_clobber(tmp_path):
    args = [
        str(EX / "partial-4.json"),
        str(EX / "partial-4-wide.json"),
        "--metric",
        "next",
        "--add-film",
        "0.015",
        "3.4",
        "Assumed 15 um",
    ]
    p = tmp_path / "result.json"
    assert main([*args, "-o", str(p)]) == 0
    original = p.read_bytes()
    check(decode(original))
    assert main([*args, "-o", str(p)]) == 2
    assert p.read_bytes() == original
    dest = tmp_path / "other.json"
    assert main([args[0], str(EX / "partial-4-slot.json"), *args[2:], "-o", str(dest)]) == 3
    check(decode(dest.read_bytes()), "candidate_abstained")
    assert main([*args, "--add-film", "NaN", "1", "unknown", "-o", str(tmp_path / "invalid")]) == 2
    assert not (tmp_path / "invalid").exists()
