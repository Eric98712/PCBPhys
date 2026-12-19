"""Fixed suite control, independent mesh accounting and comparison outcomes."""

from __future__ import annotations

from copy import deepcopy

import numpy as np
import pytest
from benchmarks import coupling_extent as extent
from benchmarks import coupling_refinement as refinement
from benchmarks import coupling_survey as survey
from benchmarks import coupling_survey_fields as plan
from tools.coupling_audit import verify_retry
from tools.multilayer_replay import read

from pcbphys.coupling import CouplingTask


def test_inputs_precede_fields_and_keep_identical_port_planes():
    data = read(plan.PLAN)
    assert data == plan.experiment()
    assert len(data["groups"]) == 16 and len(data["metrics"]) == 4
    assert len(data["protocol"]["capacitors_pf"]) == 19
    for jobs in data["groups"].values():
        jobs = {k: CouplingTask.model_validate(v) for k, v in jobs.items()}
        base = jobs["base"]
        for key, j in jobs.items():
            assert (j.sweep, j.stackup, j.reference_ohm) == (
                base.sweep,
                base.stackup,
                base.reference_ohm,
            )
            a, b = base.sections[0], j.sections[0]
            assert a.length_mm == b.length_mm
            assert b.gap_mm - a.gap_mm == pytest.approx(
                {"base": 0, "gap_1um": 0.001, "gap_120um": 0.12, "widen_80um": -0.04}[key]
            )
            if key == "widen_80um":
                assert b.gap_mm + sum(b.widths_mm) / 2 == pytest.approx(a.gap_mm + sum(a.widths_mm) / 2)


@pytest.mark.parametrize(
    "side,reference,count,want",
    [
        (None, "higher", 0, "solver_abstained"),
        ("lower", "lower", 1, "agreed"),
        ("higher", "lower", 1, "opposed"),
        ("lower", "reversal", 2, "opposed"),
        ("higher", "unresolved", 0, "reference_unresolved"),
        ("higher", "unresolved", 1, "opposed"),
        ("lower", "unresolved", 1, "reference_unresolved"),
    ],
)
def test_no_clear_counterexample_is_hidden(side, reference, count, want):
    assert survey.outcome({"direction": side}, {"direction": reference, "resolved_lower": count}) == want


@pytest.mark.parametrize(
    "values,direction",
    [
        ([-1, -2, -3], "lower"),
        ([1, 2, 3], "higher"),
        ([1, -2, 0], "reversal"),
        ([1, 0, 3], "unresolved"),
        ([-1, 0, -3], "unresolved"),
    ],
)
def test_reference_all_subcases_must_separate(values, direction):
    x = np.array(values)
    assert survey._classify(x - 0.2, x + 0.2) == direction


def test_reference_change_keeps_both_sides_and_sampling_changes():
    def item(values):
        return {"peaks": [{"next": [x]} for x in values]}

    row = survey._direction(
        item([0.06, 0.09, 0.10, 0.085]), item([0.04, 0.06, 0.05, 0.04]), "next", 1e-10
    )
    assert row["direction"] == "lower"
    assert row["change_allowance"] == pytest.approx([0.0450000002])
    assert row["coarse_change_sum"] == pytest.approx([0.05])
    assert row["delta"] == pytest.approx([-0.05])


def test_reference_rc_matched_shunts_and_open_drive():
    f = np.array([0, 1e9])
    s = np.zeros((2, 4, 4), complex)
    s[1, 3, 0] = 0.2
    s[1, 3, 3] = 0.3j
    p = survey._peaks(s, f, {"rc_ohm": 50, "capacitors_pf": [0.0, 1.0]})
    assert p["rc_far2"][0] == pytest.approx(0.1)
    y = 1 + 2j * np.pi * 1e9 * 1e-12 * 50
    g = (1 - y) / (1 + y)
    assert p["rc_far2"][1] == pytest.approx(abs(0.1 * (1 + g) / (1 - 0.3j * g)))


def test_incomplete_record_never_fills_missing_fields():
    f = np.array([0, 1, 2])
    with pytest.raises(ValueError, match="missing refinement"):
        survey._baseline({"sweep": {"start_hz": 0, "stop_hz": 2}}, [], {"reference_points": 3})
    with pytest.raises(ValueError, match="field residual"):
        survey._reference(
            {}, {"vacuum_f_m": np.eye(2), "c_f_m": np.eye(2), "residual": 1e-3, "dofs": 5000}, f
        )


def test_wrong_plan_rejected_before_recomputing():
    design = deepcopy(plan.experiment())
    design["protocol"]["reference_points"] = 81
    with pytest.raises(ValueError, match="different plan"):
        survey.benchmark(design, {})


def test_disk_sign_uses_both_ratios_and_positive_frequencies():
    f = np.linspace(0, 3e9, 13)

    def sample(v):
        s = np.zeros((len(f), 4, 4), complex)
        s[:, 3, 0] = v
        s[0] = 0
        return {"frequencies": f, "matrices": [s, s, s]}

    x = sample(0.05)
    y = sample(0.025)
    assert survey._passive(x, y, 1e-10)["direction"] == "lower"
    assert survey._passive(y, x, 1e-10)["direction"] == "higher"
    assert survey._passive(x, x, 1e-10)["direction"] == "unresolved"
    y["matrices"][0][4, 3, 0] = 0.07
    assert survey._passive(x, y, 1e-10)["direction"] == "reversal"
    assert survey._passive(x, sample(0), 1e-10)["direction"] == "unresolved"


def test_refinement_changes_only_resolution_and_keeps_the_original_untouched():
    base = plan.experiment()["groups"]["surface-1"]["base"]
    original = deepcopy(base)
    copy = refinement.refine(base)
    assert CouplingTask.model_validate(base).settings.resolution == 12
    assert copy.pop("settings") == {"resolution": 24}
    assert copy == base == original
    copy["sections"][0]["gap_mm"] = 1.0
    assert base == original
    with pytest.raises(ValueError, match="default base"):
        refinement.refine(dict(base, settings={"resolution": 12}))


@pytest.mark.parametrize("error", ["missing", "duplicate", "unrelated", "hash", "reference", "outcome"])
def test_only_linked_initial_abstentions_are_replayed(error):
    first, retry = read(survey.RESULT), read(refinement.DEST)
    verify_retry(first, retry)
    rows = retry["rows"]
    if error == "missing":
        rows.pop()
    elif error == "duplicate":
        rows[-1] = rows[0]
    elif error == "unrelated":
        rows[0]["base"] = "unrelated"
    elif error == "hash":
        rows[0]["first_sha256"] = rows[-1]["first_sha256"]
    elif error == "reference":
        rows[0]["reference_direction"] = "tampered"
    else:
        rows[0]["outcome"] = "tampered"
    with pytest.raises(ValueError, match="resolution retry"):
        verify_retry(first, retry)


def test_changed_original_invalidates_a_retry():
    first = read(survey.RESULT)
    first["rows"].pop()
    with pytest.raises(ValueError, match="Stale original"):
        refinement.benchmark(first)


def test_expanded_check_covers_all_surface_designs_and_no_inner_traces():
    _, groups, records = extent.source.inputs()
    assert set(groups) == {f"{s}-{i}" for s in ("surface", "surface_plies") for i in range(1, 5)}
    assert len([k for jobs in groups.values() for k in jobs]) == 32
    assert all(records["groups"][name]["base"][-1]["n"] == 20 for name in groups)


def test_expanded_spread_keeps_all_three_changes_and_both_layouts():
    def sample(a):
        return [{"next": [v]} for v in a]

    no_change = [0.1] * 6
    vals = [0.12, 0.115, 0.104, 0.1, 0.098, 0.099]
    value, d = extent._spread(vals, 1e-10)
    assert value == 0.1 and d == pytest.approx(0.0070000001)
    test = extent._direction(sample(vals), sample(np.array(vals) - 0.01), "next", 1e-10)
    assert test["direction"] == "unresolved"
    assert test["allowance"] == pytest.approx([0.0140000002])
    fixed = extent._direction(sample(no_change), sample(np.array(vals) - 0.01), "next", 1e-10)
    assert fixed["direction"] == "lower"
    with pytest.raises(ValueError, match="incomplete samples"):
        extent._spread(vals[:-1], 0.0)


def test_surface_uses_positive_frequencies_and_preserves_opposing_points():
    def cases(values):
        f = np.array([0.0, 1e9, 2e9])
        s = np.zeros((len(f), 4, 4), complex)
        s[1:, 3, 0] = values
        return [(f, s)] * 6

    a, b = cases([0.02, 0.03]), cases([0.01, 0.02])
    assert extent._disk(a, b, 1e-10)["direction"] == "lower"
    assert extent._disk(b, a, 1e-10)["direction"] == "higher"
    assert extent._disk(a, cases([0.03, 0.01]), 1e-10)["direction"] == "reversal"
    assert extent._disk(a, cases([0.0, 0.01]), 1e-10)["direction"] == "unresolved"
    assert extent._disk(a, a, 1e-10)["direction"] == "unresolved"
