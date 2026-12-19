"""Coverage of the deterministic survey and one-step adaptive resolution policy."""

from __future__ import annotations

from copy import deepcopy

import numpy as np
import pytest
from benchmarks import loop_population as survey
from pydantic import ValidationError

from pcbphys.contract import digest
from pcbphys.loops import compare, solve, solve_many
from pcbphys.loops.evaluate import verify_result
from pcbphys.loops.schema import LoopJob


def challenge(name):
    return next(j for j in survey.tasks() if j.name == name)


def test_survey_has_unique_disjoint_cases():
    jobs = list(survey.tasks())
    assert len(jobs) == len({digest(j.geometry.model_dump()) for j in jobs}) == 112
    slots = [j for j in jobs if j.geometry.kind == "slot"]
    posts = [j for j in jobs if j.geometry.kind == "via"]
    assert len(slots) == 48 and len(posts) == 64
    assert {len(j.geometry.returns) for j in posts} == {1, 2, 3, 4, 6, 8, 10, 12}
    assert all(not j.settings.refine_on_failure for j in jobs)
    assert all(survey.slot.screen(j.geometry) is None for j in slots)
    assert all(survey.barrels.screen(j.geometry) is None for j in posts)


@pytest.mark.parametrize("name", ["slot_007", "via_001", "via_004"])
def test_adaptive_retry_preserves_limits_and_evidence(name):
    initial = challenge(name)
    job = survey.retry_job(initial)
    r = solve(initial)
    assert r["status"] == "abstain" and r["metrics"] is None
    assert "refinement" not in r["quality"]
    recovered = solve(job, fields=True)
    assert verify_result(recovered) == recovered
    assert recovered["status"] == "ok"
    q = recovered["quality"]
    history = q["refinement"]
    assert history["initial_reasons"] == r["quality"]["reasons"]
    assert history["initial_max_relative_change"] == r["quality"]["diagnostics"]["max_relative_change"]
    assert history["final_order"] == 24
    assert job.settings.relative_change == initial.settings.relative_change
    assert job.settings.fraction_change == initial.settings.fraction_change
    fixed = initial.model_dump()
    fixed["settings"][job.geometry.kind + "_order"] = 24
    rerun = solve(fixed, fields=True)
    assert rerun["metrics"] == recovered["metrics"]
    assert rerun["fields"] == recovered["fields"]


@pytest.mark.parametrize("name", ["via_013", "via_014", "via_026", "via_039"])
def test_high_order_unresolved_remains_unscored(name):
    job = survey.retry_job(challenge(name))
    answer = solve(job, fields=True)
    assert answer["quality"]["refinement"]["final_order"] == 24
    assert answer["status"] == "abstain"
    assert answer["metrics"] is None and answer["fields"] is None
    assert "aperture_source_surface" in answer["quality"]["reasons"]
    verify_result(answer, accepted=False)


@pytest.mark.parametrize("name", ["via_001", "slot_007"])
def test_adaptive_modes_do_not_retry_out_of_scope_geometry(name):
    job = survey.retry_job(challenge(name)).model_dump()
    if name.startswith("via"):
        job["geometry"]["returns"] = []
        problem = "no_return_conductor"
    else:
        job["geometry"]["aperture"]["across_mm"] = 110.0 * job["geometry"]["height_mm"]
        problem = "open_or_split_plane"
    result = solve(job)
    assert result["quality"]["reasons"] == [problem]
    assert "refinement" not in result["quality"]


def test_batch_and_pair_use_declared_policy_consistently():
    first, second = [survey.retry_job(challenge(n)) for n in ["via_001", "via_013"]]
    result = solve_many({"a": first, "b": second})
    assert result["coverage"] == 0.5
    assert all(r["quality"]["refinement"] for r in result["rows"])
    spec = {"format": "pcbphys.loop.compare/1", "margin_nh": 0.01}
    r = compare(first, first, spec)
    assert r["decision"] == "equivalent"
    assert r["rows"][0]["left"]["quality"]["refinement"]["final_order"] == 24
    with pytest.raises(ValueError, match="settings"):
        compare(first, challenge("via_001"), spec)
    p = first.model_dump()
    p["settings"]["refine_on_failure"] = "yes"
    with pytest.raises(ValidationError):
        LoopJob.model_validate(p)


def test_failed_candidate_cannot_be_promoted_by_changing_refinement_metadata():
    r = solve(survey.retry_job(challenge("via_001")))
    history = r["quality"]["refinement"]
    history["initial_order"] = 6
    r.pop("result_sha256")
    r["result_sha256"] = digest(r)
    with pytest.raises(ValueError, match="refinement history"):
        verify_result(r)


def test_continuity_on_both_sides_of_adaptive_gate():
    """Perturb a return distance through the switch. Compare with a fixed-order solve."""
    base = challenge("via_001").model_dump()
    distance = np.array([base["geometry"]["returns"][0][k] for k in ("x_mm", "y_mm")])
    values = []
    modes = set()
    for scale in np.linspace(1, 1.8, 41):
        job = deepcopy(base)
        ret = job["geometry"]["returns"][0]
        ret["x_mm"], ret["y_mm"] = map(float, scale * distance)
        job["settings"]["refine_on_failure"] = True
        data = solve(job)
        verify_result(data)
        modes.add("refinement" in data["quality"])
        job["settings"].update(via_order=24, refine_on_failure=False)
        reference = solve(job)
        assert reference["status"] == "ok"
        m = data["metrics"]
        value = m["alternative_aperture_source"]["value_nh"]
        expected = reference["metrics"]["alternative_aperture_source"]["value_nh"]
        assert abs(value / expected - 1) < 1e-5
        values.append(value)
    assert modes == {False, True}
    assert np.all(np.diff(values) > 0)


def test_survey_keeps_unresolved_reference_out_of_quantiles():
    primary = {"inductance_nh": 1.2, "fractions": [1.0]}
    r1 = {"inductance_nh": 1.0, "fractions": [1.0], "surface_relative": 1e-3}
    r2 = {**r1, "surface_relative": 1e-7}
    r = survey.compare(primary, [r1, r2], "circle_collocation")
    assert r["reference_resolved"] and r["relative_difference"] == pytest.approx(0.2)
    for problem in [dict(r2, surface_relative=0.001), dict(r2, inductance_nh=1.1)]:
        r = survey.compare(primary, [r1, problem], "circle_collocation")
        assert not r["reference_resolved"] and r["relative_difference"] is None
        assert r["max_fraction_difference"] is None
