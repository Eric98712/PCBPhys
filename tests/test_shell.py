"""Cylindrical wall tests, including independent modal and symmetry checks."""

from pathlib import Path

import numpy as np
import pytest
from benchmarks.shell import sector_task
from benchmarks.via3d.engine import job as annulus
from benchmarks.via3d.shell_analytic import shell_r

from pcbphys.evaluate import solve, solve_file
from pcbphys.schema import load_job

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.mark.parametrize("height", [0.165, 1.565])
@pytest.mark.parametrize("aperture", [45, 90])
@pytest.mark.parametrize("orientation", ["same", "opposite"])
def test_general_shell_matches_independent_modal_solution(height, aperture, orientation):
    j = sector_task(height, aperture, orientation, 48, 0.09)
    a = solve(j)
    assert a.report["status"] == "ok"
    assert a.network.z_ohm[0, 0] == pytest.approx(shell_r(height, aperture, orientation), rel=0.0035)
    (branch,) = a.report["cases"][0]["links"]
    assert branch["current_a"] == pytest.approx(1, abs=1e-9)
    assert branch["nonuniform_loss_w"] > 0
    fields = a.fields("drive")
    assert fields["wall_0_loss_w"].sum() == pytest.approx(branch["loss_w"], rel=1e-9)
    assert fields["wall_0_loss_w"].sum() + fields["loss_w"].sum() == pytest.approx(
        a.network.z_ohm[0, 0], rel=1e-9
    )
    assert np.linalg.norm(fields["wall_0_j_a_per_mm2"][:, 0]) > 0
    levels = a.report["quality"]["levels"]
    assert levels[1]["wall_triangles"] == 4 * levels[0]["wall_triangles"]
    assert levels[1]["wall_internal_nodes"] > levels[0]["wall_internal_nodes"]
    xy, v = fields["wall_0_sz_mm"], fields["wall_0_potential_v"]

    def seam(at):
        slots = np.flatnonzero(xy[:, 0] == at)
        return v[slots[np.argsort(xy[slots, 1])]]

    np.testing.assert_array_equal(seam(0), seam(xy[:, 0].max()))


def test_uniform_feed_reduces_to_axial_model():
    deviations = []
    for sides, edge in ((48, 0.08), (96, 0.04)):
        j = annulus(0.165, sides, edge)
        j["vias"][0]["model"] = "shell"
        a = solve(j)
        assert a.network.z_ohm[0, 0] == pytest.approx(shell_r(0.165, 360, "same"), rel=0.004)
        link = a.report["cases"][0]["links"][0]
        deviations.append(abs(link["nonuniform_loss_w"]))
    assert deviations[1] < deviations[0] / 3
    assert deviations[1] < 2e-9


def test_same_and_opposite_are_distinguishable_only_with_wall():
    for model in ["axial", "shell"]:
        z = [
            solve(sector_task(0.165, 90, s, 48, 0.09, model=model)).solution.z[0, 0]
            for s in ("same", "opposite")
        ]
        if model == "axial":
            assert abs(z[0] - z[1]) < 2e-6
        else:
            assert z[1] > z[0] * 1.2


def test_kicad_shell_expansion_is_traceable():
    simple, distributed = [solve_file(EXAMPLES / f"kicad/{f}.json") for f in ("dc_via", "dc_via_shell")]
    plain, shell = simple.report, distributed.report
    for k in ("geometry_sha256", "kicad_sha256"):
        assert plain["provenance"][k] == shell["provenance"][k]
    assert plain["provenance"]["protocol_sha256"] != shell["provenance"]["protocol_sha256"]
    assert shell["links"][0]["model"] == "shell"
    assert shell["cases"][0]["links"][0]["nonuniform_loss_w"] > 0
    assert distributed.network.z_ohm[0, 0] > simple.network.z_ohm[0, 0]


def test_mixed_models_taps_and_reversed_via_orientation():
    j = load_job(EXAMPLES / "via_pair.json")
    j.vias[0].model = "shell"
    j.vias[0].layers.reverse()
    j.settings.levels = 2
    a = solve(j)
    records = a.report["cases"][1]
    links = records["links"]
    assert np.isfinite(a.solution.x).all()
    assert records["input_power_w"] == pytest.approx(records["dissipated_w"], rel=1e-8)
    assert -links[1]["current_a"] + links[2]["current_a"] == pytest.approx(1.2, rel=1e-8)
    assert -links[0]["current_a"] + links[3]["current_a"] == pytest.approx(1, rel=1e-8)
    assert [pair["model"] for pair in a.report["links"]] == ["shell", "shell", "axial", "axial"]


def test_shell_budget_is_shared_with_sheets():
    j = sector_task(1.565, 90, "opposite", 48, 0.09)
    j["settings"]["max_nodes"] = 3500
    with pytest.raises(ValueError, match="max_nodes"):
        solve(j)
