"""Variational brackets test the discrete error without assuming FVM ground truth."""

import json
from pathlib import Path

import numpy as np
import pytest
from benchmarks.compare import fixture_job

from pcbphys.evaluate import solve

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.mark.parametrize("name", ["strip", "constriction", "side_notch", "slot"])
def test_nested_primal_and_dual_bounds(name):
    coarse = solve(fixture_job(name, 0.65, 1)).report
    fine = solve(fixture_job(name, 0.65, 3)).report
    lo1, hi1 = coarse["cases"][0]["power_interval_w"]
    lo3, hi3 = fine["cases"][0]["power_interval_w"]
    assert lo3 <= fine["z_ohm"][0][0] + 1e-13
    assert hi3 >= fine["z_ohm"][0][0] - 1e-13
    assert lo3 >= lo1 - 1e-12 and hi3 <= hi1 + 1e-12
    if name == "strip":
        exact = 1.724e-8 / 35e-6 * 20 / 6
        assert lo3 <= exact <= hi3
        assert hi3 - lo3 < 1e-11
    else:
        assert hi3 - lo3 < (hi1 - lo1) * 0.6


def test_independent_mesh_inside_coarser_power_bracket():
    # Arbitrary points in port space, including sign cancellation.
    task = json.loads((EXAMPLES / "shared_return.json").read_bytes())
    task["settings"] = {"max_edge_mm": 0.4, "levels": 2}
    a = solve(task)
    assert a.report["quality"]["variational_bounds"]["available"]
    amps = np.random.default_rng(123).normal(size=(256, 2))
    interval = a.network.batch(amps).power_interval_w
    task["settings"] = {"max_edge_mm": 0.18, "levels": 2}
    finer = solve(task)
    b = finer.network.batch(amps)
    assert np.all(interval[:, 0] <= b.power_w + 1e-11)
    assert np.all(interval[:, 1] >= b.power_w - 1e-11)
    coarse = a.report["quality"]["variational_bounds"]
    assert np.all(np.array(coarse["z_entry_lower_ohm"]) <= finer.solution.z + 1e-12)
    assert np.all(np.array(coarse["z_entry_upper_ohm"]) >= finer.solution.z - 1e-12)


def test_hole_with_net_current_requires_a_cut_and_is_not_bracketed():
    job = fixture_job("slot", 0.4, 2)
    job["contacts"][1]["edge_mm"] = [[7, 1], [7, 4]]
    result = solve(job).report
    bounds = result["quality"]["variational_bounds"]
    assert not bounds["available"]
    assert "balanced" in bounds["reason"]
    assert "power_interval_w" not in result["cases"][0]


def test_lumped_parts_have_no_spurious_bounds():
    result = solve(json.loads((EXAMPLES / "kelvin.json").read_bytes()))
    assert not result.report["quality"]["variational_bounds"]["available"]
    assert result.network.batch([[1]]).power_interval_w is None
