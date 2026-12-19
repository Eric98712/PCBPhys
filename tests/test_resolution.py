"""Counterexamples where just watching a single terminal resistance is unsafe."""

import math
from pathlib import Path

import numpy as np
import pytest
from benchmarks import analog
from benchmarks.via3d.engine import job as ring_job

from pcbphys.compare import compare_power
from pcbphys.evaluate import solve, solve_file

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
RS = 1.724e-8 / 35e-6


def _entry(w, probes=False, mirror=False):
    sheet = {"net": "sig", "layer": "Cu"}
    job = {
        "format": "pcbphys.dc/1",
        "name": "25 by 1 mm, narrow current entrance",
        "layers": [{"id": "Cu", "z_mm": 0, "thickness_um": 35}],
        "copper": [dict(sheet, outline_mm=[[0, 0], [25, 0], [25, 1], [0, 1]])],
        "contacts": [
            dict(sheet, id="A", edge_mm=[[0, 0.5 - w / 2], [0, 0.5 + w / 2]], mode="uniform"),
            dict(sheet, id="B", edge_mm=[[25, 0], [25, 1]], mode="uniform"),
        ],
        "ports": [{"id": "P", "positive": "A", "negative": "B"}],
    }
    if probes:
        job.update(
            probes=[
                dict(sheet, id="V1", at_mm=[0.025, 0.075]),
                dict(sheet, id="V2", at_mm=[0.075, 0.875 if mirror else 0.125]),
            ],
            observations=[{"id": "read", "positive": "V1", "negative": "V2"}],
        )
    return job


@pytest.mark.parametrize("width", [0.02, 0.05, 0.5, 1])
def test_uniform_input_power_bracket(width):
    m = np.arange(1, 100001, dtype=float)
    # Only even cosine modes are excited by a centered opening.
    exact = RS * (25 + np.sum(np.sinc(m * width) ** 2 / (np.pi * m * np.tanh(2 * np.pi * m * 25))))
    r = solve(_entry(width)).report
    low, high = r["cases"][0]["power_interval_w"]
    assert low <= exact <= high
    q = r["quality"]
    if width < 0.1:
        assert q["levels"][-1]["changes"]["z_ohm"]["passed"]
        assert r["z_ohm"][0][0] < exact * 0.98
        assert "variational_power_gap_exceeds_tolerance" in q["reasons"]
        assert "uniform_edge_unresolved" in q["reasons"]
    if width == 1:
        assert r["status"] == "ok"
        assert compare_power(r, r, case_id="P", margin_w=1e-9)["decision"] == "equivalent"


@pytest.mark.parametrize("mirror", [True, False])
def test_widely_separated_points_can_also_have_the_wrong_polarity(mirror):
    job = _entry(0.5, True, mirror)
    # Rectangular cosine solution. Opposite-end image terms are below 1e-60.
    k = 2 * np.pi * np.arange(1, 1000, dtype=float)

    def field(x, y):
        return RS * (
            25
            - x
            + np.sum(2 * np.cos(k / 2) * np.sinc(k / (4 * np.pi)) * np.cos(k * y) * np.exp(-k * x) / k)
        )

    p, n = [field(*probe["at_mm"]) for probe in job["probes"]]
    assert (p - n) * 1e6 == pytest.approx(-3.86613, abs=0.0001)
    r = solve(job).report
    assert r["quality"]["variational_bounds"]["passed"]
    assert r["h_ohm"][0][0] > 0
    assert "point_probe_unresolved" in r["quality"]["reasons"]
    assert r["status"] == "abstain"
    assert not r["cases"][0]["observation_sign_resolved"]["read"]


def test_variational_bracket_includes_nontrivial_multiport_series():
    z, _ = analog.reference()
    a = solve(analog.task(0.4, 2))
    bounds = a.report["quality"]["variational_bounds"]
    assert bounds["available"]
    assert np.linalg.eigvalsh(z - bounds["lower_power_matrix_ohm"]).min() > 0
    assert np.linalg.eigvalsh(bounds["upper_power_matrix_ohm"] - z).min() > 0
    assert (bounds["z_entry_lower_ohm"] <= z).all()
    assert (bounds["z_entry_upper_ohm"] >= z).all()


def test_mixed_ideal_and_uniform_contacts():
    job = _entry(1)
    job["contacts"][1]["mode"] = "ideal"
    result = solve(job)
    lo, hi = result.report["cases"][0]["power_interval_w"]
    assert lo <= RS * 25 <= hi
    assert result.report["status"] == "ok"


@pytest.mark.parametrize("sides", [12, 96])
def test_refinement_cannot_repair_chord_error(sides):
    j = ring_job(0.08, 96, 0.025)
    j["vias"][0]["model"] = "shell"
    j["settings"]["via_sides"] = sides
    for c in j["contacts"]:
        c["holes_mm"][0] = [[x * 0.315 / 0.6, y * 0.315 / 0.6] for x, y in c["holes_mm"][0]]
    exact = RS * math.log(0.315 / 0.275) / math.pi + 1.724e-5 * 0.08 / (math.pi * (0.275**2 - 0.25**2))
    r = solve(j).report
    q = r["quality"]
    assert q["levels"][-1]["changes"]["z_ohm"]["passed"]
    if sides == 12:
        assert r["z_ohm"][0][0] > 1.06 * exact
        assert "via_polygon_unresolved" in q["reasons"]
        assert q["resolution_screen"]["findings"][0]["kind"] == "via_polygon"
    else:
        assert r["status"] == "ok"
        assert r["z_ohm"][0][0] == pytest.approx(exact, rel=0.0002)


def test_reject_point_on_fictitious_copper_inside_true_hole():
    j = ring_job(0.165, 48, 0.15)
    j["settings"]["via_sides"] = 12
    r = 0.27
    j["probes"] = [
        {
            "id": "v",
            "net": "via",
            "layer": "F.Cu",
            "at_mm": [r * math.cos(math.pi / 12), r * math.sin(math.pi / 12)],
        }
    ]
    with pytest.raises(ValueError, match="nominal barrel"):
        solve(j)


def test_batch_and_registered_sign_filter():
    a = solve_file(EXAMPLES / "kelvin.json")
    cases = a.report["cases"]
    for c, state in zip(cases, [True, True, False]):
        assert c["observation_sign_resolved"]["near"] is state
        assert c["kelvin"]["near"]["error_sign_resolved"] is state
        assert not c["kelvin"]["terminal"]["error_sign_resolved"]
    batch = a.network.batch([[2], [-2], [0]])
    assert batch.observation_sign_resolved.tolist() == [
        [c["observation_sign_resolved"][k] for k in a.network.observations] for c in cases
    ]
