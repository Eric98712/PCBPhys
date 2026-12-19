"""Complementary field checks for distributed, connected and singular DC readings."""

import json
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
from benchmarks.compare import fixture_job
from benchmarks.shell import sector_task
from benchmarks.via3d.shell_analytic import shell_r

from pcbphys.cli import main
from pcbphys.contract import digest
from pcbphys.enclosure import enclose, enclose_file
from pcbphys.evaluate import solve, solve_file
from pcbphys.limits import _column_extrema, enclosed_ranges

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def _contact(kind="interface"):
    sheet = {"layer": "Cu", "net": "test"}

    def area(left, bottom, right, top):
        return {**sheet, "outline_mm": [[left, bottom], [right, bottom], [right, top], [left, top]]}

    port = area(0.5, 0.25, 1.3, 1.75)
    contact = {"id": "source", **port, "mode": kind}
    if kind == "interface":
        contact["contact_ohm_mm2"] = 0.0009
    return {
        "name": "Overlapping but electrically distinct contact and voltage functional",
        "format": "pcbphys.dc/1",
        "layers": [{"id": "Cu", "z_mm": 0, "thickness_um": 35}],
        "copper": [area(0, 0, 5, 2)],
        "contacts": [contact, dict(sheet, id="sink", edge_mm=[[5, 0], [5, 2]])],
        "probes": [{"id": "read", **port}, {"id": "offset", **area(1.1, 0.6, 1.8, 1.6)}],
        "ports": [{"id": "drive", "positive": "source", "negative": "sink"}],
        "observations": [
            {"id": "contact_drop", "positive": "source", "negative": "read"},
            {"id": "offset_drop", "positive": "source", "negative": "offset"},
        ],
        "settings": {"max_edge_mm": 0.3, "levels": 2},
    }


def _check(result):
    assert result["available"]
    assert result["checks"]["max_primal_residual_a"] < 1e-7
    assert result["checks"]["max_integrated_flux_residual_a"] < 1e-7
    assert result["checks"]["hypercircle_mismatch_normalized"] < 1e-7
    assert result["enclosure_sha256"] == digest(
        {k: v for k, v in result.items() if k != "enclosure_sha256"}
    )
    low, high = np.asarray(result["lower_ohm"]), np.asarray(result["upper_ohm"])
    assert np.linalg.eigvalsh(high - low).min() > -1e-13
    return low, high


@pytest.mark.parametrize("kind", ["interface", "ideal", "uniform"])
def test_coincident_terminal_minus_probe_virtual_load_has_no_sheet_current(kind):
    r = enclose(solve(_contact(kind)))
    expected = 0.0009 / (0.8 * 1.5) if kind == "interface" else 0.0
    lo, hi = _check(r)
    assert lo[1, 1] == pytest.approx(expected, abs=3e-13)
    assert hi[1, 1] == pytest.approx(expected, abs=3e-13)
    assert lo[0, 1] == pytest.approx(expected, abs=3e-13)
    assert hi[0, 1] == pytest.approx(expected, abs=3e-13)
    a, b = r["cases"]["drive"]["observation_interval_v"]["contact_drop"]
    assert a <= expected + 1e-14 and b >= expected - 1e-14
    assert r["checks"]["direct_gap_diagonal_ohm"][1] < 1e-20


@pytest.mark.parametrize("kind", ["ideal", "uniform", "interface"])
def test_nested_overlapping_observations(kind):
    a = solve(_contact(kind))
    lo, hi = _check(enclose(a))
    lo2, hi2 = _check(enclose(a, extra_levels=1))
    assert np.linalg.eigvalsh(lo2 - lo).min() > -1e-13
    assert np.linalg.eigvalsh(hi - hi2).min() > -1e-13
    assert hi2[2, 2] - lo2[2, 2] < 0.65 * (hi[2, 2] - lo[2, 2])


def test_component_separation_and_balanced_currents():
    j = _contact()
    j["copper"].append({"layer": "Cu", "net": "idle", "outline_mm": [[6, 0], [7, 0], [7, 1], [6, 1]]})
    r = enclose(solve(j))
    _check(r)
    assert "unexcited" in " ".join(r["warnings"])


def test_hole_with_nonzero_net_injection_does_not_need_stream_cut():
    j = fixture_job("slot", 0.5, 2)
    j["contacts"][1]["edge_mm"] = [[7, 1], [7, 4]]
    a = solve(j)
    assert not a.report["quality"]["variational_bounds"]["available"]
    result = enclose(a, observations=[])
    lo, hi = _check(result)
    refined = solve(fixture_job("slot", 0.5, 2))
    other = enclose(refined, observations=[])
    assert other["upper_ohm"][0][0] > other["lower_ohm"][0][0] > 0
    assert lo[0, 0] <= a.solution.z[0, 0] <= hi[0, 0]
    assert len(result["columns"]) == 1


@pytest.mark.parametrize("model", ["axial", "shell"])
def test_real_multilayer_tapped_rim_dual_continuity(model):
    j = json.loads((EXAMPLES / "via_pair.json").read_bytes())
    j["settings"].update(levels=1, max_edge_mm=0.6)
    j["vias"][0]["model"] = model
    j["vias"][0]["layers"].reverse()
    r = enclose(solve(j), observations=[])
    lo, hi = _check(r)
    assert r["status"] == "abstain" and "base_report_abstained" in r["reasons"]
    assert np.all(np.diag(hi) > np.diag(lo))
    assert r["cases"]["split"]["power_interval_w"][0] > 0


def test_analytic_shell_close_and_updates_do_not_leak_into_primary():
    j = sector_task(0.165, 90, "opposite", 48, 0.09)
    a = solve(j)
    report = deepcopy(a.report)
    r = enclose(a)
    _check(r)
    assert a.report == report
    # Shell radius is exact. Circle/outer electrode remain polygonal, so
    # this empirical comparison with a circular reference is not a theorem.
    lo, hi = r["cases"]["drive"]["power_interval_w"]
    assert lo <= shell_r(0.165, 90, "opposite") <= hi


@pytest.mark.parametrize("bad", [-1, 4, True, "2", 1.2])
def test_extra_levels_must_be_small_integers(bad):
    with pytest.raises(ValueError, match="extra_levels"):
        enclose(solve(_contact()), extra_levels=bad)


def test_unknown_or_repeated_observation_is_rejected():
    a = solve(_contact())
    for labels in (["X"], ["contact_drop"] * 2, "contact_drop"):
        with pytest.raises(ValueError, match="observation"):
            enclose(a, observations=labels)
    a.board.job.temperature_c += 10
    with pytest.raises(ValueError, match="Protocol"):
        enclose(a)


def test_cli_points_are_explicitly_not_supported(tmp_path):
    target = tmp_path / "result.json"
    base = ["enclose", str(EXAMPLES / "strip.json"), "-o", str(target)]
    assert main(base) == 3
    r = json.loads(target.read_bytes())
    assert r["cases"]["load"]["observation_interval_v"]["sense"] is None
    assert r["unavailable_point_observations"] == ["sense"]
    assert "point_functionals_unbounded" in r["reasons"]
    assert main([*base, "--ports-only"]) == 0
    r = json.loads(target.read_bytes())
    assert r["status"] == "ok"
    assert r["cases"]["load"]["observation_interval_v"] == {}
    assert main([*base, "--observation", "X"]) == 2


def test_component_specific_bounds_allow_exactly_zero_unrelated_circuits():
    j = json.loads((EXAMPLES / "coupon/four_wire.json").read_bytes())
    j["settings"].update(levels=1)
    r = enclose(solve(j, base_dir=EXAMPLES / "coupon"))
    _check(r)
    cal = r["cases"]["cal_only"]
    assert cal["observation_interval_v"]["B"] == [0, 0]
    assert cal["observation_sign"]["B"] is None
    assert cal["observation_interval_v"]["CAL"][0] > 0


def test_limits_budget_and_cancellation_cli(tmp_path):
    target = tmp_path / "c0.json"
    spec = tmp_path / "box.json"
    output = tmp_path / "limit.json"
    config = json.loads((EXAMPLES / "ranges/return_coupon.range").read_bytes())
    spec.write_text(json.dumps(config), encoding="utf-8")
    task = EXAMPLES / "return_coupon/return_coupon.json"
    assert main(["enclose", str(task), "-o", str(target)]) == 0
    r = json.loads(target.read_bytes())
    assert r["cases"]["analog_only"]["observation_sign"]["local"] == 1
    assert r["cases"]["power_only"]["observation_sign"]["local"] == -1
    assert r["cases"]["balanced"]["observation_sign"]["local"] is None
    args = ["limits", str(target), str(spec), "-o", str(output)]
    assert main(args) == 0
    remote, local = json.loads(output.read_bytes())["targets"]
    assert remote["budget"] == "exceeded" and local["budget"] == "within"
    assert local["worst_abs_interval_v"][1] < 10e-6
    config["targets"][1]["limit_v"] = 6e-6
    spec.write_text(json.dumps(config), encoding="utf-8")
    assert main(args) == 3
    assert json.loads(output.read_bytes())["targets"][1]["budget"] == "undecided"


@pytest.mark.parametrize("n", [1, 2, 6, 13])
def test_corner_or_separable_envelopes_cover_sampled_gram_perturbations(n):
    rng = np.random.default_rng(111 + n)
    c = rng.normal(size=n)
    x = rng.normal(size=(n, n))
    d = x.T @ x * 0.01
    intervals = np.column_stack([rng.uniform(-2, 0.1, n), rng.uniform(0.2, 3, n)])
    r, witness = _column_extrema(c, d, intervals)
    minval, maxval = r["worst_abs_interval_v"]
    assert r["method"] == ("separable_upper_bound" if n > 12 else "corners")
    assert np.all(witness >= intervals[:, 0]) and np.all(witness <= intervals[:, 1])
    noise = rng.normal(size=(100, n))
    h = c + (noise / np.linalg.norm(noise, axis=1)[:, None]) @ x * 0.1
    lows, highs = intervals.T
    low = np.minimum(h * lows, h * highs).sum(axis=1)
    high = np.maximum(h * lows, h * highs).sum(axis=1)
    worst = np.maximum(np.abs(low), np.abs(high))
    assert minval <= worst.min() and worst.max() <= maxval


def test_bounds_budget_tampering_or_unavailable_observation():
    r = enclose_file(EXAMPLES / "strip.json", observations=[])
    spec = {
        "format": "pcbphys.dc.range/1",
        "currents_a": {"drive": [-1, 1]},
        "targets": [{"kind": "observation", "id": "sense"}],
    }
    with pytest.raises(ValueError, match="No enclosed functional"):
        enclosed_ranges(r, spec)
    r["upper_ohm"][0][0] *= 1.001
    with pytest.raises(ValueError, match="digest"):
        enclosed_ranges(r, spec)
    with pytest.raises(ValueError, match="successful enclosure"):
        enclosed_ranges(enclose(solve_file(EXAMPLES / "strip.json")), spec)
