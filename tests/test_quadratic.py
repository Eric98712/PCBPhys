"""Adaptive P2/BDM1 checks, including analytic sources, nested energies and held signs."""

import json
from copy import deepcopy
from itertools import product
from pathlib import Path

import numpy as np
import pytest
from benchmarks import analog
from benchmarks import pad_reference as pads

from pcbphys._quadratic import _budget, edges, initial, refine
from pcbphys.cli import main
from pcbphys.contract import digest
from pcbphys.enclosure import _aligned, _columns, enclose, enclose_file
from pcbphys.evaluate import solve
from pcbphys.limits import EnclosedNetwork, _column_extrema, enclosed_ranges

EX = Path(__file__).parents[1] / "examples"
MODES = ("edge_ideal", "area_ideal", "edge_uniform", "area_uniform")


def _rectangle(x0, x1):
    return {"layer": "Cu", "net": "N", "outline_mm": [[x0, 0], [x1, 0], [x1, 3], [x0, 3]]}


def _strip(left="area_ideal", right="area_ideal"):
    def end(name, mode, x):
        loc, law = mode.split("_")
        if loc == "edge":
            return {"id": name, "mode": law, "layer": "Cu", "net": "N", "edge_mm": [[x, 0], [x, 3]]}
        return {"id": name, "mode": law, **_rectangle(0 if x == 0 else 5, 1 if x == 0 else 6)}

    return {
        "name": "Full width contacts and partly overlapping nonloading probes",
        "format": "pcbphys.dc/1",
        "layers": [{"id": "Cu", "z_mm": 0, "thickness_um": 35}],
        "material": {"rho20_ohm_m": pads.RHO},
        "copper": [_rectangle(0, 6)],
        "contacts": [end("l", left, 0), end("r", right, 6)],
        "ports": [{"id": "drive", "positive": "l", "negative": "r"}],
        "probes": [{"id": "p", **_rectangle(0.2, 2.2)}, {"id": "q", **_rectangle(4, 5.4)}],
        "observations": [{"id": "sense", "positive": "q", "negative": "p"}],
        "cases": [{"id": "test", "currents_a": {"drive": 1}}],
        "settings": {"max_edge_mm": 0.62, "levels": 2, "relative_tolerance": 0.1},
    }


def _exact_strip(left, right):
    # In active copper the two integrated loads determine the 1-D current.
    # Skip ideal interiors. Use exact degree-2 integration between breakpoints.
    x = np.array([0, 0.2, 1, 2.2, 4, 5, 5.4, 6])
    if left == "area_ideal":
        x = x[x >= 1]
    if right == "area_ideal":
        x = x[x <= 5]
    wire = np.ones_like(x)
    if left == "area_uniform":
        wire = np.minimum(wire, x)
    if right == "area_uniform":
        wire = np.minimum(wire, 6 - x)
    probe = np.clip((x - 4) / 1.4, 0, 1) - np.clip((x - 0.2) / 2, 0, 1)
    data = np.array([wire, probe])
    l, r = data[:, :-1], data[:, 1:]
    return pads.SHEET_OHM / 18 * (((2 * l + r) * np.diff(x)) @ l.T + ((l + 2 * r) * np.diff(x)) @ r.T)


@pytest.mark.parametrize("left,right", list(product(MODES, repeat=2)))
def test_full_width_mixed_terminations(left, right):
    report = enclose(solve(_strip(left, right)), adaptive_steps=3)
    assert report["method"] == "p2_hybrid_bdm1"
    exact = _exact_strip(left, right)
    low, high = (np.asarray(report[k]) for k in ("lower_ohm", "upper_ohm"))
    assert np.linalg.eigvalsh(exact - low)[0] >= -5e-15
    assert np.linalg.eigvalsh(high - exact)[0] >= -5e-15
    assert np.linalg.norm(high - low) < 1e-11
    assert report["cases"]["test"]["observation_sign"]["sense"] == -1
    assert report["checks"]["completed_steps"] == 0


def test_wholly_shorted_probe_pair_is_a_zero_functional():
    job = _strip()
    job["probes"] = [{"id": "p", **_rectangle(0.12, 0.33)}, {"id": "q", **_rectangle(0.38, 0.91)}]
    r = enclose(solve(job), adaptive_steps=2)
    assert r["lower_ohm"][1] == [0.0, 0.0]
    assert r["upper_ohm"][1][0] == 0 and r["upper_ohm"][1][1] >= 0
    assert r["cases"]["test"]["observation_sign"]["sense"] is None


def test_offcenter_four_by_four_gram_and_nesting():
    a = solve(pads.task())
    ref_lo, ref_hi = pads.reference(768)
    prev = None
    for steps in (0, 1, 3):
        r = enclose(a, adaptive_steps=steps)
        lo, hi = [np.asarray(r[k]) for k in ("lower_ohm", "upper_ohm")]
        assert np.linalg.eigvalsh(ref_lo - lo)[0] >= -2e-14
        assert np.linalg.eigvalsh(hi - ref_hi)[0] >= -2e-14
        assert len(r["checks"]["refinement"]) == steps + 1
        if prev:
            assert min(np.linalg.eigvalsh(lo - prev[0])) > 0
            assert min(np.linalg.eigvalsh(prev[1] - hi)) > 0
        prev = lo, hi


def test_partial_edge_injection_against_cosine_series():
    z, h = analog.reference()
    currents = analog.drives(h)
    a = solve(analog.task(0.8, 2, currents))
    r = enclose(a, observations=["pads"], adaptive_steps=3)
    lo, hi = [np.asarray(r[k]) for k in ("lower_ohm", "upper_ohm")]
    assert np.linalg.eigvalsh(z - lo[:2, :2])[0] > 0
    assert np.linalg.eigvalsh(hi[:2, :2] - z)[0] > 0
    for name, current in currents.items():
        low, high = r["cases"][name]["observation_interval_v"]["pads"]
        assert low <= h[list(analog.SENSE).index("pads")] @ current <= high
    assert r["cases"]["null"]["observation_sign"]["pads"] is None
    # The selected observation cannot override a failed primary mesh screen.
    if a.report["status"] == "abstain":
        assert r["status"] == "abstain" and "base_report_abstained" in r["reasons"]


def test_mixed_refinement_does_not_change_contacts_or_lose_edges():
    job = _strip("edge_uniform", "edge_ideal")
    job["copper"][0]["holes_mm"] = [[[2.6, 0.8], [3.4, 0.8], [3.4, 2.2], [2.6, 2.2]]]
    a = solve(job)
    _, drives, _, _, names = _columns(a.board.job, None)
    board, d = _aligned(a, names, 0, coarse=True)
    grid = initial(board, d, drives)
    for k in range(4):
        pairs, ix = edges(grid.t, len(grid.x))
        counts = np.bincount(ix.ravel())
        assert counts.min() == 1 and counts.max() == 2
        assert len(grid.x) - len(pairs) + len(grid.t) == 0
        lengths = np.linalg.norm(grid.x[pairs[:, 0]] - grid.x[pairs[:, 1]], axis=1)
        assert lengths[counts == 1].sum() == pytest.approx(18 + 2 * (0.8 + 1.4))
        a, b = grid.lines.T
        weights = np.linalg.norm(grid.x[a] - grid.x[b], axis=1)
        assert weights.sum() == pytest.approx(6)
        np.testing.assert_allclose(weights @ grid.line_density, [1, 0], atol=1e-13)
        scores = np.random.default_rng(k).random(len(grid.t))
        grid = refine(grid, scores, pairs, ix, theta=0.3)


@pytest.fixture(scope="module")
def c0():
    return enclose_file(EX / "return_coupon/return_coupon.json", adaptive_steps=8)


def test_c0_continuous_box_accuracy_and_budget(c0):
    spec = json.loads((EX / "ranges/return_coupon.range").read_bytes())
    spec["targets"][1]["limit_v"] = 6e-6
    r = enclosed_ranges(c0, spec)
    assert r["status"] == "ok"
    assert [v["budget"] for v in r["targets"]] == ["exceeded", "exceeded"]
    assert all(v["width_check"]["status"] == "within" for v in r["targets"])
    t = r["targets"][1]
    assert t["lower_bound_witness_a"] == {"power": 0.1, "analog": -0.02}
    lo, hi = t["worst_abs_interval_v"]
    assert 6e-6 < lo < 6.315e-6 and 6.306e-6 < hi < 6.4e-6
    assert c0["checks"]["active_triangles"] < 30_000
    m = EnclosedNetwork.from_report(c0)
    currents = np.random.default_rng(2026).uniform([0.05, -0.02], [0.1, 0.02], (10000, 2))
    b = m.batch(currents)
    assert b.voltage_width_within_tolerance[:, 2:].all()
    assert (b.voltage_sign[:, 2] == 1).all() and (b.voltage_sign[:, 3] == -1).all()
    for i, entry in enumerate(r["targets"]):
        check = entry["width_check"]
        bounds = b.voltage_interval_v[:, i + 2]
        assert np.max(bounds[:, 1] - bounds[:, 0]) <= check["max_width_upper_v"] + 1e-17
        assert check["max_width_upper_v"] <= check["min_tolerance_lower_v"]
    assert c0["cases"]["balanced"]["observation_sign"]["local"] is None


def test_recomputed_digest_does_not_hide_invalid_checks(c0):
    for fault in (
        "max_cell_divergence_error_a",
        "max_hybrid_residual_a",
        "completed_steps",
        "max_primal_residual_a",
    ):
        r = deepcopy(c0)
        if fault == "completed_steps":
            r["checks"][fault] = 99
        else:
            r["checks"]["refinement"][1][fault] = 0.01
        r["enclosure_sha256"] = digest({k: v for k, v in r.items() if k != "enclosure_sha256"})
        with pytest.raises(ValueError):
            EnclosedNetwork.from_report(r)


@pytest.mark.parametrize("bad", [-1, 13, True, 0.5])
def test_requires_integer_step_count(bad):
    with pytest.raises(ValueError, match="adaptive_steps"):
        enclose(solve(_strip()), adaptive_steps=bad)


def test_limits_on_geometry_and_resources():
    with pytest.raises(ValueError, match="adaptive_steps"):
        enclose(solve(_strip()), adaptive_steps=1, extra_levels=1)
    for path in ("via_pair.json", "bridge.json"):
        with pytest.raises(ValueError, match="Adaptive solve"):
            enclose_file(EX / path, adaptive_steps=1)
    j = _strip()
    j["contacts"][0].update(mode="interface", contact_ohm_mm2=1e-5)
    with pytest.raises(ValueError, match="Adaptive solve"):
        enclose(solve(j), adaptive_steps=1)
    for args in ((120000, 1), (50, 65), (32000, 30)):
        with pytest.raises(ValueError, match="budget"):
            _budget(*args)


def test_cli_round_trip_and_point_abstention(tmp_path):
    src = str(EX / "strip.json")
    target = tmp_path / "strip.out"
    args = ["enclose", src, "--adaptive-steps", "2", "-o", str(target)]
    assert main(args) == 3
    assert json.loads(target.read_bytes())["unavailable_point_observations"]
    assert main([*args, "--ports-only"]) == 0
    m = EnclosedNetwork.from_report(json.loads(target.read_bytes()))
    v = m.batch([[1]])
    assert v.power_interval_w[0, 0] <= pads.SHEET_OHM * 20 / 6 <= v.power_interval_w[0, 1]
    with pytest.raises(SystemExit, match="2"):
        main([*args, "--extra-levels", "1"])


def test_range_width_counterexample_and_conservative_undetermined():
    # Endpoints have large relative tolerance, but the transfer crosses
    # zero inside. A corner-only ratio check would incorrectly certify it.
    c = np.array([1.0, -1.0])
    d = np.diag([1e-5, 0.0])
    row, _ = _column_extrema(c, d, np.array([[1.0, 1.0], [0.0, 2.0]]), tolerances=(0.0, 0.01))
    assert row["width_check"]["status"] == "undetermined"
    row, _ = _column_extrema(c, d, np.array([[1.0, 1.0], [0.0, 1.0]]), tolerances=(0.0, 0.01))
    check = row["width_check"]
    assert check["status"] == "counterexample" and check["counterexample_a"] == [1, 1]
    c = np.arange(1.0, 16.0)
    d = np.diag(np.full(15, 1e-6))
    row, _ = _column_extrema(c, d, np.array([[1.0, 2.0]] * 15), tolerances=(0.0, 0.01))
    assert row["method"] == "separable_upper_bound"
    assert row["width_check"]["status"] == "within"


def test_optional_freeze_selects_paired_interval_and_refuses_mixed_hashes(tmp_path):
    from pcbphys.blind import freeze

    a = solve(_strip())
    r = enclose(a, adaptive_steps=0)
    args = {
        "port": "drive",
        "observation": "sense",
        "board_family": "synthetic",
        "batch_id": "demo",
        "specimen_id": "demo",
        "variant": "test",
        "task_id": "test",
        "role": "dry_run",
    }
    dest = tmp_path / "good"
    freeze(a.report, dest, enclosure=r, **args)
    f = json.loads((dest / "prediction.json").read_bytes())
    assert f["transfer_ohm"] == sum(f["model_interval_ohm"]) / 2
    assert f["original_h_ohm"] == a.report["h_ohm"][0][0]
    assert f["method"] == "p2_hybrid_bdm1" and f["enclosure_sha256"] == r["enclosure_sha256"]
    other = solve(_strip("edge_ideal", "edge_ideal"))
    with pytest.raises(ValueError, match="not paired"):
        freeze(other.report, tmp_path / "bad", enclosure=r, **args)
    with pytest.raises(ValueError, match="omits"):
        freeze(a.report, tmp_path / "missing", enclosure=enclose(a, observations=[]), **args)
    assert not (tmp_path / "bad").exists() and not (tmp_path / "missing").exists()


def test_adaptive_reuses_problem_description_only():
    a = solve(_strip())
    baseline = enclose(a, adaptive_steps=1)
    a.solution.domain.sheet_s *= 1.5
    assert enclose(a, adaptive_steps=1) == baseline
    a.board.job.temperature_c = 10.0
    with pytest.raises(ValueError):
        enclose(a, adaptive_steps=1)
