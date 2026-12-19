"""Independent LP checks, adversarial cancellations and signed current boxes."""

from __future__ import annotations

import json
from copy import deepcopy
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import linprog

from pcbphys.cli import main
from pcbphys.contract import digest
from pcbphys.evaluate import solve_file
from pcbphys.ranges import RangeSpec, _max_excess, evaluate_ranges

EXAMPLE = Path(__file__).resolve().parents[1] / "examples"


def _spec(name="shared_return"):
    return json.loads((EXAMPLE / "ranges" / f"{name}.range").read_bytes())


@pytest.fixture(scope="module")
def shared():
    return solve_file(EXAMPLE / "shared_return.json").report


@pytest.fixture(scope="module")
def kelvin():
    return solve_file(EXAMPLE / "kelvin.json").report


def _lp(h, d, box, a, r):
    # LP variables are x_i, |x_i| epigraphs and |h x| epigraph.
    # Maximize both signs of d x - a sum |x_i| - r |h x|.
    n = len(h)
    mat = np.zeros((2 * n + 2, 2 * n + 1))
    mat[:n, :n] = np.eye(n)
    mat[n : 2 * n, :n] = -np.eye(n)
    mat[:n, n:-1] = mat[n : 2 * n, n:-1] = -np.eye(n)
    mat[-2, :n] = h
    mat[-1, :n] = -h
    mat[-2:, -1] = -1
    maxima = []
    for s in (1, -1):
        costs = np.r_[-s * d, np.full(n, a), r]
        fit = linprog(
            costs,
            A_ub=mat,
            b_ub=np.zeros(len(mat)),
            bounds=[*box, *[(0, None)] * (n + 1)],
            method="highs",
        )
        assert fit.success, fit.message
        maxima.append(-fit.fun)
    return max(maxima)


def _dual(h, d, box, a, r):
    return _max_excess(
        [Q(float(x)) for x in h],
        [Q(float(x)) for x in d],
        [(Q(float(x)), Q(float(y))) for x, y in box],
        Q(float(a)),
        Q(float(r)),
    )


@pytest.mark.parametrize("seed", [4, 209, 4501])
def test_exact_dual_against_independent_random_linear_program(seed):
    rng = np.random.default_rng(seed)
    for k in range(30):
        n = int(rng.integers(1, 9))
        h = rng.standard_normal(n)
        d = rng.standard_normal(n)
        box = np.sort(rng.uniform(-3, 3, (n, 2)), axis=-1)
        if k % 3 == 0:
            box[0] = [-1, 1]
            h[-1] = 0
        if k % 5 == 0:
            box[-1, 1] = box[-1, 0]
        if k % 7 == 0:
            box[0] = [0, 0]
        a = rng.uniform(0, 1) if k % 2 else 0
        r = rng.uniform(0, 1) if k % 4 else 0
        optimum, witness = _dual(h, d, box, a, r)
        x = np.array(witness, dtype=float)
        assert np.all(x >= box[:, 0]) and np.all(x <= box[:, 1])
        assert float(optimum) == pytest.approx(_lp(h, d, box, a, r), abs=2e-10)
        actual = abs(d @ x) - a * np.sum(abs(x)) - r * abs(h @ x)
        assert actual == pytest.approx(float(optimum), abs=2e-10)


def test_exact_tie_ulp_and_degenerate_cases():
    # These differ by much less than a generic optimizer's absolute tolerance.
    for sign in (-1, 1):
        delta = sign * 1e-15
        excess, _ = _dual([0], [delta], [[1, 1]], abs(delta), 1)
        assert excess == 0
        near, _ = _dual([0], [np.nextafter(delta, sign * np.inf)], [[1, 1]], abs(delta), 1)
        assert near > 0
    # Equal breakpoints, zero row, fixed current and both signed orientations.
    for h, d in [([1, 1, -1], [1, 1, -1]), ([0, 0, 0], [0, 0, 0]), ([1, -1, 0], [1, 1, 0])]:
        for box in [[[-1, 1], [-1, 1], [-1, 1]], [[0, 0], [1, 1], [-1, 0]]]:
            opt, _ = _dual(h, d, box, 0.5, 0.5)
            assert float(opt) == pytest.approx(_lp(np.array(h), np.array(d), box, 0.5, 0.5))


def test_linear_extrema_match_all_corners_and_attaining_currents(shared):
    spec = _spec()
    results = evaluate_ranges(shared, spec)
    assert results["status"] == "ok"
    assert results["result_sha256"] == shared["result_sha256"]
    assert results == evaluate_ranges(shared, RangeSpec.model_validate(spec))
    assert [row["budget"] for row in results["targets"]] == ["exceeded", "within"]
    ports = [p["id"] for p in shared["ports"]]
    corners = np.array(list(product(*(spec["currents_a"][p] for p in ports))))
    for i, row in enumerate(results["targets"]):
        h = np.array(shared["h_ohm"][i])
        d = np.array(shared["mesh_delta"]["h_ohm"][i])
        assert row["max_v"] == pytest.approx((corners @ h).max())
        assert row["min_v"] == pytest.approx((corners @ h).min())
        assert row["coarse_worst_abs_v"] == pytest.approx(abs(corners @ (h - d)).max())
        assert row["max_mesh_change_v"] == pytest.approx(abs(corners @ d).max())
        for end in ("min", "max"):
            assert h @ [row[end + "_currents_a"][p] for p in ports] == pytest.approx(row[end + "_v"])
        assert row["max_mesh_excess_v"] <= 0
        assert row["mesh_passed"] is True


def test_interior_cancellation_abstains_when_all_corners_pass(shared):
    spec = _spec()
    spec["targets"] = spec["targets"][:1]
    spec["currents_a"] = {"analog": [-2, 0], "power": [2, 2]}
    h = np.array(shared["h_ohm"][0])
    delta = np.array(shared["mesh_delta"]["h_ohm"][0])

    def excess(x):
        return abs(delta @ x) - 1e-7 * sum(abs(np.array(x))) - 0.01 * abs(h @ x)

    assert max(excess([2, -2]), excess([2, 0])) < 0
    result = evaluate_ranges(shared, spec)
    assert result["status"] == "abstain" and result["reasons"]
    target = result["targets"][0]
    assert not target["mesh_passed"]
    assert target["max_mesh_excess_v"] > 0
    witness = target["mesh_witness_a"]
    assert witness["power"] == 2 and -2 < witness["analog"] < 0
    assert abs(h @ [2, witness["analog"]]) < 1e-16
    assert excess([2, witness["analog"]]) == pytest.approx(target["max_mesh_excess_v"])


def test_budget_threshold_is_independent_of_mesh_stability(shared):
    spec = _spec()
    spec["targets"][0]["limit_v"] = 0.002528
    result = evaluate_ranges(shared, spec)
    assert result["targets"][0]["budget"] == "disagreement"
    assert result["status"] == "ok"
    spec["currents_a"] = {"analog": [0, 0], "power": [0, 0]}
    spec["targets"][0]["limit_v"] = 0
    target = evaluate_ranges(shared, spec)["targets"][0]
    assert target["min_v"] == target["max_v"] == 0
    assert target["budget"] == "within"


def test_kelvin_linear_voltage_not_ratio(kelvin):
    spec = _spec("kelvin")
    result = evaluate_ranges(kelvin, spec)
    assert result["status"] == "ok"
    v, near, far = result["targets"]
    assert v["budget"] is None
    assert near["min_v"] == pytest.approx(-near["max_v"])
    assert near["worst_abs_v"] == pytest.approx(kelvin["cases"][0]["kelvin"]["near"]["error_v"])
    assert far["max_v"] == pytest.approx(10 * near["max_v"])
    assert (near["budget"], far["budget"]) == ("within", "exceeded")
    spec["currents_a"] = {"drive": [-3, -1]}
    negative = evaluate_ranges(kelvin, spec)["targets"][1]
    assert negative["max_v"] < 0 and negative["worst_abs_v"] == -negative["min_v"]


@pytest.mark.parametrize(
    "interval", [[3, 1], [2], [0, 1, 2], [True, 1], ["0", 1], [0, float("inf")], [float("nan"), 0]]
)
def test_range_intervals_are_strict(interval):
    spec = _spec()
    spec["currents_a"]["power"] = interval
    with pytest.raises(ValueError):
        RangeSpec.model_validate(spec)


@pytest.mark.parametrize(
    "issue", ["missing", "extra", "duplicate", "kind", "id", "negative", "unreferenced", "unknown_key"]
)
def test_bad_requests(shared, issue):
    spec = _spec()
    if issue == "missing":
        spec["currents_a"].pop("analog")
    if issue == "extra":
        spec["currents_a"]["extra"] = [0, 0]
    if issue == "duplicate":
        spec["targets"].append(spec["targets"][0])
    if issue == "kind":
        spec["targets"][0]["kind"] = "power"
    if issue == "id":
        spec["targets"][0]["id"] = "missing"
    if issue == "negative":
        spec["targets"][0]["limit_v"] = -1
    if issue == "unreferenced":
        spec["targets"][0]["kind"] = "kelvin_error"
    if issue == "unknown_key":
        spec["unbudgeted"] = True
    with pytest.raises(ValueError):
        evaluate_ranges(shared, spec)


def test_no_reuse_of_abstained_or_edited_report(kelvin):
    source = deepcopy(kelvin)
    source["status"] = "abstain"
    with pytest.raises(ValueError):
        evaluate_ranges(source, _spec("kelvin"))
    source["status"] = "ok"
    source["mesh_delta"].pop("kelvin_error_ohm_per_drive")
    with pytest.raises(ValueError, match="result_sha256"):
        evaluate_ranges(source, _spec("kelvin"))
    del source["result_sha256"]
    source["result_sha256"] = digest(source)
    with pytest.raises(ValueError, match="Kelvin transfer"):
        evaluate_ranges(source, _spec("kelvin"))


def test_cli_schema_stable_and_abstained_rows(tmp_path, shared, capsys):
    assert main(["schema", "--range"]) == 0
    assert json.loads(capsys.readouterr().out) == RangeSpec.model_json_schema()
    report, current_box = tmp_path / "report.json", tmp_path / "box.range"
    report.write_text(json.dumps(shared), encoding="utf-8")
    spec = _spec()
    args = ["ranges", str(report), str(current_box)]
    current_box.write_text(json.dumps(spec), encoding="utf-8")
    assert main(args) == 0
    assert json.loads(capsys.readouterr().out) == evaluate_ranges(shared, spec)
    spec["currents_a"] = {"power": [2, 2], "analog": [-2, 0]}
    current_box.write_text(json.dumps(spec), encoding="utf-8")
    assert main(args) == 3
    assert json.loads(capsys.readouterr().out)["status"] == "abstain"
    current_box.write_text('{"name":"a","name":"b"}', encoding="utf-8")
    assert main(args) == 2
    assert json.loads(capsys.readouterr().err)["status"] == "invalid"
