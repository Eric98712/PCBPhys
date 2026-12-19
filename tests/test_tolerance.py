"""Independent circuit checks for fast parameter changes and continuous extrema."""

import json
from copy import deepcopy
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from pcbphys.cli import main
from pcbphys.contract import digest
from pcbphys.enclosure import enclose
from pcbphys.evaluate import solve
from pcbphys.limits import enclosed_ranges
from pcbphys.tolerance import ResistorSpec, _update, prepare_resistors, resistor_limits

EX = Path(__file__).resolve().parents[1] / "examples"
TASK = EX / "bridge.json"
RANGE = EX / "ranges/bridge.resistance"


def _inputs():
    return json.loads(TASK.read_bytes()), json.loads(RANGE.read_bytes())


@pytest.fixture(scope="module")
def basis():
    return prepare_resistors(*_inputs())


def _analytic(ra, rb, i):
    sheet = 1.724e-8 / 35e-6
    copper = 5 * sheet
    fixed = 0.001
    den = ra + rb + 2 * (copper + fixed)
    ia = i * (rb + copper + fixed) / den
    ib = i - ia
    return (ia - ib) * (fixed + copper / 2), ia * (ra - fixed)


def test_bridge_crossed_corners_defeat_diagonal_only(basis):
    task, spec = _inputs()
    before = deepcopy(task)
    assert prepare_resistors(task, spec) == basis
    assert before == task
    assert basis["original_input_sha256"] == solve(task).report["provenance"]["input_sha256"]
    r = resistor_limits(basis, spec)
    assert r["corner_count"] == 4 and r["status"] == "ok"
    assert [t["budget"] for t in r["targets"]] == ["exceeded", "within"]
    for corner in r["corners"]:
        ra, rb = corner["resistance_ohm"].values()
        expected = _analytic(ra, rb, 2.0)
        for t, v in zip(corner["targets"], expected):
            lo, hi = t["worst_abs_interval_v"]
            assert lo <= abs(v) + 2e-15 and hi >= abs(v) - 2e-15
            assert hi - lo < 3e-9
        if ra == rb:
            assert corner["targets"][0]["worst_abs_interval_v"][1] < 2e-9
        else:
            assert corner["targets"][0]["worst_abs_interval_v"][0] > 99.99e-6
    assert r["evaluation_sha256"] == digest({k: v for k, v in r.items() if k != "evaluation_sha256"})


def test_default_temperature_gets_same_canonical_hash_from_dict_job_or_file(basis):
    from pcbphys.schema import load_job
    from pcbphys.tolerance import prepare_resistor_file

    raw, spec = _inputs()
    assert "temperature_c" not in raw
    named = load_job(TASK)
    raw["temperature_c"] = 20.0
    assert digest(named.model_dump()) == basis["original_input_sha256"]
    assert prepare_resistor_file(TASK, spec) == prepare_resistors(raw, spec) == basis


@pytest.mark.parametrize("seed", [0, 42, 93])
def test_matrix_energy_order_for_rank_deficient_ports(seed):
    rng = np.random.default_rng(seed)
    # A grounded resistor network, with 9 generalized drives on 6 nodes.
    b = rng.normal(size=(6, 9))
    b[:, 2] = b[:, 3] - b[:, 1]
    x = rng.normal(size=(6, 6))
    a = x.T @ x + np.eye(6)
    gram = b.T @ np.linalg.solve(a, b)
    indices = np.array([2, 4, 6, 7])
    added = np.exp(rng.uniform(-4, 4, size=len(indices)))
    direct = b.T @ np.linalg.solve(a + (b[:, indices] * added) @ b[:, indices].T, b)
    actual = _update(gram, indices, added)
    np.testing.assert_allclose(actual, direct, rtol=1e-10, atol=1e-12)
    lower = _update(0.95 * gram, indices, added)
    upper = _update(1.03 * gram + np.eye(9) * 0.01, indices, added)
    assert np.linalg.eigvalsh(direct - lower).min() > -1e-12
    assert np.linalg.eigvalsh(upper - direct).min() > -1e-12


def test_supplied_delta_changes_are_parallel_additions():
    a = np.array([[3.0, -1.0], [-1.0, 2.0]])
    b = np.array([[1.0, 0.0, 1.0], [0.0, 1.0, -1.0]])
    g = b.T @ np.linalg.solve(a, b)
    assert _update(g, np.array([0]), np.zeros(1)) is g
    for delta in (1.0, 1e2, 1e5):
        actual = _update(g, np.array([2]), np.array([delta]))
        exact = b.T @ np.linalg.solve(a + np.outer(b[:, 2], b[:, 2]) * delta, b)
        np.testing.assert_allclose(exact, actual, atol=1e-10)


def test_dense_resistor_and_load_grid_inside_worst_estimate(basis):
    _, spec = _inputs()
    spec["operating"]["currents_a"]["drive"] = [-2.5, 1.5]
    spec["resistance_ohm"] = {"RA": [0.00093, 0.0011], "RB": [0.00089, 0.001]}
    r = resistor_limits(basis, spec)
    grid = [np.linspace(*span, 31) for span in spec["resistance_ohm"].values()]
    grid.append(np.linspace(-2.5, 1.5, 17))
    observed = np.array(_analytic(*np.meshgrid(*grid))).reshape(2, -1)
    for values, row in zip(observed, r["targets"]):
        m, M = row["worst_abs_interval_v"]
        assert m <= np.abs(values).max() <= M
        l, h = row["signed_outer_interval_v"]
        assert l <= values.min() and values.max() <= h


def test_interval_matches_fresh_solve_with_unequal_currents_and_kelvin(basis):
    source, spec = _inputs()
    spec["operating"]["currents_a"]["drive"] = [-0.7, 1.8]
    for a, b in product([0.0009, 0.00103], [0.00094, 0.0011]):
        for r, x in zip(source["resistors"][:2], [a, b]):
            spec["resistance_ohm"][r["id"]] = [x, x]
            r["resistance_ohm"] = x
        reduced = resistor_limits(basis, spec)
        fresh = enclosed_ranges(enclose(solve(source)), spec["operating"])
        assert reduced["corner_count"] == 1
        for p, q in zip(reduced["targets"], fresh["targets"]):
            assert p["budget"] == q["budget"]
            np.testing.assert_allclose(
                p["signed_outer_interval_v"], q["signed_outer_interval_v"], atol=1e-10
            )


def test_parallel_endpoints_tracking_reference_and_multiple_currents():
    task, spec = _inputs()
    task["resistors"].append({"id": "SH", "positive": "P", "negative": "A+", "resistance_ohm": 0.006})
    task["ports"].append({"id": "other", "positive": "A+", "negative": "B-"})
    task["observations"][1]["kelvin"].pop("reference_ohm")
    spec["resistance_ohm"]["SH"] = [0.003, 0.009]
    spec["operating"]["currents_a"]["other"] = [-0.3, 0.5]
    spec["operating"]["targets"].append({"kind": "observation", "id": "arm_a"})
    model = prepare_resistors(task, spec)
    r = resistor_limits(model, spec)
    assert r["corner_count"] == 8
    for row in r["corners"]:
        assert row["targets"][1]["worst_abs_interval_v"][1] < 1e-12
        for element in task["resistors"]:
            name = element["id"]
            if name in row["resistance_ohm"]:
                element["resistance_ohm"] = row["resistance_ohm"][name]
        actual = solve(task).network
        n = actual.batch(list(product([0, 2], [-0.3, 0.5])))
        high = np.abs(n.observation_v).max(axis=0)
        for k, value in zip((0, 2), high):
            l, h = row["targets"][k]["worst_abs_interval_v"]
            assert l <= value + 1e-14 and value <= h + 1e-14


@pytest.mark.parametrize(
    "bad", [[0, 0.1], [-0.1, 0.1], [2.0, 1.0], [0.1, np.inf], [np.nan, 0.1], [True, 2.0], ["0.1", 0.2]]
)
def test_invalid_resistance_intervals(bad):
    _, spec = _inputs()
    spec["resistance_ohm"]["RA"] = bad
    with pytest.raises(ValueError):
        ResistorSpec.model_validate(spec)


def test_ambiguous_resistance_budget(basis):
    _, spec = _inputs()
    spec["operating"]["targets"][0]["limit_v"] = 100e-6
    r = resistor_limits(basis, spec)
    assert r["status"] == "abstain" and r["targets"][0]["budget"] == "undecided"


def test_no_silent_change_of_reference_or_columns(basis):
    _, spec = _inputs()
    other = deepcopy(basis)
    other["ports"] = ["bad"]
    with pytest.raises(ValueError, match="digest"):
        resistor_limits(other, spec)
    other = deepcopy(basis)
    other["virtual_ports"]["RA"] = other["virtual_ports"]["RB"]
    other["basis_sha256"] = digest({k: v for k, v in other.items() if k != "basis_sha256"})
    with pytest.raises(ValueError, match="port order"):
        resistor_limits(other, spec)
    spec["resistance_ohm"]["RA"][1] = 0.00111
    with pytest.raises(ValueError, match="maximum"):
        resistor_limits(basis, spec)
    spec["resistance_ohm"].pop("RA")
    with pytest.raises(ValueError, match="resistors"):
        resistor_limits(basis, spec)


def test_cli_valid_invalid_abstention(tmp_path):
    x, y, z = (tmp_path / name for name in ("basis", "limits", "spec"))
    assert main(["resistor-basis", str(TASK), str(RANGE), "-o", str(x)]) == 0
    assert main(["resistor-limits", str(x), str(RANGE), "-o", str(y)]) == 0
    assert json.loads(y.read_bytes())["targets"][0]["budget"] == "exceeded"
    assert main(["resistor-limits", str(x), str(RANGE), "-o", str(x)]) == 2
    task, spec = _inputs()
    spec["operating"]["targets"][0]["limit_v"] = 100e-6
    z.write_text(json.dumps(spec), encoding="utf-8")
    assert main(["resistor-limits", str(x), str(z), "-o", str(y)]) == 3
    assert json.loads(y.read_bytes())["status"] == "abstain"
    task["settings"]["levels"] = 1
    model = prepare_resistors(task, spec)
    assert model["status"] == "abstain"
    with pytest.raises(ValueError, match="successful"):
        resistor_limits(model, spec)
    spec["resistance_ohm"]["X"] = [0.001, 0.002]
    with pytest.raises(ValueError, match="lumped"):
        prepare_resistors(task, spec)


def test_single_bridge_resistor_between_otherwise_disconnected_islands():
    task = json.loads((EX / "kelvin.json").read_bytes())
    task["resistors"] = task["resistors"][:1]
    task["observations"][0]["kelvin"]["reference_ohm"] = 0.001
    spec = {
        "format": "pcbphys.dc.resistor-range/1",
        "source": "ideal shunt illustration",
        "resistance_ohm": {"SHUNT": [0.0001, 0.0011]},
        "operating": {
            "format": "pcbphys.dc.range/1",
            "currents_a": {"drive": [-0.75, 1.5]},
            "targets": [
                {"kind": "observation", "id": "terminal"},
                {"kind": "kelvin_error", "id": "terminal"},
            ],
        },
    }
    model = prepare_resistors(task, spec)
    r = resistor_limits(model, spec)
    for t, expected in zip(r["targets"], [1.5 * 0.0011, 1.5 * 0.0009]):
        lo, hi = t["worst_abs_interval_v"]
        assert lo <= expected <= hi and hi - lo < 5e-11
