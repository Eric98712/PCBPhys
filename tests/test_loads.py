"""Unknown passive terminations, independently solved boundary conditions and gates."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from jsonschema import Draft202012Validator

from pcbphys.contract import digest
from pcbphys.loads import LoadCase, LoadStudy
from pcbphys.loads.__main__ import main
from pcbphys.loads.network import RC, Reduced, parallel_rc, passive_disk, reduce_ports
from pcbphys.loads.paired import compare_range
from pcbphys.loads.report import RESULT
from pcbphys.loads.schema import CapRange, Passive

EX = Path(__file__).resolve().parents[1] / "examples/coupling"


def read(name):
    return json.loads((EX / name).read_bytes())


def cfg(name="band"):
    return read(f"loads/{name}.load")


def model(key):
    return LoadStudy(read(key + ".json"), base_dir=EX)


@pytest.fixture(scope="module")
def boards():
    return {
        k: model(k)
        for k in ("contiguous", "separated", "partial-4", "partial-4-wide", "partial-4-slot", "inner-6")
    }


def check(r):
    RESULT.validate_python(r)
    Draft202012Validator(RESULT.json_schema()).validate(r)
    assert r["result_sha256"] == digest({k: v for k, v in r.items() if k != "result_sha256"})
    assert json.loads(json.dumps(r, allow_nan=False)) == r
    assert r["hardware_validation"] == "not_established"
    assert r["quality"]["passed"] == (r["status"] == "ok") == bool(r["metrics"])
    assert bool(r["quality"]["reasons"]) != r["quality"]["passed"]


@pytest.mark.parametrize(
    "key", ["source_ohm", "receiver", "other_victim", "far1", "max_change_v_per_v", "source", "unknown"]
)
def test_no_guessed_termination(key):
    data = cfg()
    del data[key]
    with pytest.raises(ValueError):
        LoadCase.model_validate(data)


@pytest.mark.parametrize(
    "change",
    [
        {"min_pf": 5.1},
        {"max_pf": float("nan")},
        {"min_pf": True},
        {"r_ohm": 0},
        {"r_ohm": -10},
        {"max_reflection": 0.9},
        {"kind": "active"},
    ],
)
def test_invalid_or_mixed_constraints(change):
    data = cfg()
    data["unknown"].update(change)
    with pytest.raises(ValueError):
        LoadCase.model_validate(data)


@pytest.mark.parametrize("value", [-0.1, 1.0001, float("inf"), "0.5", True])
def test_passive_means_passive(value):
    with pytest.raises(ValueError):
        Passive(kind="passive_disk", max_reflection=value)


def test_json_schema_tags_validate():
    Draft202012Validator.check_schema(RESULT.json_schema())
    schema = LoadCase.model_json_schema()
    Draft202012Validator.check_schema(schema)
    for key in ("spacing", "band", "passive"):
        Draft202012Validator(schema).validate(cfg(key))


def test_no_spectrum_no_port_answer():
    with pytest.raises(ValueError, match="reference and sweep"):
        model("intrinsic")


@pytest.mark.parametrize("radius", [0.0, 1e-18, 0.05, 0.75, 1.0])
def test_passive_disk_exact_witness_dominates_independent_phase_scan(boards, radius):
    case = cfg("passive")
    case["unknown"]["max_reflection"] = radius
    study = boards["partial-4"]
    result = study.evaluate(case)
    check(result)
    answer = result["metrics"]["worst"]
    gamma = complex(*answer["reflection_ri"])
    assert abs(gamma) == pytest.approx(radius, rel=1e-12, abs=1e-30)
    idx = np.where(study._f == answer["frequency_hz"])[0][0]
    channel = study._s[0, idx]
    actual = 0.5 * (1 + gamma) * channel[3, 0] / (1 - gamma * channel[3, 3])
    assert actual == pytest.approx(complex(*answer["transfer_ri"]), abs=1e-14)
    angles = radius * np.exp(2j * np.pi * np.arange(4096) / 4096)
    s = study._s[0, ::2]
    scan = abs(0.5 * (1 + angles) * s[:, 3, 0, None] / (1 - angles * s[:, 3, 3, None])).max()
    assert -1e-14 < answer["peak_v_per_v"] - scan < 1e-8
    assert result["metrics"]["matched_receiver"]["peak_v_per_v"] == pytest.approx(
        abs(s[:, 3, 0]).max() / 2
    )


@pytest.mark.parametrize("near", [False, True])
@pytest.mark.parametrize("rf", [None, 1000.0])
@pytest.mark.parametrize("key", ["inner-6", "contiguous"])
def test_known_boundary_through_full_4x4_system(boards, key, near, rf):
    study = boards[key]
    case = cfg()
    case.update(
        source_ohm=35.0,
        receiver="near2" if near else "far2",
        far1={"r_ohm": 68, "c_pf": 1.1},
        other_victim={"r_ohm": 70, "c_pf": 0.6},
    )
    case["unknown"].update(r_ohm=rf, min_pf=1.23, max_pf=1.23)
    out = study.evaluate(case)
    check(out)
    assert out["status"] == "ok"
    k, j = (1, 3) if near else (3, 1)
    f = study._f[::2]
    s = study._s[0, ::2]
    # Boundary equations on total V=a+b, Z I=a-b, including the source.
    y = np.zeros((len(f), 4), complex)
    y[:, 0] = 1 / 35
    y[:, j] = 1 / 70 + 2j * np.pi * f * 0.6e-12
    y[:, 2] = 1 / 68 + 2j * np.pi * f * 1.1e-12
    y[:, k] = (1 / rf if rf is not None else 0) + 2j * np.pi * f * 1.23e-12
    a = np.linalg.solve(
        np.eye(4) - s + 50 * y[:, :, None] * (np.eye(4) + s), np.array([50 / 35, 0, 0, 0])
    )
    v = ((np.eye(4) + s) @ a[..., None])[:, k, 0]
    peak = out["metrics"]["worst"]
    assert complex(*peak["transfer_ri"]) == pytest.approx(v[abs(v).argmax()], abs=1e-12)
    assert len(out["metrics"]["endpoints"]) == 1


def test_interior_load_and_nonidentical_worst_loads_do_not_rank(boards):
    a, b = boards["contiguous"], boards["separated"]
    base = a.evaluate(cfg())
    worst = base["metrics"]["worst"]
    assert 1.12 < worst["c_pf"] < 1.13
    assert worst["peak_v_per_v"] > 0.093 > max(p["peak_v_per_v"] for p in base["metrics"]["endpoints"])
    result = a.compare(b, cfg())
    check(result)
    assert result["metrics"] is None and result["quality"]["reasons"] == ["load_reversal"]
    v = result["quality"]["diagnostics"]["witnesses"]
    assert [r["direction"] for r in v] == ["higher", "lower"]
    for row in v:
        assert row["candidate"]["c_pf"] == row["baseline"]["c_pf"] == row["c_pf"]
        lo, hi = row["delta_window_v_per_v"]
        assert lo < row["delta_v_per_v"] < hi and lo * hi > 0


def test_global_direction_and_budget_exhaustion(boards):
    a, b = boards["partial-4"], boards["partial-4-wide"]
    case = cfg("spacing")
    for x, y, d in ((a, b, "lower"), (b, a, "higher")):
        result = x.compare(y, case)
        check(result)
        assert result["metrics"]["direction"] == d
        assert result["quality"]["diagnostics"]["unresolved_intervals"] == 0
        assert result["quality"]["diagnostics"]["resolved_intervals"] >= 2
        lo, hi = result["metrics"]["delta_window_v_per_v"]
        curves = [obj._assess(LoadCase.model_validate(case))[1] for obj in (x, y)]
        for c in np.linspace(0.5, 5, 101):
            v1, v2 = [curve.point(c)["peak_v_per_v"] for curve in curves]
            assert lo < v2 - v1 < hi
    r = a.compare(b, case, budget=1)
    check(r)
    assert r["quality"]["reasons"] == ["load_direction_unresolved"]
    assert a.compare(a, case)["metrics"] is None


def test_interval_subdivision_finds_crossing_missed_by_endpoints_and_middle():
    f = np.array([1, 2, 3])
    v = np.ones(3, dtype=complex)
    x = RC(f, 0.1 * v, v, v * 0, 0.0)
    y = RC(f, 0.12 * v, (1 - 3.5j) * v, 10j * v, 0.0)
    case = CapRange(kind="parallel_rc", r_ohm=None, min_pf=0, max_pf=1)
    assert all(y.point(c)["peak_v_per_v"] < 0.1 for c in (0, 0.5, 1.0))
    result, reasons, info = compare_range(x, y, case)
    assert result is None and reasons == ["load_reversal"]
    assert any(0.25 < r["c_pf"] < 0.49 for r in info["witnesses"])


@pytest.mark.parametrize("value", [0, True, 4096, 3.1])
def test_budget_is_a_positive_bounded_integer(boards, value):
    with pytest.raises(ValueError):
        boards["partial-4"].compare(boards["partial-4-wide"], cfg("spacing"), budget=value)


def test_load_claims_fail_closed(boards):
    a, b = boards["partial-4"], boards["partial-4-slot"]
    r = b.evaluate(cfg("passive"))
    check(r)
    assert r["quality"]["reasons"] == ["board_abstained", "reference_gap"]
    assert r["design"]["coordinates_mm"][0] == 125
    for other in (b, boards["inner-6"], boards["separated"]):
        result = a.compare(other, cfg())
        check(result)
        assert result["metrics"] is None
    strict = cfg()
    strict["max_change_v_per_v"] = 1e-12
    assert a.evaluate(strict)["quality"]["reasons"] == ["load_numerical_sensitivity"]
    assert a.compare(boards["partial-4-wide"], strict)["quality"]["reasons"] == [
        "baseline_load_abstained",
        "candidate_load_abstained",
    ]
    assert a.compare(a, cfg("passive"))["quality"]["reasons"] == ["passive_dominance_unresolved"]


def test_snapshot_and_changed_shunts(boards):
    a = boards["contiguous"]
    initial = a.evaluate(cfg())
    changed = a.evaluate(cfg("spacing"))
    assert changed["metrics"] != initial["metrics"]
    old = initial["result_sha256"]
    initial["design"]["context"]["net_names"] = ["untrusted"]
    assert a.evaluate(cfg())["result_sha256"] == old


@pytest.mark.parametrize("kind", ["parallel_rc", "passive_disk"])
def test_near_pole_stops_assessment(kind):
    f = np.array([0, 1, 2])
    a = np.ones((3, 3), complex)
    t = Reduced(f, 50.0, a, 0.3 * a, {})
    with pytest.raises(ArithmeticError, match="pole"):
        if kind == "parallel_rc":
            parallel_rc(t, CapRange(kind=kind, r_ohm=None, min_pf=0, max_pf=1))
        else:
            passive_disk(t, Passive(kind=kind, max_reflection=1))


def test_invalid_fixed_network():
    f = np.arange(3)
    data = LoadCase.model_validate(cfg())
    for v in (np.eye(4), np.zeros((3, 3, 3)), np.full((3, 4, 4), np.nan)):
        with pytest.raises(ValueError):
            reduce_ports(f, v, 50.0, data)
    s = np.zeros((3, 4, 4), complex)
    s[:, 3, 3] = 1.1
    with pytest.raises(ArithmeticError):
        reduce_ports(f, s, 50.0, data)


def test_cli_never_overwrites_and_propagates_abstention(tmp_path):
    path = tmp_path / "空 格" / "record.json"
    args = list(
        map(
            str,
            (
                EX / "contiguous.json",
                EX / "loads/band.load",
                "--candidate",
                EX / "separated.json",
                "-o",
                path,
            ),
        )
    )
    assert main(args) == 3
    data = path.read_bytes()
    check(json.loads(data))
    assert main(args) == 2 and path.read_bytes() == data


def test_prepared_model_can_reuse_task_without_reading_board_or_solving_fields(boards, monkeypatch):
    def unexpected(*args, **kwargs):
        raise AssertionError("Repeated geometry or spectrum computation")

    for func in ("field", "scattering", "solve", "accepted_arrays"):
        monkeypatch.setattr("pcbphys.loads." + func, unexpected)
    for key in ("partial-4", "inner-6"):
        study = boards[key]
        trial = cfg("spacing")
        for i in range(5):
            trial["source_ohm"] = 30 + i
            trial["unknown"]["min_pf"] = 0.5 + i / 10
            check(study.evaluate(trial))


@pytest.mark.parametrize("receiver", ["near2", "far2"])
def test_field_perturbation_envelopes_contain_independent_complex_differences(boards, receiver):
    study = boards["contiguous"]
    spec = cfg()
    spec["receiver"] = receiver
    case = LoadCase.model_validate(spec)
    response = study._network(case)
    a, b = response.alpha, response.beta
    for disk in (False, True):
        if disk:
            _, diag, _ = passive_disk(response, Passive(kind="passive_disk", max_reflection=0.9))
            samples = (0.9 * np.exp(1j * x) for x in np.arange(0, 6.29, 0.05))
        else:
            _, diag, _ = parallel_rc(response, case.unknown)
            adm = (50 * (1e-6 + 2j * np.pi * response.f * x * 1e-12) for x in np.linspace(0.5, 5, 151))
            samples = ((1 - y) / (1 + y) for y in adm)
        for gamma in samples:
            h = b * (1 + gamma) / (1 - gamma * a)
            for i, k in enumerate(("mesh_v_per_v", "extent_v_per_v"), 1):
                assert abs(h[i] - h[0]).max() <= diag[k] + 1e-14


def test_result_schema_rejects_numeric_refusal(boards):
    r = boards["partial-4-slot"].evaluate(cfg("passive"))
    r["metrics"] = boards["partial-4"].evaluate(cfg("passive"))["metrics"]
    assert not Draft202012Validator(RESULT.json_schema()).is_valid(r)


def test_schema_cli(tmp_path):
    for name, flag, schema in (
        ("input", [], LoadCase.model_json_schema()),
        ("result", ["--result"], RESULT.json_schema()),
    ):
        dest = tmp_path / name
        assert main(["--schema", *flag, "-o", str(dest)]) == 0
        assert json.loads(dest.read_bytes()) == schema
