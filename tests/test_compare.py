"""Power comparison is scoped to matched, accepted ideal-edge plate models."""

import json
from copy import deepcopy
from pathlib import Path

import pytest
from benchmarks.compare import fixture_job

from pcbphys.compare import compare_power, main
from pcbphys.contract import digest
from pcbphys.evaluate import solve, solve_file

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture(scope="module")
def pair():
    return tuple(solve(fixture_job(name, 0.4, 2)).report for name in ("strip", "constriction"))


def _rehash(report):
    del report["result_sha256"]
    report["result_sha256"] = digest(report)


def test_signed_difference_and_order_reversal(pair):
    a, b = pair
    result = compare_power(a, b, case_id="drive", margin_w=1e-5)
    assert result["decision"] == "left_lower"
    assert result["status"] == "ok"
    assert result["reasons"] == []
    lo, hi = result["difference_interval_w"]
    assert lo < hi < -2e-3
    assert result["scope"] == "isothermal_sheet_model_only"
    reverse = compare_power(b, a, case_id="drive", margin_w=1e-5)
    assert reverse["decision"] == "right_lower"
    assert reverse["difference_interval_w"] == [-hi, -lo]


def test_whole_interval_required_and_margin_boundaries(pair):
    a, b = pair
    lo, hi = compare_power(a, b, case_id="drive", margin_w=0)["difference_interval_w"]
    # One endpoint on the threshold is insufficient for a strict win.
    edge = compare_power(a, b, case_id="drive", margin_w=-hi)
    assert edge["decision"] == "abstain" and edge["reasons"] == ["difference_not_resolved"]
    assert compare_power(a, b, case_id="drive", margin_w=-lo)["decision"] == "equivalent"
    assert compare_power(a, a, case_id="drive", margin_w=0)["decision"] == "abstain"
    assert compare_power(a, a, case_id="drive", margin_w=1e-8)["decision"] == "equivalent"


def test_protocol_mismatch_and_code_drift(pair):
    a, b = pair
    j = fixture_job("strip", 0.4, 2)
    j["cases"] = [{"id": "drive", "currents_a": {"drive": -1}}]
    different = solve(j).report
    result = compare_power(a, different, case_id="drive", margin_w=0)
    assert result["reasons"] == ["protocol_sha256_mismatch"]
    assert result["difference_interval_w"] is None
    old = deepcopy(b)
    old["provenance"]["code_sha256"] = "0" * 64
    _rehash(old)
    assert compare_power(a, old, case_id="drive", margin_w=0)["reasons"] == ["code_sha256_mismatch"]


def test_unresolved_or_unsupported_models_abstain():
    coarse = solve(fixture_job("strip", 0.8, 1)).report
    assert compare_power(coarse, coarse, case_id="drive", margin_w=0)["reasons"] == [
        "left_solver_abstained",
        "right_solver_abstained",
    ]
    r = solve_file(EXAMPLES / "kelvin.json").report
    result = compare_power(r, r, case_id="load", margin_w=10)
    assert result["decision"] == "abstain"
    assert "right_power_bounds_unavailable" in result["reasons"]
    assert result["difference_interval_w"] is None


def test_implicit_zero_and_multiple_ports():
    job = json.loads((EXAMPLES / "shared_return.json").read_bytes())
    job["settings"]["levels"] = 2
    job["cases"] = [
        {"id": "both", "currents_a": {"power": -2, "analog": -0.02}},
        {"id": "idle", "currents_a": {"analog": 0}},
    ]
    report = solve(job).report
    assert compare_power(report, report, case_id="both", margin_w=1)["decision"] == "equivalent"
    assert compare_power(report, report, case_id="idle", margin_w=0)["decision"] == "equivalent"


@pytest.mark.parametrize("margin", [-1, None, "1", True, float("nan"), float("inf"), 10**500])
def test_bad_margin(pair, margin):
    with pytest.raises(ValueError):
        compare_power(*pair, case_id="drive", margin_w=margin)


@pytest.mark.parametrize(
    "corruption", ["stale", "bounds", "drive", "case", "unknown", "power", "scope", "absent", "loss"]
)
def test_integrity_and_consistency(pair, corruption):
    a, b = deepcopy(pair)
    if corruption == "stale":
        b["name"] = "changed after hashing"
    elif corruption == "bounds":
        b["cases"][0]["power_interval_w"] = [0, 1]
    elif corruption == "drive":
        b["cases"][0]["currents_a"]["drive"] = 2
    elif corruption == "case":
        b["cases"] *= 2
    elif corruption == "unknown":
        b["ports"][0]["positive"] = "wrong"
    elif corruption == "power":
        b["cases"][0]["input_power_w"] = 0
    elif corruption == "scope":
        b["scope"] = "other"
    elif corruption == "absent":
        del b["provenance"]["code_sha256"]
    elif corruption == "loss":
        b["cases"][0]["dissipated_w"] = 0
    if corruption != "stale":
        _rehash(b)
    with pytest.raises(ValueError):
        compare_power(a, b, case_id="drive", margin_w=1)


def test_cli_valid_inconclusive_and_invalid(pair, tmp_path, capsys):
    files = [tmp_path / "left.json", tmp_path / "right.json"]
    for file, report in zip(files, pair):
        file.write_text(json.dumps(report), encoding="utf-8")
    args = [str(f) for f in files] + ["--case", "drive", "--margin-w"]
    assert main([*args, "1e-5"]) == 0
    assert json.loads(capsys.readouterr().out)["decision"] == "left_lower"
    assert main([*args, "0.00208"]) == 3
    assert json.loads(capsys.readouterr().out)["decision"] == "abstain"
    files[0].write_bytes(b'{"a":1,"a":2}')
    assert main([*args, "0"]) == 2
    assert json.loads(capsys.readouterr().err)["status"] == "invalid"


def test_unknown_case_id(pair):
    with pytest.raises(ValueError, match="case"):
        compare_power(*pair, case_id="missing", margin_w=1e-5)
