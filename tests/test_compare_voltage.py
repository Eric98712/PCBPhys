"""A small passive plate exercises the independent voltage comparison interface."""

import json
from copy import deepcopy

import numpy as np
import pytest
from benchmarks.compare import fixture_job

from pcbphys.cli import main
from pcbphys.contract import digest
from pcbphys.enclosure import enclose
from pcbphys.evaluate import solve
from pcbphys.limits import compare_voltage, enclosed_ranges

SPEC = {
    "format": "pcbphys.dc.range/1",
    "currents_a": {"drive": [-1.0, 0.25]},
    "targets": [{"kind": "observation", "id": "drop", "limit_v": 0.002}],
}


def _solve(name="strip", t=35):
    j = fixture_job(name, 0.4, 2)
    j["layers"][0]["thickness_um"] = t
    j["probes"] = []
    j["observations"] = [{"id": "drop", "positive": "F+", "negative": "F-"}]
    return enclose(solve(j))


@pytest.fixture(scope="module")
def reports():
    return _solve(), _solve("constriction")


def _redo(r):
    r["enclosure_sha256"] = digest({k: v for k, v in r.items() if k != "enclosure_sha256"})
    return r


def test_voltage_rank_respects_drive_and_margin(reports):
    a, b = reports
    for x, y, answer in ((a, b, "left_lower"), (b, a, "right_lower")):
        r = compare_voltage(x, y, SPEC, margin_v=1e-6)
        t = r["targets"][0]
        assert t["decision"] == answer and r["status"] == "ok"
        assert {t["left_budget"], t["right_budget"]} == {"exceeded", "within"}
        assert t["difference_interval_v"][0] <= t["difference_interval_v"][1]
        assert r["comparison_sha256"] == digest({k: v for k, v in r.items() if k != "comparison_sha256"})
    d = t["difference_interval_v"]
    r = compare_voltage(a, b, SPEC, margin_v=float(np.mean(d)))
    assert r["targets"][0]["decision"] == "abstain"
    assert r["status"] == "abstain"
    assert compare_voltage(a, b, SPEC, margin_v=0.1)["targets"][0]["decision"] == "equivalent"


def test_budget_can_be_unresolved_without_invalidating_rank(reports):
    a, b = reports
    spec = deepcopy(SPEC)
    pair = enclosed_ranges(b, spec)["targets"][0]["worst_abs_interval_v"]
    spec["targets"][0]["limit_v"] = float(np.mean(pair))
    t = compare_voltage(a, b, spec, margin_v=0.0)["targets"][0]
    assert t["right_budget"] == "undecided" and t["decision"] == "left_lower"


def test_different_thickness_or_code_prohibits_comparison(reports):
    a, b = reports
    c = deepcopy(b)
    c["provenance"]["code_sha256"] = "0" * 64
    for other, reason in [
        (_solve(t=30), "protocol_sha256_mismatch"),
        (_redo(c), "code_sha256_mismatch"),
    ]:
        result = compare_voltage(a, other, SPEC, margin_v=0)
        assert result["status"] == "abstain" and result["reasons"] == [reason] and not result["targets"]
    c = deepcopy(b)
    c["status"] = "abstain"
    assert compare_voltage(a, _redo(c), SPEC, margin_v=0)["reasons"] == ["right_enclosure_abstained"]


@pytest.mark.parametrize("margin", [-1, np.nan, np.inf, False, "0"])
def test_invalid_voltage_margin(reports, margin):
    with pytest.raises(ValueError, match="margin"):
        compare_voltage(*reports, SPEC, margin_v=margin)


@pytest.mark.parametrize(
    "field", ["column", "component", "gap", "method", "protocol", "flux", "negative_energy"]
)
def test_rehashed_malformed_enclosures_do_not_rank(reports, field):
    r = deepcopy(reports[0])
    if field == "column":
        r["columns"][1]["id"] = "other"
    elif field == "component":
        r["checks"]["column_component"][0] = True
    elif field == "gap":
        r["upper_ohm"][0][0] = 0.0
    elif field == "method":
        r["method"] = "unknown"
    elif field == "protocol":
        r["protocol"]["temperature_c"] += 1
    elif field == "flux":
        r["checks"]["max_integrated_flux_residual_a"] = 0.01
    else:
        r["lower_ohm"][0][0] = -0.01
    with pytest.raises(ValueError):
        compare_voltage(_redo(r), reports[1], SPEC, margin_v=0)


def test_compare_cli(tmp_path, reports):
    paths = [tmp_path / x for x in ("left", "right", "spec", "output")]
    for path, v in zip(paths[:3], [*reports, SPEC]):
        path.write_text(json.dumps(v), encoding="utf-8")
    args = ["compare-limits", *(str(p) for p in paths[:3]), "--margin-v", "1e-6", "-o"]
    assert main([*args, str(paths[3])]) == 0
    assert json.loads(paths[3].read_bytes())["targets"][0]["decision"] == "left_lower"
    assert main([*args, str(paths[0])]) == 2


def test_enclose_nonconvergence_is_distinct_from_invalid_input(tmp_path, monkeypatch):
    path = tmp_path / "input.json"
    path.write_text(json.dumps(fixture_job("strip", 0.5, 2)), encoding="utf-8")
    out = tmp_path / "result.json"

    def fail(*args, **kwargs):
        raise ArithmeticError("balance check")

    monkeypatch.setattr("pcbphys.cli.enclose", fail)
    assert main(["enclose", str(path), "-o", str(out)]) == 3
    r = json.loads(out.read_bytes())
    assert r["status"] == "abstain" and r["detail"] == "balance check"
    assert "upper_ohm" not in r
