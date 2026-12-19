"""Exercise the public, CLI and stream contracts independently of any PCB editor."""

from __future__ import annotations

import json
from copy import deepcopy
from io import BytesIO
from pathlib import Path

import jsonschema
import numpy as np
import pytest
from pydantic import ValidationError

from pcbphys.cli import main
from pcbphys.contract import decode, digest
from pcbphys.coupling import CouplingTask, solve
from pcbphys.coupling.export import accepted_arrays, write_touchstone
from pcbphys.coupling.field import _asymmetric
from pcbphys.coupling.report import RESULT
from pcbphys.stream import Evaluator, Request, result_schema
from pcbphys.stream.__main__ import run

EX = Path(__file__).resolve().parents[1] / "examples/coupling"


def task(name="intrinsic"):
    return decode((EX / f"{name}.json").read_bytes())


def test_stream_including_six_layers_and_invalid_row():
    data = (EX / "tasks.jsonl").read_bytes()
    assert len(data.splitlines()) == 10
    inp, out = BytesIO(data + b'{"id":"invalid"}\n' + data), BytesIO()
    result = run(inp, out, Evaluator(EX.parent))
    assert result == {
        "total": 21,
        "ok": 16,
        "abstain": 4,
        "invalid": 1,
        "cache_hits": 10,
        "cache_misses": 10,
    }
    rows = [decode(line) for line in out.getvalue().splitlines()]
    assert rows[:10] == rows[11:]
    assert rows[10]["status"] == "invalid" and rows[10]["metrics"] is None
    assert {t["id"] for t in rows if t["status"] == "abstain"} == {"partial-4-slot", "inner-6-gap"}
    for schema, items in [
        (Request.model_json_schema(), [decode(line) for line in data.splitlines()]),
        (result_schema(), rows),
    ]:
        jsonschema.Draft202012Validator.check_schema(schema)
        validator = jsonschema.Draft202012Validator(schema)
        for item in items:
            validator.validate(item)
    for row in rows[:10]:
        full = solve(task(row["id"]), base_dir=EX)
        for key in (
            "metrics",
            "intervals",
            "context",
            "quality",
            "scope",
            "reference_ohm",
            "port_order",
        ):
            assert row[key] == full[key]
        assert row["evaluation_sha256"] == digest(
            {k: v for k, v in row.items() if k not in {"id", "evaluation_sha256"}}
        )
        assert "sections" not in row and "sweep" not in row


def test_cli_schemas_and_results(tmp_path):
    schemas = {}
    for key, flag in [("task", []), ("result", ["--result"])]:
        target = tmp_path / f"{key}.json"
        assert main(["coupling-schema", *flag, "-o", str(target)]) == 0
        schema = decode(target.read_bytes())
        jsonschema.Draft202012Validator.check_schema(schema)
        schemas[key] = jsonschema.Draft202012Validator(schema)
    for path in EX.glob("*.json"):
        schemas["task"].validate(decode(path.read_bytes()))
        result = tmp_path / f"result-{path.name}"
        status = main(["coupling", str(path), "-o", str(result)])
        r = decode(result.read_bytes())
        schemas["result"].validate(r)
        RESULT.validate_python(r)
        assert status == (0 if r["status"] == "ok" else 3)
        assert r["result_sha256"] == digest({k: v for k, v in r.items() if k != "result_sha256"})


@pytest.mark.parametrize(
    "update",
    [
        {"kicad": task("partial-4")["kicad"]},
        {"stackup": "from_board"},
        {"sweep": {"stop_hz": 1e9, "points": 41}},
        {"reference_ohm": 50},
        {"reference_ohm": True, "sweep": {"stop_hz": 1e9, "points": 41}},
        {"victim": {"source": 0}},
        {"loss": {"model": "broadband"}},
        {"sections": []},
        {"sections": [{"kind": "separate", "widths_mm": [0.2, 0.3], "lengths_mm": [1, 0]}]},
        {"sections": [{"kind": "pair", "length_mm": 10, "widths_mm": [0.2, 0.3], "gap_mm": 0}]},
        {"sections": [{"kind": "pair", "length_mm": 10, "widths_mm": [0.4], "gap_mm": 0.1}]},
        {"settings": {"resolution": 9}},
    ],
)
def test_invalid(update):
    bad = {**task(), **update}
    with pytest.raises(ValidationError):
        CouplingTask.model_validate(bad)
    row = Evaluator().evaluate({"id": "candidate", "task": bad})
    assert row["status"] == "invalid" and row["metrics"] is None


def test_reuse_section_on_changes_to_length_or_line_order_without_result_cache():
    ev = Evaluator(cache_size=0)
    t = task()
    row = t["sections"][0]
    row["gap_mm"] = 0.317
    _asymmetric.cache_clear()
    a = ev.evaluate({"id": "a", "task": t})
    assert _asymmetric.cache_info().misses == 3
    row["length_mm"] *= 2
    row["widths_mm"].reverse()
    b = ev.evaluate({"id": "b", "task": t})
    assert ev.hits == 0 and ev.misses == 2
    assert _asymmetric.cache_info().misses == 3 and _asymmetric.cache_info().hits == 3
    for key in ("integrated_cm_pf", "integrated_lm_nh"):
        assert b["metrics"][key] == pytest.approx(2 * a["metrics"][key])
        assert b["metrics"]["sensitivity_abs"][key] == pytest.approx(
            2 * a["metrics"]["sensitivity_abs"][key]
        )
    assert a["evaluation_sha256"] != b["evaluation_sha256"]


def test_cached_result_does_not_mutate_or_hide_changed_board(tmp_path):
    t = task("partial-4")
    board = tmp_path / "example.kicad_pcb"
    board.write_bytes((EX / t["kicad"]["path"]).read_bytes())
    t["kicad"]["path"] = board.name
    ev = Evaluator(tmp_path)
    request = {"id": "edit", "task": t}
    a = ev.evaluate(request)
    assert a["status"] == "ok"
    a["intervals"].clear()
    assert len(ev.evaluate(request)["intervals"]) == 1
    board.write_bytes((EX / task("partial-4-slot")["kicad"]["path"]).read_bytes())
    b = ev.evaluate(request)
    assert b["status"] == "abstain" and b["quality"]["reasons"] == ["reference_gap"]
    assert a["provenance"]["board_sha256"] != b["provenance"]["board_sha256"]
    assert ev.hits == 1 and ev.misses == 2


@pytest.mark.parametrize(
    "case,reason",
    [
        ("short", "short_discontinuity_region"),
        ("extent", "extent_k_change"),
        ("alias", "coarse_frequency_grid"),
        ("transverse", "transverse_size_exceeds_quasi_tem_screen"),
        ("weak", "mutual_below_numerical_resolution"),
        ("clearance", "insufficient_reference_clearance"),
    ],
)
def test_no_unqualified_scalar(case, reason):
    req = task("partial-4" if case == "clearance" else "intrinsic")
    if case == "short":
        req["sections"][0]["length_mm"] = 0.15
    if case == "extent":
        req["settings"] = {"coupling_atol": 1e-5}
    if case in ("alias", "transverse"):
        req.update(reference_ohm=50, sweep={"stop_hz": 2e9 if case == "alias" else 90e9, "points": 2})
    if case == "weak":
        req["stackup"]["kind"] = "stripline"
        req["sections"][0]["gap_mm"] = 4.0
    if case == "clearance":
        req["kicad"]["clearance_mm"] = 0.2
    r = solve(req, base_dir=EX)
    assert r["status"] == "abstain" and reason in r["quality"]["reasons"]
    assert r["metrics"] is r["sweep"] is None
    assert r["intervals"] == r["sections"] == []
    RESULT.validate_python(r)


def test_near_zero_complex_response_has_no_direction():
    t = task()
    t.update(reference_ohm=50, sweep={"stop_hz": 0.1, "points": 11})
    r = solve(t)
    assert r["status"] == "ok"
    for label in ("next", "fext"):
        assert not r["metrics"][label]["projection_resolved"]
        assert r["intervals"][0][label]["projection"] is None


def test_no_touchstone_on_refusal_or_missing_ports_and_no_overwrite(tmp_path):
    dest = tmp_path / "new.s4p"
    for key, code in [("partial-4-slot", 3), ("intrinsic", 2)]:
        assert main(["coupling", str(EX / (key + ".json")), "--touchstone", str(dest)]) == code
        assert not dest.exists()
    dest.write_text("original")
    assert main(["coupling", str(EX / "partial-4.json"), "--touchstone", str(dest)]) == 2
    assert dest.read_text() == "original"


def test_four_port_interchange_nondefault_reference_and_tamper_detection(tmp_path):
    rf = pytest.importorskip("skrf")
    req = task("varying")
    req["reference_ohm"] = 65.0
    r = solve(req)
    path = tmp_path / "network.s4p"
    write_touchstone(r, path)
    f, s = accepted_arrays(r)
    actual = rf.Network(str(path))
    np.testing.assert_array_equal(actual.f, f)
    np.testing.assert_allclose(actual.s, s, atol=1e-15, rtol=0)
    np.testing.assert_allclose(actual.z0, 65.0)
    with pytest.raises(FileExistsError):
        write_touchstone(r, path)
    wrong = deepcopy(r)
    wrong["metrics"]["fext"]["peak_abs"] += 0.3
    with pytest.raises(ValueError, match="digest"):
        accepted_arrays(wrong)
    wrong["result_sha256"] = digest({k: v for k, v in wrong.items() if k != "result_sha256"})
    with pytest.raises(ValueError, match="spectrum"):
        accepted_arrays(wrong)
    assert json.loads(json.dumps(r)) == r
