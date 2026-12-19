"""The stream retains model-specific gates and never carries a previous score forward."""

from __future__ import annotations

import io
import json
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from pcbphys import evaluate as dc
from pcbphys import loops, si
from pcbphys.contract import decode, digest
from pcbphys.stream import Evaluator, Request, stream_code_hash
from pcbphys.stream.__main__ import run
from pcbphys.stream.result import RESULT

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"


def job(path):
    return decode((EX / path).read_bytes())


def fingerprint(out):
    RESULT.validate_python(out)
    body = {k: v for k, v in out.items() if k not in {"id", "evaluation_sha256"}}
    assert digest(body) == out["evaluation_sha256"]
    assert out["provenance"]["code_sha256"] == stream_code_hash()
    assert out["hardware_validation"] == "not_established"


@pytest.mark.parametrize("name", ["step", "pair", "sampling", "wide", "lossy", "stripline", "split"])
def test_si_summary_matches_full_analyses(name):
    path = f"si/{name}.json"
    result = Evaluator(EX).evaluate({"path": path, "id": name})
    original = si.solve_file(EX / path)
    assert result["status"] == original["status"]
    assert result["quality"]["reasons"] == original["quality"]["reasons"]
    assert result["port_order"] == original["port_order"]
    assert result["metrics"] == original["metrics"]
    if result["status"] == "ok":
        assert result["quality"]["metric_changes"] == original["metric_changes"]
    else:
        assert result["metrics"] is None
    assert "sweep" not in result and "time" not in result
    assert "local_diagnostic" not in result
    fingerprint(result)


@pytest.mark.parametrize("name", ["slot", "slot-hf", "via-skew", "via-ring", "via-missing", "slot-open"])
def test_local_summary(name):
    path = f"loop/{name}.json"
    result = Evaluator(EX).evaluate({"path": path, "id": name})
    original = loops.solve_file(EX / path)
    assert result["status"] == original["status"] and result["metrics"] == original["metrics"]
    assert result["resolved"] == original["resolved"]
    assert result["provenance"]["board_sha256"] == original["geometry"].get("board_sha256")
    fingerprint(result)


@pytest.mark.parametrize("name", ["strip", "shared_return", "underresolved", "kicad/dc_via"])
def test_dc_hides_unaccepted_provisional_values(name):
    path = name + ".json"
    result = Evaluator(EX).evaluate({"path": path, "id": name})
    original = dc.solve_file(EX / path).report
    assert result["family"] == "dc"
    assert result["status"] == original["status"]
    assert result["quality"]["reasons"] == original["quality"]["reasons"]
    if original["status"] == "ok":
        assert result["metrics"]["z_ohm"] == original["z_ohm"]
        for r, o in zip(result["metrics"]["cases"], original["cases"], strict=True):
            assert r["observation_v"] == o["observation_v"]
            assert r["observation_sign_resolved"] == o["observation_sign_resolved"]
            assert r["dissipated_w"] == o["dissipated_w"]
    else:
        assert result["metrics"] is None
        assert "observation_v" not in json.dumps(result)
    fingerprint(result)


def test_reference_gap_supplement_preserves_rejection():
    runner = Evaluator(EX)
    request = {"id": "op", "path": "si/split.json", "local_check_hz": 1e8}
    result = runner.evaluate(request)
    assert result["status"] == "abstain" and result["metrics"] is None
    assert result["quality"]["reasons"] == ["reference_gap"]
    assert result["quality"]["coordinates_mm"] == [125.0, 76.0]
    view = result["local_diagnostic"]
    assert view["supplementary_only"] and view["status"] == "ok"
    assert view["metrics"] == loops.solve_file(EX / "loop/slot.json")["metrics"]
    assert view["board_sha256"] == result["provenance"]["board_sha256"]
    assert view["quality"]["coordinates_mm"] == [125.0, 76.0]
    fingerprint(result)
    too_big = runner.evaluate({**request, "local_check_hz": 2e9})
    assert too_big["status"] == "abstain"
    assert too_big["local_diagnostic"]["metrics"] is None
    assert too_big["local_diagnostic"]["quality"]["reasons"] == ["electrically_large"]
    assert "local_diagnostic" not in runner.evaluate(
        {"id": "normal", "path": "si/step.json", "local_check_hz": 1e8}
    )


def test_si_local_geometry_cannot_override_dielectric():
    task = job("si/split.json")
    task["stackup"]["height_mm"] = 0.28
    reply = Evaluator(EX / "si").evaluate({"id": "hi", "task": task, "local_check_hz": 1e8})
    assert reply["status"] == "abstain" and reply["metrics"] is None
    assert reply["local_diagnostic"]["status"] == "abstain"
    assert reply["local_diagnostic"]["quality"]["reasons"] == ["stackup_height"]
    assert reply["local_diagnostic"]["metrics"] is None


def test_identical_task_bytes_and_changed_board_do_not_hit_same_cache(tmp_path):
    runner = Evaluator(tmp_path)
    task = job("si/step.json")
    task["kicad"]["path"] = "local.kicad_pcb"
    board = tmp_path / task["kicad"]["path"]
    board.write_bytes((EX / "si/boards/step.kicad_pcb").read_bytes())
    request = {"id": "sample", "task": task}
    a = runner.evaluate(request)
    a["metrics"]["max_s11_abs"] = 42.0
    b = runner.evaluate({**request, "id": "again"})
    assert b["id"] == "again" and b["metrics"]["max_s11_abs"] != 42.0
    assert runner.hits == 1 and runner.misses == 1
    board.write_bytes((EX / "si/boards/split.kicad_pcb").read_bytes())
    c = runner.evaluate(request)
    assert c["status"] == "abstain" and c["metrics"] is None
    assert c["provenance"]["board_sha256"] != b["provenance"]["board_sha256"]
    board.write_bytes(b"not a board")
    assert runner.evaluate(request)["status"] == "invalid"
    assert runner.hits == 1
    board.write_bytes((EX / "si/boards/step.kicad_pcb").read_bytes())
    assert runner.evaluate({**request, "id": "again"}) == b
    assert runner.hits == 2


@pytest.mark.parametrize("size,hits", [(0, 0), (1, 0), (2, 1)])
def test_recent_eviction_and_cache_control(size, hits):
    runner = Evaluator(cache_size=size)
    raw = {"id": "1", "task": job("loop/via-ring.json")}
    first = runner.evaluate(raw)
    raw["task"]["name"] = "changed"
    runner.evaluate(raw)
    raw["task"]["name"] = first["name"]
    assert runner.evaluate(raw) == first
    assert runner.hits == hits and runner.misses == 3 - hits


@pytest.mark.parametrize(
    "bad",
    [
        b"null",
        b"{}",
        b"[]",
        b"\xff",
        b"",
        b'{"id":"A","id":"B"}',
        {"id": "bad", "path": "../pyproject.toml"},
        {"id": "bad", "path": "../artifacts/strip.json"},
        {"id": "bad", "path": "si/pair.json", "local_check_hz": 2e6},
        {"id": "bad", "path": "loop/slot.json", "local_check_hz": 2e6},
        {"id": "bad", "path": "si/step.json", "task": {}},
        {"id": "bad", "path": "nonexistent.json"},
        {"id": "bad", "path": "strip.json", "oops": 2},
        {"id": "bad", "task": {"format": "unknown"}},
        {"id": "bad", "path": str(EX / "strip.json")},
    ],
)
def test_invalid_request_isolated(bad):
    runner = Evaluator(EX)
    r = runner.evaluate(bad)
    assert r["status"] == "invalid" and r["metrics"] is None
    assert not r["quality"]["passed"]
    assert runner.evaluate({"id": "good", "path": "loop/via-ring.json"})["status"] == "ok"


def test_file_access_opt_in_and_nested_file_scope(tmp_path):
    r = Evaluator()
    assert r.evaluate({"id": "a", "task": job("loop/via-ring.json")})["status"] == "ok"
    assert r.evaluate({"id": "b", "task": job("loop/slot.json")})["status"] == "invalid"
    assert r.evaluate({"id": "c", "path": "strip.json"})["status"] == "invalid"
    board_task = job("loop/slot.json")
    board_task["geometry"]["path"] = "../other.kicad_pcb"
    (tmp_path / "other.kicad_pcb").write_bytes((EX / "si/boards/split.kicad_pcb").read_bytes())
    (tmp_path / "inside").mkdir()
    runner = Evaluator(tmp_path / "inside")
    assert runner.evaluate({"id": "d", "task": board_task})["status"] == "invalid"


def test_interactive_json_lines_outputs_every_line():
    requests = [
        b'{"id":"a","path":"loop/via-ring.json"}',
        b"BAD",
        b"",
        b'{"id":"ok","path":"loop/via-missing.json"}',
        b'{"id":"z","path":"loop/via-ring.json"}',
    ]
    target = io.BytesIO()

    def source():
        for i, line in enumerate(requests):
            assert target.getvalue().count(b"\n") == i
            yield line + b"\n"

    stats = run(source(), target, Evaluator(EX))
    items = [decode(line) for line in target.getvalue().splitlines()]
    assert [r["id"] for r in items] == ["a", None, None, "ok", "z"]
    assert [r["status"] for r in items] == ["ok", "invalid", "invalid", "abstain", "ok"]
    assert items[0]["evaluation_sha256"] == items[-1]["evaluation_sha256"]
    assert stats == {"total": 5, "ok": 2, "abstain": 1, "invalid": 2, "cache_hits": 1, "cache_misses": 2}


def test_stats_describe_each_stream_in_a_shared_process():
    engine = Evaluator(EX)
    rows = [b'{"id":"a","path":"loop/via-ring.json"}']
    a = run(rows, io.BytesIO(), engine)
    b = run(rows * 2, io.BytesIO(), engine)
    assert a["cache_misses"] == 1 and a["cache_hits"] == 0
    assert b["cache_misses"] == 0 and b["cache_hits"] == 2
    assert (engine.misses, engine.hits) == (1, 2)


def test_request_schema_for_demo_rows():
    schema = Request.model_json_schema()
    Draft202012Validator.check_schema(schema)
    assert schema == decode((ROOT / "docs/stream.request.schema.json").read_bytes())
    validator = Draft202012Validator(schema)
    for line in (EX / "evaluations.jsonl").read_bytes().splitlines():
        validator.validate(decode(line))
