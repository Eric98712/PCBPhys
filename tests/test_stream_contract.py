"""Check compact responses including invalid rows against the published contracts."""

from copy import deepcopy
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator
from shapely.errors import GEOSException

from pcbphys.contract import decode
from pcbphys.stream import Evaluator, Request, _serialize, result_schema
from pcbphys.stream.__main__ import main
from pcbphys.stream.result import RESULT

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"


@pytest.fixture(scope="module")
def validator():
    doc = result_schema()
    assert doc == decode((ROOT / "docs/stream.result.schema.json").read_bytes())
    Draft202012Validator.check_schema(doc)
    return Draft202012Validator(doc)


def test_contract_exclusive_task_or_path():
    doc = Draft202012Validator(Request.model_json_schema())
    via = decode((EX / "loop/via-ring.json").read_bytes())
    inline = {"id": "a", "task": via}
    for item in [inline, {**inline, "path": None}, {"id": "b", "task": None, "path": "strip.json"}]:
        doc.validate(item)
        Request.model_validate(item)
    for item in [
        {**inline, "path": "strip.json"},
        {"id": "b"},
        {"id": "b", "task": None},
        {"id": "b", "task": None, "path": None},
    ]:
        assert not doc.is_valid(item)
        with pytest.raises(ValueError):
            Request.model_validate(item)


def test_result_schema_variants_and_no_false_success(validator):
    engine = Evaluator(EX)
    for line in (EX / "evaluations.jsonl").read_bytes().splitlines():
        r = engine.evaluate(line)
        validator.validate(r)
        assert not validator.is_valid({**r, "status": "invalid"})
        assert not validator.is_valid({**r, "hardware_validation": "passed"})
        assert not validator.is_valid({**r, "evaluation_sha256": "invalid"})
        if r["status"] == "ok":
            assert not validator.is_valid({**r, "metrics": None})
            assert not validator.is_valid({**r, "status": "abstain"})
        else:
            assert not validator.is_valid({**r, "metrics": {"value_nh": 0}})
            assert not validator.is_valid({**r, "status": "ok"})
        if "local_diagnostic" in r:
            bogus = deepcopy(r)
            bogus["local_diagnostic"]["supplementary_only"] = False
            assert not validator.is_valid(bogus)
            bogus = deepcopy(r)
            bogus["local_diagnostic"]["status"] = "abstain"
            assert not validator.is_valid(bogus)
            assert not validator.is_valid({**r, "metrics": r["local_diagnostic"]["metrics"]})


def test_optional_waveform_metrics_and_declared_board_override(validator):
    task = decode((EX / "si/step.json").read_bytes())
    task.pop("edge")
    task["stackup"]["er"] = 4.1
    r = Evaluator(EX / "si").evaluate({"id": "one", "task": task})
    assert r["status"] == "ok" and r["conditions"]["edge"] is None
    assert "max_reflected_fraction" not in r["metrics"]
    assert [s["width_mm"] for s in r["segments"]] == [0.4, 0.2, 0.4]
    assert r["stackup_overrides"] == {"er": {"board": 4.2, "task": 4.1}}
    assert any("override" in w for w in r["warnings"])
    validator.validate(r)


@pytest.mark.parametrize(
    "bad",
    [
        {"id": b"unexpected", "task": {}},
        {"id": "\udfff", "task": {}},
        b'{"id":"a", "task": {"format":"\\udfff"}}',
        b'{"id":"b", "local_check_hz":1e999, "path":"si/split.json"}',
        b'{"id":"b", "local_check_hz":NaN, "path":"si/split.json"}',
        b'{"id":"b", "local_check_hz":Infinity, "path":"si/split.json"}',
        b'{"id":"b", "path":42}',
        {"id": "bad", "path": "\udfff"},
        None,
        [],
        True,
    ],
)
def test_bad_inputs_do_not_damage_session(validator, bad):
    engine = Evaluator(EX)
    r = engine.evaluate(bad)
    assert r["status"] == "invalid"
    validator.validate(r)
    RESULT.validate_python(r)
    assert decode(_serialize(r)) == r
    assert engine.evaluate({"id": "next", "path": "loop/via-ring.json"})["status"] == "ok"


def test_failed_validation_not_echoing_request_or_giant_tags(validator):
    large = "private-example-" * 2000
    engine = Evaluator(EX)
    for bad in [
        {"id": "bad", "task": {"format": large, "detail": large}},
        {"id": "bad", "path": "strip.json", large: large},
        {"id": "bad", "task": {"format": "pcbphys.loop/1", "geometry": {"kind": large}}},
        {"id": "bad", "task": large},
    ]:
        r = engine.evaluate(bad)
        validator.validate(r)
        assert r["id"] == "bad" and r["status"] == "invalid"
        assert len(_serialize(r)) < 2500 and b"private-example-" not in _serialize(r)


@pytest.mark.parametrize(
    "error,cause",
    [
        (GEOSException("geometry"), "invalid_input"),
        (RuntimeError("broken gate"), "processing_error"),
        (AssertionError(), "processing_error"),
        (KeyError("a"), "processing_error"),
        (ArithmeticError("solver"), "solver_error"),
        (OSError("file"), "input_io"),
    ],
)
def test_failure_does_not_drop_correlation_id(error, cause, monkeypatch, validator):
    engine = Evaluator(EX)

    def fails(req):
        raise error

    with monkeypatch.context() as m:
        m.setattr(engine, "_request", fails)
        r = engine.evaluate({"id": "bad", "path": "strip.json"})
    assert r["id"] == "bad" and r["status"] == "invalid" and r["quality"]["reasons"] == [cause]
    validator.validate(r)
    assert engine.evaluate({"id": "restored", "path": "loop/via-ring.json"})["status"] == "ok"


@pytest.mark.parametrize("kind", [[], ["request"], ["result"]])
def test_printed_contract_matches_docs(kind, capsys):
    assert main(["--schema", *kind]) == 0
    doc = decode(capsys.readouterr().out)
    assert doc == (result_schema() if kind == ["result"] else Request.model_json_schema())


@pytest.mark.parametrize("size", [-1, True, 0.1, "10", 4097])
def test_cache_size_must_be_bounded_integer(size):
    with pytest.raises(ValueError):
        Evaluator(cache_size=size)
