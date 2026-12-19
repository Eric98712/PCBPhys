"""The host selects a root and kernel. Each request gets an isolated response."""

from importlib import import_module
from io import BytesIO
from pathlib import Path

import jsonschema
import pytest

from pcbphys import physics
from pcbphys.contract import decode, digest
from pcbphys.physics.__main__ import rows

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"


@pytest.mark.parametrize("name", physics.FAMILIES)
def test_examples_and_contracts(name):
    api = import_module(f"pcbphys.{name}")
    request, result = (api.schema_for(kind) for kind in ("request", "result"))
    for item in (request, result):
        jsonschema.Draft202012Validator.check_schema(item)
    for path in (EX / name).iterdir():
        if path.suffix not in (".json", ".thermal"):
            continue
        task = decode(path.read_bytes())
        jsonschema.Draft202012Validator(request).validate(task)
        if name == "thermal" and path.stem.startswith(("supply-", "kicad-via")):
            continue  # the actual large solves run in the thermal benchmark
        report = api.solve(task, base_dir=path.parent)
        assert report["status"] == "ok"
        jsonschema.Draft202012Validator(result).validate(report)
        if hasattr(api, "verify"):
            api.verify(report)
        assert (
            digest({k: v for k, v in report.items() if k != "result_sha256"}) == report["result_sha256"]
        )


def test_all_families_in_one_native_session(native_core):
    with native_core.activate(), (EX / "physics.jsonl").open("rb") as stream:
        records = list(rows(stream, EX))
    assert len(records) == 8 and all(r["status"] == "ok" for r in records)
    assert {r["kind"] for r in records} == set(physics.FAMILIES)
    for x in records:
        assert x["backend"] == ("python/grouped" if x["kind"] == "calibration" else native_core.identity)
        assert x["summary"] and x["solver_sha256"] and x["physics_sha256"] == physics.code_hash()
        assert x["result_sha256"] == digest({k: v for k, v in x.items() if k != "result_sha256"})
    assert len(records[0]["result"]["markers"]) == 7
    assert records[0]["result"]["verdict"] == "fail"
    assert records[-1]["result"]["verdict"] == "improved"


@pytest.mark.parametrize(
    "text",
    [
        b'{"id":"abc","id":"def","task":"bounce/shared.json"}',
        b'{"id":"x","task":"bounce/shared.json","core":"bad.dll"}',
        b'{"id":"x","task":"../pyproject.toml"}',
        b'{"id":"x","task":"C:/source.json"}',
        b'{"id":"x","task":"/outside"}',
        b'{"id":"x","task":"missing.json"}',
        b'{"id":"x","task":{"format":[]}}',
        b'{"id":"x","task":{"format":"pcbphys.board/1","project":"../board.kicad_pcb"}}',
        b'{"id":"x","task":null}',
        b'{"id":"x","task":{"format":"pcbphys.thermal/1","name":"invalid"}}',
        b'{"id":"x","task":{"format":"pcbphys.emi/1","temperature":NaN}}',
        b"[]",
        b"\xff\xfe\xff",
        b"not JSON",
    ],
)
def test_one_bad_request_does_not_poison_the_next(text):
    response = list(rows(BytesIO(text + b'\n{"id":"ok","task":"bounce/shared.json"}\n'), EX))
    assert [r["status"] for r in response] == ["invalid", "ok"]
    assert response[1]["id"] == "ok"


def test_overlong_line_preserves_framing():
    stream = BytesIO(b" " * (physics.MAX_BYTES + 1) + b'\n{"id":"ok","task":"devices/shunt.json"}')
    bad, good = rows(stream, EX)
    assert bad["status"] == "invalid" and good["status"] == "ok"


def test_nested_board_and_file_boundaries(tmp_path):
    task = decode((EX / "thermal/kicad-via.thermal").read_bytes())
    project = EX / "kicad/dc_via.kicad_pcb"
    task["electrical"]["job"]["kicad"]["path"] = str(project)
    with pytest.raises(ValueError, match="relative"):
        physics.evaluate({"id": "x", "task": task}, root=EX)
    task = decode((EX / "board/mixed.json").read_bytes())
    task["project"] = "../Mixed.epcb2"
    with pytest.raises(ValueError, match="disallowed"):
        physics.evaluate({"id": "x", "task": task}, root=tmp_path)
    with pytest.raises(ValueError):
        physics.evaluate({"id": "x", "task": "../board/mixed.json"}, root=EX / "thermal")
    assert physics.evaluate({"id": "x", "task": "board/kicad.json"}, root=EX)["status"] == "ok"


def test_summary_and_inline_task_are_traceable_and_unmodified():
    task = decode((EX / "bounce/shared.json").read_bytes())
    a = physics.evaluate({"id": "a", "task": task})
    b = physics.evaluate({"id": "b", "task": "bounce/shared.json", "summary": False}, root=EX)
    assert a["task_sha256"] == b["task_sha256"] == digest(task)
    assert a["report_sha256"] == b["result"]["result_sha256"]
    assert "waveform" not in a["result"] and b["result"]["waveform"] is not None
