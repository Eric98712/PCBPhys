"""Line-level isolation and detached AI feedback across supported file formats."""

from __future__ import annotations

import io
import json
import os
import subprocess
import sys
from pathlib import Path

import jsonschema
import pytest

from pcbphys.contract import decode, digest
from pcbphys.review import code_hash
from pcbphys.review.stream import Reviewer, run, schema_for

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
BATCH = EXAMPLES / "jlceda/review.jsonl"


def test_request_and_result_schemas_and_mixed_batch():
    req = schema_for("request")
    result = schema_for("result")
    jsonschema.Draft202012Validator.check_schema(req)
    jsonschema.Draft202012Validator.check_schema(result)
    src = BATCH.read_bytes()
    for line in src.splitlines():
        jsonschema.validate(decode(line), req)
    out = io.BytesIO()
    totals = run(io.BytesIO(src), out, Reviewer(EXAMPLES))
    assert totals == {"total": 7, "ok": 6, "abstain": 1, "invalid": 0, "fail": 3}
    rows = list(map(decode, out.getvalue().splitlines()))
    assert [r["id"] for r in rows] == [decode(line)["id"] for line in src.splitlines()]
    for r in rows:
        jsonschema.validate(r, result)
        assert r["result_sha256"] == digest({k: v for k, v in r.items() if k != "result_sha256"})
        assert r["source"]["hardware_validation"] == "not_established"
        assert r["source"]["review_code_sha256"] == code_hash()
        assert (r["metrics"] is None) == (r["status"] != "ok")
        assert '"waveform_v": [' not in json.dumps(r)
        assert "frequency_hz" not in (r["metrics"] or {})
    assert rows[1]["markers"][1]["kind"] == "section_impedance"
    assert rows[3]["markers"][1]["kind"] == "impedance_excess"
    assert rows[3]["source"]["pad_ids"]["SENSE"] == rows[3]["markers"][1]["pad_id"]
    assert rows[-1]["markers"][0]["kind"] == "model_exclusion"


@pytest.mark.parametrize("path", ["jlceda/step.jlc", "pdn/cavity.pdn", "eye/control.eye"])
def test_inline_stream_tasks_match_saved_task(path):
    file = EXAMPLES / path
    reviewer = Reviewer(EXAMPLES)
    request = decode(file.read_bytes())
    if "project" in request:
        request["project"] = "jlceda/" + request["project"]
    if "channel" in request:
        request["channel"]["kicad"]["path"] = "eye/" + request["channel"]["kicad"]["path"]
    a = reviewer.review({"id": "record", "task": request})
    b = reviewer.review({"id": "record", "path": path})
    assert a["metrics"] == b["metrics"] and a["status"] == b["status"] == "ok"
    assert a["markers"] == b["markers"]


@pytest.mark.parametrize(
    "raw",
    [
        b"\xff",
        b'{"id":0}',
        b"{}",
        b"[]",
        b"",
        "not JSON",
        '{"task":{},"id":"x","id":"y"}',
        '{"id":"\\ud800","path":"missing.pdn"}',
        '{"task":NaN,"id":"x"}',
        {"id": "x", "path": "../README.md"},
        {"id": "x", "path": str(EXAMPLES / "pdn/budget.pdn")},
        {"id": "x", "path": "unknown.jlc"},
        {"id": "x", "path": "pdn/budget.pdn", "native": "a.dll"},
        {
            "id": "x",
            "path": "pdn/budget.pdn",
            "task": decode((EXAMPLES / "pdn/shared.pdn").read_bytes()),
        },
        {"id": "x", "path": "pdn/budget.pdn", "check_with": "lceda-pro"},
    ],
)
def test_isolated_failures(raw):
    reviewer = Reviewer(EXAMPLES)
    bad = reviewer.review(raw)
    assert bad["status"] == "invalid" and bad["markers"] == [] and bad["metrics"] is None
    assert reviewer.review({"id": "n", "path": "pdn/shared.pdn"})["verdict"] == "fail"


def test_review_nested_paths_stay_in_root():
    reviewer = Reviewer(EXAMPLES / "eye")
    assert reviewer.review({"id": "q", "path": "control.eye"})["status"] == "invalid"
    req = decode((EXAMPLES / "jlceda/step.jlc").read_bytes())
    req["project"] = "../jlceda/Probe/Probe.eprj3"
    assert reviewer.review({"id": "q", "task": req})["status"] == "invalid"


def test_no_stale_port_geometry_when_file_changes(tmp_path):
    path = tmp_path / "layout.pdn"
    d = decode((EXAMPLES / "pdn/shared.pdn").read_bytes())
    path.write_text(json.dumps(d), encoding="utf8")
    reviewer = Reviewer(tmp_path)
    item = {"id": "x", "path": path.name}
    a = reviewer.review(item)
    d["ports"][2]["at_mm"][0] += 1
    path.write_text(json.dumps(d), encoding="utf8")
    b = reviewer.review(item)
    assert a["source"]["task_sha256"] != b["source"]["task_sha256"]
    assert a["markers"][1]["at_mm"] != b["markers"][1]["at_mm"]


def test_stdin_cli_survives_bad_line_from_unrelated_cwd(tmp_path):
    data = b'["invalid"]\n' + BATCH.read_bytes().rstrip() + b'\n{"id":"last","path":"pdn/budget.pdn"}\n'
    proc = subprocess.run(
        [sys.executable, "-m", "pcbphys.review", "--root", str(EXAMPLES), "--stats"],
        cwd=tmp_path,
        env=dict(os.environ, PYTHONPATH=str(ROOT / "src")),
        input=data,
        capture_output=True,
        timeout=35,
        check=False,
    )
    assert proc.returncode == 2
    assert decode(proc.stderr)["invalid"] == 1
    rows = list(map(decode, proc.stdout.splitlines()))
    assert len(rows) == 9 and rows[0]["status"] == "invalid"
    assert rows[-1]["id"] == "last" and rows[-1]["verdict"] == "pass"
