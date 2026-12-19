"""Standalone local report generation and provenance checks."""

import json
from pathlib import Path

import numpy as np
import pytest
from tools.loop_report import TEMPLATE, main, prepare, render, write_report

from pcbphys.contract import decode, digest
from pcbphys.loops import solve, solve_file

EX = Path(__file__).resolve().parents[1] / "examples/loop"


def embedded(text):
    opening = '<script id="payload" type="application/json">'
    assert text.count(opening) == 1
    return json.loads(text.split(opening)[1].split("</script>")[0])


@pytest.mark.parametrize("name", ["via-near", "slot", "slot-offset", "via-skew", "via-ring"])
@pytest.mark.parametrize("fields", [False, True])
def test_render_existing_data_without_reinterpreting_fields(name, fields):
    result = solve_file(EX / (name + ".json"), fields=fields)
    text = render(result)
    data = embedded(text)
    assert data["result_sha256"] == result["result_sha256"]
    assert data["metrics"] == result["metrics"]
    assert data["fields"] == result["fields"]
    assert (data["fields"] is not None) == fields
    assert "source" not in data and "specification" not in data
    assert "path" not in data["geometry"] and "detail" not in data["quality"]
    assert ".kicad_pcb" not in text and "@@REPORT@@" not in text
    assert "default-src 'none'" in text
    assert "src=" not in text


def test_analytic_control():
    report = solve_file(EX / "slot-solid.json", fields=True)
    data = prepare(report)
    b = data["baseline"]
    assert data["fields"] is None
    assert data["metrics"]["value_nh"] == 0
    assert (np.diff(b["y_mm"]) > 0).all()
    assert (np.diff(b["return_cumulative"]) >= -1e-12).all()
    assert b["return_cumulative"][0] == 0
    assert b["return_cumulative"][-1] == 1


def test_task_cli_from_elsewhere(tmp_path, capsys, monkeypatch):
    monkeypatch.chdir(tmp_path)
    out = tmp_path / "输出 空格" / "示例.html"
    assert main([str(EX / "via-skew.json"), "-o", str(out)]) == 0
    data = embedded(out.read_text(encoding="utf-8"))
    assert data["result_sha256"] == json.loads(capsys.readouterr().out)["result_sha256"]
    assert data["geometry"]["type"] == "kicad"
    assert len(data["fields"]["signed_current_per_rad"]) == 3
    assert data["geometry"]["signal_centre_mm"] == [125, 76]


@pytest.mark.parametrize("example", ["via-missing", "slot-open", "slot-hf"])
def test_abstains_with_reasons_without_scores(tmp_path, example):
    out = tmp_path / "report.html"
    assert main([str(EX / (example + ".json")), "-o", str(out)]) == 3
    data = embedded(out.read_text(encoding="utf-8"))
    assert data["status"] == "abstain" and data["quality"]["reasons"]
    assert data["fields"] is data["metrics"] is None


def test_task_strings_are_preserved_as_plain_data():
    task = decode((EX / "via-ring.json").read_bytes())
    task["source"] = "private machine path"
    task["name"] = """报告</script><p id="bad"> & "参数"</p>"""
    task["geometry"]["returns"][0]["id"] = """x</option><p>自定义</p>"""
    task["geometry"]["returns"][1]["id"] = "__proto__"
    text = render(solve(task, fields=True))
    data = embedded(text)
    assert "<p id=" not in text.split('type="application/json">')[1].split("</script>")[0]
    assert "<p>自定义" not in text
    assert "private machine path" not in text
    assert data["name"] == task["name"]
    assert "__proto__" in data["fields"]["signed_current_per_rad"]


@pytest.mark.parametrize("case", ["wrong-hash", "stale-source", "tamper"])
def test_altered_result_preserves_output(tmp_path, capsys, case):
    result = solve_file(EX / "via-skew.json", fields=True)
    if case == "stale-source":
        result["provenance"]["code_sha256"] = "0" * 64
    else:
        result["metrics"]["value_nh"] += 1
    if case != "wrong-hash":
        result.pop("result_sha256")
        result["result_sha256"] = digest(result)
    source = tmp_path / "result.json"
    source.write_text(json.dumps(result), encoding="utf-8")
    target = tmp_path / "case.html"
    target.write_text("keep", encoding="utf-8")
    assert main([str(source), "-o", str(target)]) == 2
    assert json.loads(capsys.readouterr().err)["status"] == "invalid"
    assert target.read_bytes() == b"keep"


def test_invalid_output_paths(tmp_path):
    source = tmp_path / "case.html"
    source.write_bytes((EX / "slot.json").read_bytes())
    with pytest.raises(ValueError, match="distinct"):
        write_report(source, source)
    with pytest.raises(ValueError, match="distinct"):
        write_report(source, TEMPLATE)
    with pytest.raises(ValueError, match="extension"):
        write_report(source, tmp_path / "report.json")
    task = decode(source.read_bytes())
    task["geometry"]["path"] = "output.html"
    source.write_text(json.dumps(task), encoding="utf-8")
    with pytest.raises(ValueError, match="overwrite"):
        write_report(source, tmp_path / "output.html")


@pytest.mark.parametrize(
    "contents", ["null", "[]", "{}", '{"a":0,"a":1}', '{"format":"pcbphys.loop.batch/1"}']
)
def test_invalid_input_never_creates_output(tmp_path, contents):
    source = tmp_path / "case.json"
    source.write_text(contents, encoding="utf-8")
    target = tmp_path / "case.html"
    assert main([str(source), "-o", str(target)]) == 2
    assert not target.exists()
