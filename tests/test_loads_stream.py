"""Installed-style, line-at-a-time access to a frozen single or paired geometry."""

from __future__ import annotations

import io
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from pcbphys.loads import LoadStudy
from pcbphys.loads.__main__ import main
from pcbphys.loads.stream import MAX_LINE, RESPONSE, Request, request, run

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/coupling"
BASE = EX / "partial-4.json"
CANDIDATE = EX / "partial-4-wide.json"
TASKS = EX / "loads/requests.jsonl"
ROWS = TASKS.read_bytes().splitlines()


@pytest.fixture(scope="module")
def pair():
    return [LoadStudy(json.loads(p.read_bytes()), base_dir=EX) for p in (BASE, CANDIDATE)]


def row(identifier="测试 / 1", **extra):
    data = json.loads(ROWS[0])
    data.update(id=identifier, **extra)
    return json.dumps(data, ensure_ascii=True).encode()


class Writer(io.BytesIO):
    flushed = 0

    def flush(self):
        self.flushed += 1
        super().flush()


def call(lines, *boards):
    sink = Writer()
    counts = run(io.BytesIO(lines), sink, *boards)
    responses = [json.loads(line) for line in sink.getvalue().splitlines()]
    assert len(responses) == counts["total"] == sink.flushed
    assert sink.getvalue().count(b"\n") == counts["total"]
    for r in responses:
        RESPONSE.validate_python(r)
    return counts, responses


@pytest.mark.parametrize("two", [False, True])
def test_frozen_stream_matches_direct_and_both_schemas(pair, two):
    boards = pair if two else pair[:1]
    result = Draft202012Validator(RESPONSE.json_schema())
    inputs = Draft202012Validator(Request.model_json_schema())
    counts, answers = call(b"\r\n".join(ROWS), *boards)
    assert counts == {"ok": 3, "abstain": 1, "invalid": 0, "total": 4}
    for line, answer in zip(ROWS, answers, strict=True):
        data = json.loads(line)
        inputs.validate(data)
        result.validate(answer)
        assert answer["id"] == data["id"] and answer["error"] is None
        case = data["conditions"]
        out = pair[0].compare(pair[1], case) if two else pair[0].evaluate(case)
        assert out == answer["result"] and out["status"] == answer["status"]
    assert answers[2]["result"]["metrics"] is None
    assert answers[-1]["id"] == "近端对照"
    if two:
        assert answers[1]["result"]["metrics"]["direction"] == "never_higher"
        assert answers[0]["result"]["metrics"]["direction"] == "lower"
        swapped = answers[2] | {"status": "ok"}
        assert not result.is_valid(swapped)


@pytest.mark.parametrize("bad_id", [None, 0, True, "", " ", "A ", "\tA", "a\nb", "z" * 257, "\ud800"])
def test_bad_ids_are_never_echoed(pair, bad_id):
    assert request(row(bad_id), *pair) == {
        "id": None,
        "status": "invalid",
        "error": "invalid_request",
        "result": None,
    }


@pytest.mark.parametrize(
    "bad",
    [
        b"",
        b"\x80",
        b"[",
        b"null",
        b'{"id":"fail","id":"other"}',
        b'{"id":"fail","conditions":{"r":1,"r":1}}',
        b'{"x": NaN}',
        b'{"x": Infinity}',
        b"[" * 1600 + b"]" * 1600,
        b"1" * 12000,
        ROWS[0].replace(b"50,", b"1e9999,", 1),
    ],
)
def test_bad_rows_dont_poison_next_request(pair, bad):
    counts, (failed, recovered) = call(bad + b"\n" + row(), *pair)
    assert counts == {"ok": 1, "abstain": 0, "invalid": 1, "total": 2}
    assert failed["error"] == "invalid_request" and failed["result"] is None
    assert recovered["status"] == "ok" and recovered["id"] == "测试 / 1"


@pytest.mark.parametrize("name", ["path", "task", "candidate", "base_dir", "output", "budget"])
def test_geometry_is_never_loaded_from_a_request(pair, name):
    r = request(row(**{name: "example.json"}), *pair)
    assert r["id"] == "测试 / 1" and r["error"] == "invalid_request"
    data = json.loads(row())
    data["conditions"][name] = "other.json"
    r = request(json.dumps(data).encode(), *pair)
    assert r["id"] == "测试 / 1" and r["error"] == "invalid_request"


def test_lines_bounded_in_bytes_including_newline_and_drained(pair):
    packet = ROWS[-1]
    exact = packet.ljust(MAX_LINE - 1) + b"\n"
    oversized = packet.ljust(MAX_LINE) + b"\n"
    huge = packet.ljust(3 * MAX_LINE + 600) + b"\n"
    counts, records = call(exact + oversized + huge + packet.ljust(MAX_LINE), *pair)
    assert counts == {"ok": 2, "invalid": 2, "abstain": 0, "total": 4}
    assert [x["error"] for x in records] == [None, "line_too_long", "line_too_long", None]
    assert records[0] == records[3]
    assert records[1]["id"] is records[2]["id"] is None
    assert call(b" " * (MAX_LINE + 4), *pair)[0]["invalid"] == 1
    assert call(b"", *pair)[0]["total"] == 0


def test_failure_and_nonfinite_results_cannot_spoil_next_line(pair):
    good = pair[0].evaluate(json.loads(ROWS[0])["conditions"])

    class Stub:
        it = iter((None, {"status": "ok", "value": float("nan")}, good))

        def evaluate(self, _):
            out = next(self.it)
            if out is None:
                raise ArithmeticError("an internal diagnostic")
            return out

    counts, records = call((row() + b"\n") * 3, Stub())
    assert counts == {"ok": 1, "invalid": 2, "abstain": 0, "total": 3}
    assert [r["error"] for r in records] == ["processing_error", "processing_error", None]
    assert records[2]["result"] == good


@pytest.mark.parametrize(
    "args",
    [
        ["--stream"],
        ["--input", "tasks"],
        ["--stats"],
        ["--stream", "a", "-o", "output"],
        ["--stream", "a", "b"],
        ["--stream", "--schema", "--input", "tasks"],
        ["--stream", "--schema", "--candidate", "alt"],
        ["--result", "--stream", "a"],
    ],
)
def test_cli_conflicting_arguments(args):
    with pytest.raises(SystemExit) as exc:
        main(args)
    assert exc.value.code == 2


def test_cli_schema_to_new_files(tmp_path):
    for kind, flags, obj in (
        ("request", [], Request.model_json_schema()),
        ("result", ["--result"], RESPONSE.json_schema()),
    ):
        path = tmp_path / kind
        assert main(["--stream", "--schema", *flags, "-o", str(path)]) == 0
        Draft202012Validator.check_schema(obj)
        assert json.loads(path.read_bytes()) == obj


def test_cli_exit_code_invalid_precedes_abstain_empty_and_recovery(tmp_path, capsysbinary):
    p = tmp_path / "输入 rows.jsonl"
    for content, code, statuses in (
        (b"", 2, []),
        (ROWS[0], 0, ["ok"]),
        (ROWS[2], 3, ["abstain"]),
        (b"\n" + ROWS[2] + b"\n" + ROWS[0], 2, ["invalid", "abstain", "ok"]),
    ):
        p.write_bytes(content)
        assert main(["--stream", str(BASE), "--input", str(p), "--stats"]) == code
        out, err = capsysbinary.readouterr()
        assert [json.loads(r)["status"] for r in out.splitlines()] == statuses
        assert json.loads(err)["total"] == len(statuses)


def test_cli_interactive_before_stdin_eof(tmp_path):
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    args = [
        sys.executable,
        "-m",
        "pcbphys.loads",
        "--stream",
        str(BASE),
        "--candidate",
        str(CANDIDATE),
        "--stats",
    ]
    with (
        subprocess.Popen(
            args,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            cwd=tmp_path,
            env=env,
        ) as child,
        ThreadPoolExecutor(max_workers=1) as pool,
    ):
        try:
            for packet, status in (
                (ROWS[-1], "ok"),
                (b"{", "invalid"),
                (ROWS[2], "abstain"),
                (ROWS[0], "ok"),
            ):
                child.stdin.write(packet + b"\n")
                child.stdin.flush()
                response = json.loads(pool.submit(child.stdout.readline).result(timeout=35))
                RESPONSE.validate_python(response)
                assert response["status"] == status and child.poll() is None
                if status != "invalid":
                    assert response["id"] == json.loads(packet)["id"]
            child.stdin.close()
            assert child.wait(timeout=10) == 2
            assert not child.stdout.read()
            assert json.loads(child.stderr.read()) == {"ok": 2, "invalid": 1, "abstain": 1, "total": 4}
        finally:
            if child.poll() is None:
                child.kill()
                child.wait(timeout=10)
