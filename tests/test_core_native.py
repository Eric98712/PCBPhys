"""One trusted binary for all numerical families, even when clients send malformed tasks."""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from io import BytesIO
from pathlib import Path

import numpy as np
import pytest
from jsonschema import Draft202012Validator

from pcbphys import cli
from pcbphys.contract import decode, digest
from pcbphys.core import NativeCore, current
from pcbphys.review.stream import Reviewer, schema_for
from pcbphys.si import solve_file
from pcbphys.stream import Evaluator, result_schema
from pcbphys.stream.__main__ import run

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"


def test_abi_library_identity_is_host_only_and_context_restored(native_core, tmp_path, monkeypatch):
    assert (
        native_core.identity
        == "cpp17/core1:" + hashlib.sha256(native_core.path.read_bytes()).hexdigest()
    )
    with pytest.raises(ValueError, match="trusted"):
        NativeCore(EX / "strip.json")
    with pytest.raises(FileNotFoundError):
        NativeCore(tmp_path / "missing.dll")
    from pcbphys import core

    class Fn:
        def __call__(self):
            return 1

    class Incomplete:
        pcbphys_core_abi = Fn()

    monkeypatch.setattr(core.ct, "CDLL", lambda *_: Incomplete())
    with pytest.raises(ValueError, match="unified"):
        NativeCore(native_core.path)
    assert current() is None


def test_clear_cache_drops_pdn_buffers_without_initializing_unrelated_kernels(native_core):
    from pcbphys.pdn import impedance, load_task

    core = NativeCore(native_core.path)
    job = load_task(EX / "pdn/shared.pdn")
    with core.activate():
        first = impedance(job, [1e6, 2e6]).z_ohm
        assert core.pdn._cached[0] is not None
        core.clear_cache()
        assert core.pdn._cached == (None, None, ())
        assert "field" not in vars(core) and "signal" not in vars(core)
        np.testing.assert_array_equal(first, impedance(job, [1e6, 2e6]).z_ohm)


def test_concurrent_first_use_publishes_one_session_per_host(native_core):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier

    core = NativeCore(native_core.path)
    barrier = Barrier(8)

    def bind(_):
        barrier.wait(timeout=10)
        return core.signal

    with ThreadPoolExecutor(8) as pool:
        kernels = list(pool.map(bind, range(8)))
    assert all(kernel is core.signal for kernel in kernels)


def test_mixed_stream_no_solver_selection_no_cross_backend_cached_report(native_core):
    engine = Evaluator(EX)
    evaluator_rows = [
        {"id": "d", "path": "strip.json"},
        {"id": "s", "path": "si/step.json"},
        {"id": "gap", "path": "multilayer/buried-6-gap.json"},
        {"id": "pair", "path": "coupling/partial-4.json"},
        {"id": "bad", "path": "strip.json", "core": "other.dll"},
        {"id": "s2", "path": "si/step.json"},
    ]
    plain = engine.evaluate(evaluator_rows[1])
    assert "backend" not in plain["provenance"]
    out = BytesIO()
    with native_core.activate():
        totals = run(
            BytesIO(b"".join(json.dumps(r).encode() + b"\n" for r in evaluator_rows)), out, engine
        )
    rows = list(map(decode, out.getvalue().splitlines()))
    assert totals == {
        "ok": 4,
        "abstain": 1,
        "invalid": 1,
        "total": 6,
        "cache_hits": 1,
        "cache_misses": 4,
    }
    assert [r["id"] for r in rows] == [r["id"] for r in evaluator_rows]
    schema = Draft202012Validator(result_schema())
    for row in rows:
        schema.validate(row)
        if row["status"] == "invalid":
            assert row["metrics"] is None and "provenance" not in row
            continue
        assert row["provenance"]["backend"] == native_core.identity
        assert row["evaluation_sha256"] == digest(
            {k: v for k, v in row.items() if k not in {"id", "evaluation_sha256"}}
        )
    assert rows[2]["metrics"] is None and rows[2]["quality"]["coordinates_mm"] == [125, 76]
    assert rows[2]["markers"]["affected_reference"]
    assert rows[1]["evaluation_sha256"] == rows[-1]["evaluation_sha256"] != plain["evaluation_sha256"]
    assert engine.evaluate(evaluator_rows[1]) == plain


def test_refused_windows_do_not_overwrite_accepted_captures(native_core):
    data = decode((EX / "sampling-windows.jsonl").read_bytes().splitlines()[0])
    with native_core.activate():
        engine = Evaluator(EX)
    base = engine.evaluate(data)
    assert base["status"] == "ok" and base["provenance"]["backend"] == native_core.identity
    late = {
        **data,
        "sampling_windows": [{"id": "late", "port": "far", "start_ps": 9200, "stop_ps": 9300}],
    }
    rejected = engine.evaluate(late)
    assert rejected["quality"]["reasons"] == ["sampling_window_outside_record"]
    assert rejected["metrics"] is None and "sampling" not in rejected
    assert engine.evaluate(data) == base and engine.waveform_hits == 1


def test_mixed_review_unified_backend_prbs7_and_plane_markers(native_core):
    validator = Draft202012Validator(schema_for("result"))
    requests = (EX / "jlceda/review.jsonl").read_bytes().splitlines()
    folder = EX / "jlceda/Probe"
    before = {p: p.read_bytes() for p in folder.rglob("*") if p.is_file()}
    ref = Reviewer(EX)
    with native_core.activate():
        engine = Reviewer(EX)
    rows = [engine.review(r) for r in requests]
    assert [r["verdict"] for r in rows] == [
        "pass",
        "fail",
        "pass",
        "fail",
        "pass",
        "fail",
        "inconclusive",
    ]
    for request, row in zip(requests, rows, strict=True):
        validator.validate(row)
        expected = ref.review(request)
        assert row["status"] == expected["status"] and row["reasons"] == expected["reasons"]
        assert len(row["markers"]) == len(expected["markers"])
        for a, b in zip(row["markers"], expected["markers"], strict=True):
            for key in (
                "kind",
                "layer",
                "at_mm",
                "drive_mm",
                "xy_mm",
                "start_mm",
                "end_mm",
                "root_cause",
            ):
                assert a.get(key) == b.get(key)
        assert row["result_sha256"] == digest({k: v for k, v in row.items() if k != "result_sha256"})
        if row["status"] == "ok":
            assert row["source"]["backend"] == native_core.identity
            if row["family"] == "eye":
                for name in ("height_v", "width_ui", "sample_margin_v"):
                    assert row["metrics"][name] == pytest.approx(expected["metrics"][name], abs=1e-9)
    assert rows[-1]["metrics"] is None and rows[-1]["reasons"] == ["reference_gap"]
    assert before == {p: p.read_bytes() for p in folder.rglob("*") if p.is_file()}


@pytest.mark.parametrize("native", [False, True])
def test_auto_stackup_dc_npz_uses_resolved_layers(native_core, tmp_path, native):
    task = EX / "multilayer/supply-6-shell.json"
    result = tmp_path / "supply.json"
    fields = tmp_path / "fields.npz"
    args = ["solve", str(task), "--fields", str(fields), "-o", str(result)]
    if native:
        args.extend(["--core", str(native_core.path)])
    assert cli.main(args) == 0
    report = decode(result.read_bytes())
    assert ("backend" in report["provenance"]) is native
    with np.load(fields, allow_pickle=False) as data:
        assert list(data["layers"]) == ["F.Cu", "In1.Cu", "In2.Cu", "In3.Cu", "In4.Cu", "B.Cu"]
        assert data["status"] == "ok"
        assert data["kicad_sha256"] == report["provenance"]["kicad_sha256"]
    assert current() is None


@pytest.mark.parametrize(
    "cmd",
    [
        "si si/step.json",
        "si-batch si/pair-wide.json si/batch.json",
        "si-compare si/pair.json si/wide.json si/compare.json",
        "coupling coupling/varying.json",
    ],
)
def test_subcommand_core_or_global_option(native_core, tmp_path, cmd):
    target = tmp_path / "result.json"
    kind, *files = cmd.split()
    args = [kind, *(str(EX / name) for name in files), "-o", str(target)]
    option = ["--core", str(native_core.path)]
    assert cli.main(option + args if kind == "coupling" else args + option) in (0, 3)
    report = decode(target.read_bytes())
    assert report["provenance"]["backend"] == native_core.identity
    assert report["result_sha256"] == digest({k: v for k, v in report.items() if k != "result_sha256"})
    assert current() is None


@pytest.mark.parametrize(
    ("module", "args"),
    [
        ("eye", "solve eye/step.eye --summary"),
        ("pdn", "solve pdn/budget.pdn --summary"),
        ("jlceda", "solve jlceda/pair.jlc --summary"),
        ("loads", "coupling/partial-4.json coupling/loads/spacing.load"),
        ("caprange", "si/near100-pair.range"),
        ("feedback", "coupling/partial-4.json coupling/partial-4-wide.json --metric next"),
        (
            "feedback.stream",
            "coupling/partial-4.json --metric next --boards coupling/boards --input coupling/candidates/boards.jsonl",
        ),
        ("stream", "--root . --input sampling-windows.jsonl"),
        ("review", "--root . --input jlceda/review.jsonl"),
    ],
)
def test_module_main_as_user_invokes_it(native_core, module, args):
    result = subprocess.run(
        [sys.executable, "-m", "pcbphys." + module, *args.split(), "--core", str(native_core.path)],
        check=False,
        cwd=EX,
        capture_output=True,
        timeout=90,
        env={**os.environ, "PYTHONPATH": str(ROOT / "src")},
    )
    assert result.returncode in (0, 3), result.stderr
    if module in {"stream", "review", "feedback.stream"}:
        replies = [decode(r) for r in result.stdout.splitlines()]
        assert replies and all(r["status"] != "invalid" for r in replies)
        for r in replies:
            if module == "review":
                if r["status"] == "ok":
                    assert r["source"]["backend"] == native_core.identity
            elif module == "stream":
                assert r["provenance"]["backend"] == native_core.identity
            else:
                assert r["result"]["backend"] == native_core.identity
    else:
        r = decode(result.stdout)
        assert r.get("provenance", r).get("backend") == native_core.identity


def test_cli_missing_binary_and_ambiguous_choice_stop_before_task_read(native_core, tmp_path, capsys):
    from pcbphys.review.__main__ import main as review

    target = tmp_path / "result.json"
    assert (
        cli.main(
            ["si", str(EX / "si/step.json"), "--core", str(tmp_path / "missing.dll"), "-o", str(target)]
        )
        == 2
    )
    assert not target.exists() and "invalid" in capsys.readouterr().err
    with pytest.raises(SystemExit) as exc:
        review(["--native", str(native_core.path), "--core", str(native_core.path)])
    assert exc.value.code == 2 and current() is None
    assert "backend" not in solve_file(EX / "si/step.json")["provenance"]
