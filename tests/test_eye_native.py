"""Native SI equivalence, numerical exclusions, complete periods and board immutability."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path

import jsonschema
import numpy as np
import pytest
from benchmarks import eye_native
from tools.build_si import build

from pcbphys import eye
from pcbphys.contract import digest
from pcbphys.eye import analysis
from pcbphys.eye.cli import main as eye_cli
from pcbphys.eye.native import NativeEye, _Drive, _lines, _medium, _Plan, _Result, _Section
from pcbphys.eye.sections import export_sections
from pcbphys.eye.signal import make_drive
from pcbphys.jlceda.__main__ import main as jlc_cli
from pcbphys.review.stream import Reviewer, schema_for
from pcbphys.si.analysis import prepare
from pcbphys.si.network import modal_network, single_ended

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
EYES = EX / "eye"
JLC = EX / "jlceda"


def _raw(name):
    return json.loads((EYES / (name + ".eye")).read_bytes())


@pytest.fixture(scope="module")
def compiler():
    if not any(shutil.which(x) for x in ("g++", "clang++", "cl")):
        pytest.skip("Use a local C++17 compiler to run optional native SI checks")


@pytest.fixture(scope="module")
def native(tmp_path_factory, compiler):
    path = build(directory=tmp_path_factory.mktemp("si-library"))
    instance = NativeEye(path)
    try:
        yield instance
    finally:
        if os.name == "nt":
            import _ctypes

            _ctypes.FreeLibrary(instance.lib._handle)


@pytest.fixture(scope="module")
def program(tmp_path_factory, compiler):
    return build(directory=tmp_path_factory.mktemp("si example"), example=True)


@pytest.mark.parametrize(("name", "path"), list(eye_native.fixtures()))
def test_assembled_channels_and_standalone_on_all_sources(native, program, name, path):
    before = {f: f.read_bytes() for f in (JLC / "Probe").rglob("*") if f.is_file()}
    case = eye_native.compare(path, native, program)
    assert before == {f: f.read_bytes() for f in (JLC / "Probe").rglob("*") if f.is_file()}
    if name.endswith(("split", "gap", "slot")):
        assert case["status"] == "abstain" and case["reason"] == "reference_gap"
        assert "samples" not in case
        return
    assert case["voltage_max_abs_v"] < 1e-11
    assert case["complex_max_abs"] < 1e-10
    assert case["samples"] == case["standalone"]["samples"] == 127 * 256
    assert case["matrix_entries"] == 3 * case["standalone"]["matrix_entries"]
    if path.suffix == ".eye" and path.stem in eye_native.BUILTIN:
        assert case["standalone"]["builtin"]["voltage_max_abs_v"] < 1e-10


def test_time_pulse_integrals_and_multithreaded_abcd(native):
    for row in eye_native.echoes(native):
        assert row["max_abs_v"] < min(3e-8, row["tail_v"])
    stats = eye_native.stress(native)
    assert stats["cases"] == 48 and stats["matrix_entries"] == 31200
    assert max(stats["max_abs"].values()) < 1e-10


@pytest.mark.parametrize("density", [64, 128, 256, 512, 1024, 2048, 4096])
def test_all_sampling_densities_and_sparse_spectrum(native, density):
    job = eye.EyeTask.model_validate({**_raw("lossy"), "samples_per_ui": density})
    model = prepare(job.channel, analysis.geometry(job.channel, EYES))
    drive = make_drive(job)
    plan = native.plan(job)
    assert plan.samples_per_ui == drive.samples_per_ui == density
    assert plan.check_bins == drive.check_bins
    assert plan.tail_abs == pytest.approx(drive.tail_abs, rel=1e-13)
    np.testing.assert_array_equal(plan.frequency_hz, drive.frequency_hz)
    qa, qb = {}, {}
    a, ma, _ = analysis._waveforms(job, model, drive, qa)
    b, mb, _ = native.waveforms(job, model, plan, qb)
    np.testing.assert_allclose(a, b, rtol=0, atol=2e-12)
    eye_native._match(ma, mb)
    eye_native._match(qa, qb)


def test_largest_allowed_harmonic_budget_matches_reference(native):
    # At a 4096 ps UI, a 32 ps rise needs exactly 4096 samples/UI.
    # Exercise the channel kernels directly, before the board-level size gate.
    task = _raw("step")
    task.update(samples_per_ui=64, bitrate_bps=1e12 / 4096)
    task["channel"]["edge"]["rise_ps"] = 32
    job = eye.EyeTask.model_validate(task)
    model = prepare(job.channel, analysis.geometry(job.channel, EYES))
    plan = native.plan(job)
    assert plan.samples_per_ui == 4096 and len(plan.frequency_hz) == 35764
    expected = analysis._waveforms(job, model, make_drive(job), {})[0]
    actual = native.waveforms(job, model, plan, {})[0]
    assert len(actual) == 520192
    np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-12)
    task["channel"]["edge"]["rise_ps"] = 31.999
    row = eye.solve(task, base_dir=EYES, solver=native)
    assert row["quality"]["reasons"] == ["sampling_budget"]


def test_edge_density_auto_increase_and_one_ac_bin(native):
    raw = _raw("control")
    raw["samples_per_ui"] = 64
    raw["channel"]["edge"]["rise_ps"] = 70
    job = eye.EyeTask.model_validate(raw)
    assert native.plan(job).samples_per_ui == 128
    raw["bitrate_bps"] = 1e10
    raw["channel"]["edge"]["rise_ps"] = 25000
    job = eye.EyeTask.model_validate(raw)
    plan = native.plan(job)
    assert len(plan.frequency_hz) == 2 and plan.check_bins == 0
    model = prepare(job.channel, analysis.geometry(job.channel, EYES))
    expected = analysis._waveforms(job, model, make_drive(job), {})[0]
    actual = native.waveforms(job, model, plan, {})[0]
    np.testing.assert_allclose(actual, expected, atol=2e-12, rtol=0)


@pytest.mark.parametrize(
    "why",
    [
        "sampling_budget",
        "no_ac_harmonics",
        "outside_dielectric_model_band",
        "cross_section_mesh",
        "extent_s_change",
        "sampling_1_voltage_change",
    ],
)
def test_rejections_hide_metrics_and_do_not_place_faults(native, why):
    task = _raw("lossy")
    cfg = task["channel"]["settings"]
    if why == "sampling_budget":
        task["bitrate_bps"] = 1e5
    elif why == "no_ac_harmonics":
        task["bitrate_bps"] = 1e12
        task["channel"]["edge"]["rise_ps"] = 1e7
    elif why == "outside_dielectric_model_band":
        task["channel"]["loss"]["high_hz"] = 8e9
    elif why == "extent_s_change":
        cfg["scattering_atol"] = 1e-8
    elif why == "cross_section_mesh":
        cfg["modal_rtol"] = 1e-8
    else:
        cfg["step_atol"] = 1e-6
    a = eye.solve(task)
    b = eye.solve(task, solver=native)
    assert a["quality"]["reasons"] == b["quality"]["reasons"]
    assert why in b["quality"]["reasons"]
    assert b["status"] == "abstain" and b["metrics"] is None and b["markers"] == []
    assert b["eye"] is None and b["sections"] == []


def test_numerical_margin_and_reverse_locations(native):
    job = _raw("step")
    target = eye.solve(job, base_dir=EYES)["metrics"]["height_v"]
    uncertain = {**job, "limits": {"min_height_v": target}}
    row = eye.solve(uncertain, base_dir=EYES, solver=native)
    assert row["verdict"] == "inconclusive" and row["markers"] == []
    review = Reviewer(EX, eye_solver=native)
    uncertain["channel"]["kicad"]["path"] = "si/boards/step.kicad_pcb"
    item = review.review({"id": "uncertain", "task": uncertain})
    assert (
        item["status"] == "abstain"
        and item["metrics"] is None
        and item["reasons"] == ["unresolved_threshold"]
    )
    job = _raw("step")
    job["reverse"] = True
    result = eye.solve(job, base_dir=EYES, solver=native)
    assert result["observation"]["locations"][0]["at_mm"] == [100, 76]
    assert result["markers"][1]["locations"][0]["start_mm"] == [135, 76]
    assert result["markers"][1]["locations"][0]["end_mm"] == [115, 76]
    assert result["markers"][0]["kind"] == "receiver_observation"
    assert result["markers"][1]["kind"] == "section_impedance"


def test_mixed_host_chooses_backend_and_does_not_allow_per_request_override(native):
    reviewer = Reviewer(EX, eye_solver=native)
    for line in (JLC / "review.jsonl").read_bytes().splitlines():
        row = reviewer.review(line)
        assert row["status"] != "invalid"
        jsonschema.validate(row, schema_for("result"))
        if row["family"] == "eye" and row["status"] == "ok":
            assert row["source"]["backend"] == native.backend
        if row["family"] == "pdn":
            assert not row["source"]["backend"].startswith("cpp17/si")
    for key in ("eye_native", "eye_solver", "native"):
        row = reviewer.review({"id": "override", "path": "eye/step.eye", key: "external.dll"})
        assert row["status"] == "invalid" and row["metrics"] is None


def test_same_file_size_timestamp_and_changed_clearance_cannot_reuse_stale_geometry(
    tmp_path, monkeypatch
):
    board = tmp_path / "one.kicad_pcb"

    def padded(name):
        data = (EX / "si/boards" / (name + ".kicad_pcb")).read_bytes()
        return data.ljust(65536, b" ")

    original, slot = padded("step"), padded("split")
    assert len(original) == len(slot)
    board.write_bytes(original)
    stat = board.stat()
    raw = _raw("step")
    raw["channel"]["kicad"]["path"] = board.name

    def run():
        return eye.solve(raw, base_dir=tmp_path, include_waveform=False)

    extract = analysis._extract_geometry
    calls = []

    def track(job, path):
        calls.append(job.kicad.clearance_mm)
        return extract(job, path)

    monkeypatch.setattr(analysis, "_extract_geometry", track)
    analysis.clear_geometry_cache()
    first = run()
    first["geometry"]["slices"][0][0]["uuid"] = "mutated"
    first["geometry"]["warnings"].append("mutated")
    raw["bitrate_bps"] *= 0.96
    second = run()
    assert first["metrics"]["height_v"] != second["metrics"]["height_v"]
    assert second["geometry"]["slices"][0][0]["uuid"] != "mutated"
    assert "mutated" not in second["geometry"]["warnings"]
    assert calls == [2]
    raw["channel"]["kicad"]["clearance_mm"] = 1.8
    assert run()["status"] == "ok" and calls == [2, 1.8]
    raw["channel"]["kicad"]["clearance_mm"] = 2
    board.write_bytes(slot)
    os.utime(board, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    stale = run()
    assert stale["quality"]["reasons"] == ["reference_gap"]
    assert stale["geometry"]["board_sha256"] == hashlib.sha256(slot).hexdigest()
    assert run()["status"] == "abstain" and calls == [2, 1.8, 2, 2]
    board.unlink()
    with pytest.raises(FileNotFoundError):
        run()


def test_file_changed_between_digest_and_parser_is_never_saved(monkeypatch, tmp_path):
    raw = _raw("step")
    board = tmp_path / "race.kicad_pcb"
    raw["channel"]["kicad"]["path"] = board.name
    original = (EX / "si/boards/step.kicad_pcb").read_bytes()
    board.write_bytes(original)
    analysis.clear_geometry_cache()
    extract = analysis._extract_geometry

    def change(job, path):
        board.write_bytes(original + b"\n")
        return extract(job, path)

    with monkeypatch.context() as m:
        m.setattr(analysis, "_extract_geometry", change)
        failed = eye.solve(raw, base_dir=tmp_path)
    assert failed["quality"]["reasons"] == ["board_changed"] and failed["metrics"] is None
    board.write_bytes(original)
    result = eye.solve(raw, base_dir=tmp_path)
    assert result["geometry"]["board_sha256"] == hashlib.sha256(original).hexdigest()


def test_abi_array_validation_and_pointer_contract(native, tmp_path):
    path = tmp_path / "job.eye"
    path.write_bytes(b"{}")
    with pytest.raises(ValueError):
        NativeEye(path)
    job = eye.load_task(EYES / "lossy.eye")
    m = prepare(job.channel, analysis.geometry(job.channel, EYES))
    medium = _medium(1, 50, m.job.loss)
    line = m.lines[0]
    packed = _lines((m.lines, m.coarse, m.small_domain), 1)
    drive = _Drive(5e9, 180, 1, 256)
    plan = _Plan()
    assert native._plan(None, plan) == 1
    assert native._plan(_Drive(5e9, 180, 1, 257), plan) == 1
    assert native._plan(drive, plan) == 0
    count = plan.samples_per_ui * 127
    period = np.full(count + 2, 9.0)
    args = (medium, packed, len(packed), drive, _Result(), _Section(), 1, period[1:-1].ctypes.data)
    assert native._eye(*args, count - 1) == 1
    assert native._eye(*args, count + 1) == 1
    assert np.all(period == 9)
    assert native._eye(*args, count) == 0
    assert np.max(abs(period[1:-1])) < 1 and period[0] == period[-1] == 9
    packed[2].width_mm *= 2
    assert native._eye(*args, count) == 1
    assert native._network(medium, packed, 0, None, 10, None, 80) == 1
    for v in ([], [-1], [np.nan], [np.inf], [1e13], [[1]], np.zeros(65537), [2 + 1j]):
        with pytest.raises(ValueError):
            native.network([line], v, 50, m.job.loss)
    for bad in (
        replace(line, thickness_mm=0),
        replace(line, cm=np.array([0.0])),
        replace(line, cm=np.array([np.nan])),
        replace(line, sub=line.cm * 1.1),
        replace(line, cm=np.array([1e-10] * 2)),
        replace(line, lm=line.lm.astype(complex)),
    ):
        with pytest.raises(ValueError):
            native.network([bad], [0], 50, m.job.loss)
    for lines in ([], [line] * 129):
        with pytest.raises(ValueError):
            native.network(lines, [0], 50, m.job.loss)


def test_irregular_and_long_lines_do_not_alias_harmonics(native):
    task = eye.load_task(EYES / "step.eye")
    m = prepare(task.channel, analysis.geometry(task.channel, EYES))
    base = np.arange(257) * 1e8
    irregular = base.copy()
    irregular[64] += 117000
    for f in (base, irregular, base[::-1], base[::3], np.zeros(65)):
        for lines in (m.lines, [replace(m.lines[0], length_mm=1e4)]):
            expected = single_ended(modal_network(lines, f, 50, m.job.loss))
            actual = native.network(lines, f, 50, m.job.loss)
            np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-11)


def test_share_library_and_geometry_across_threads_without_reusing_answers(native):
    choices = ("step", "surface-4", "buried-6", "lossy", "closed", "split")

    def run(i):
        task = _raw(choices[i % len(choices)])
        task["bitrate_bps"] *= 1 + i / 1000
        task["reverse"] = i % 2 == 0
        return eye.solve(task, base_dir=EYES, solver=native, include_waveform=False)

    expected = list(map(run, range(24)))
    analysis.clear_geometry_cache()
    with ThreadPoolExecutor(max_workers=4) as pool:
        actual = list(pool.map(run, range(24)))
    assert expected == actual
    assert len({item["result_sha256"] for item in actual}) == 24


def test_cli_html_and_section_pipe(native, program, tmp_path, capsys):
    library = native.lib._name
    for cli, path in [(eye_cli, EYES / "step.eye"), (jlc_cli, JLC / "pair.jlc")]:
        out = tmp_path / (path.stem + ".json")
        html = out.with_suffix(".html")
        assert cli(["solve", str(path), "--native", library, "-o", str(out), "--html", str(html)]) == 0
        report = json.loads(out.read_bytes())
        assert report["provenance"]["backend"] == native.backend
        jsonschema.validate(report, eye.schema_for("result"))
        assert report["result_sha256"] == digest(
            {k: v for k, v in report.items() if k != "result_sha256"}
        )
        assert "PRBS7" in html.read_text(encoding="utf-8")
        assert eye_cli(["sections", str(path)]) == 0
        raw = capsys.readouterr().out
        assert raw == export_sections(path) and str(path) not in raw
        p = subprocess.run(
            [str(program), "stdin"],
            input=raw,
            text=True,
            cwd=tmp_path,
            capture_output=True,
            check=True,
            timeout=20,
        )
        summary = dict(row.split("=") for row in p.stdout.splitlines())
        assert float(summary["height_v"]) == pytest.approx(report["metrics"]["height_v"], abs=1e-12)
    for path in (EYES / "split.eye", JLC / "slot.jlc"):
        assert eye_cli(["sections", str(path)]) == 3
        result = capsys.readouterr()
        assert result.out == "" and "reference_gap" in result.err
    assert eye_cli(["sections", str(JLC / "plane.jlc")]) == 2
    assert eye_cli(["solve", str(EYES / "step.eye"), "--native", str(tmp_path / "missing.so")]) == 2
    assert not list(tmp_path.glob("*.csv"))


@pytest.mark.parametrize("options", [[], ["--csv"], ["--matrix"]])
def test_standalone_rejects_invalid_or_truncated_parameter_rows(program, tmp_path, options):
    text = export_sections(EYES / "step.eye")
    last = text.splitlines()[-1].split()
    prefix = text.rsplit("\n", 2)[0] + "\n"
    for malformed in (
        "",
        "other/1",
        text + "0",
        text.rsplit("\n", 2)[0],
        text.replace("3 1 50", "3 3 50"),
        text.replace("3 1 50", "129 1 50"),
        text.replace("3 1 50", "3 -4294967295 50"),
        text.replace(" 70 1 256", " 70 1 65"),
        prefix + " ".join(["12", *last[1:]]),
        prefix + " ".join([*last[:3], "-1", *last[4:]]),
    ):
        p = subprocess.run(
            [str(program), "stdin", *options],
            input=malformed,
            capture_output=True,
            text=True,
            check=False,
            timeout=20,
            cwd=tmp_path,
        )
        assert p.returncode == 2 and not p.stdout
    assert not list(tmp_path.iterdir())
