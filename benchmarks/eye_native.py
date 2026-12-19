"""Cross-check native PRBS7, complex S matrices and the standalone channel executable."""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import platform
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter_ns
from types import SimpleNamespace

import numpy as np
from scipy.signal import max_len_seq
from scipy.special import ndtr, ndtri

from benchmarks.external import eye_spice
from pcbphys import eye, jlceda
from pcbphys.contract import digest
from pcbphys.eye import analysis
from pcbphys.eye.native import NativeEye
from pcbphys.eye.sections import export_sections
from pcbphys.eye.signal import UnresolvedEye, make_drive
from pcbphys.si.analysis import _cached, prepare
from pcbphys.si.network import Line, distributed, modal_network, single_ended
from pcbphys.si.schema import Lossless

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
EYES = ("control", "step", "surface-4", "buried-6", "lossy", "closed", "split", "buried-6-gap")
JLC = ("control", "step", "pair", "slot")
BUILTIN = ("step", "buried-6", "lossy", "closed")
TIMED = ("step", "surface-4", "buried-6", "lossy")
THREADS = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")


def sources():
    names = [
        "tools/build_si.py",
        "benchmarks/eye_native.py",
        *(
            "native/si/" + name
            for name in (
                "channel.cpp",
                "channel.hpp",
                "eye.cpp",
                "period.cpp",
                "period.hpp",
                "api.cpp",
                "pcbphys_si.h",
                "example.cpp",
                "CMakeLists.txt",
                "test_api.c",
                "test_channel.cpp",
            )
        ),
    ]
    return {
        k: hashlib.sha256((ROOT / k).read_bytes().replace(b"\r\n", b"\n")).hexdigest() for k in names
    }


def fixtures():
    for name in EYES:
        yield "eye/" + name, EXAMPLES / "eye" / (name + ".eye")
    for name in JLC:
        yield "jlceda/" + name, EXAMPLES / "jlceda" / (name + ".jlc")


def _same(a, b, label):
    if a != b:
        raise ValueError(f"SI mismatch: {label}")


def _delta(a, b, atol=2e-11):
    a, b = np.asarray(a), np.asarray(b)
    np.testing.assert_allclose(a, b, rtol=0, atol=atol, equal_nan=False, strict=True)
    return float(np.max(abs(a - b)))


def _match(a, b, label="report"):
    if isinstance(a, dict):
        _same(a.keys(), b.keys(), label)
        for k in a:
            _match(a[k], b[k], label + "." + k)
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            _match(x, y, label)
    elif isinstance(a, float):
        np.testing.assert_allclose(a, b, rtol=2e-12, atol=2e-11, err_msg=label, equal_nan=False)
    else:
        _same(a, b, label)


def _run(program, name, option, prepared):
    process = subprocess.run(
        [str(program), name, option], input=prepared, capture_output=True, timeout=45, check=True
    )
    return np.loadtxt(io.BytesIO(process.stdout), skiprows=1, delimiter=",")


def standalone(program, path, job, wave, matrix):
    """Reproduce the period and all physical port entries via independent C++ process."""
    raw = export_sections(path).encode("ascii")

    def check(name, payload):
        table = _run(program, name, "--csv", payload)
        expected = np.arange(len(wave["waveform_v"])) * wave["dt_ps"]
        np.testing.assert_allclose(table[:, 0], expected, rtol=1e-14, atol=0)
        result = {"voltage_max_abs_v": _delta(table[:, 1], wave["waveform_v"])}
        table = _run(program, name, "--matrix", payload)
        f = make_drive(job).frequency_hz
        ports = 2 * job.channel.lines
        np.testing.assert_array_equal(table[:, 0], np.repeat(f, ports**2))
        np.testing.assert_array_equal(table[:, 1], np.tile(np.repeat(np.arange(ports), ports), len(f)))
        np.testing.assert_array_equal(table[:, 2], np.tile(np.arange(ports), len(f) * ports))
        result["complex_max_abs"] = _delta(
            (table[:, 3] + 1j * table[:, 4]).reshape(matrix.shape), matrix
        )
        return result

    result = {
        "sections_sha256": hashlib.sha256(raw).hexdigest(),
        "matrix_entries": matrix.size,
        "samples": len(wave["waveform_v"]),
        "stdin": check("stdin", raw),
    }
    if path.suffix == ".eye" and path.stem in BUILTIN:
        result["builtin"] = check(path.stem, None)
    return result


def compare(path, native, program=None):
    solve = jlceda.solve_file if path.suffix == ".jlc" else eye.solve_file
    a, b = solve(path), solve(path, solver=native)
    for key in (
        "status",
        "verdict",
        "markers",
        "quality",
        "metrics",
        "checks",
        "metric_changes",
        "sections",
        "observation",
        "geometry",
    ):
        _match(a.get(key), b.get(key), key)
    record = {
        "file_sha256": hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
        "board_sha256": b.get("board", b.get("geometry", {})).get("board_sha256"),
        "status": b["status"],
        "verdict": b["verdict"],
        "markers": len(b["markers"]),
        "checks": len(b.get("checks", [])),
    }
    if b["status"] == "abstain":
        try:
            export_sections(path)
        except UnresolvedEye as exc:
            reason = b["reason"] if "reason" in b else b["quality"]["reasons"][0]
            _same(exc.code, reason, "section exclusion")
            _same(reason, "reference_gap", "board exclusion")
            record["reason"] = reason
            return record
        raise ValueError("Unsupported board produced C++ section input")
    _same(b["provenance"]["backend"], native.backend, "native provenance")
    _same(a["eye"]["bits"], b["eye"]["bits"], "bit order")
    job = eye.EyeTask.model_validate(a["specification"])
    model = prepare(job.channel, analysis.geometry(job.channel, path.parent))
    f = make_drive(job).frequency_hz
    modes = model.job
    errors = []
    for group in (model.lines, model.coarse, model.small_domain):
        target = single_ended(modal_network(group, f, modes.reference_ohm, modes.loss))
        actual = native.network(group, f, modes.reference_ohm, modes.loss)
        errors.append(_delta(actual, target))
        if group is model.lines:
            nominal = target
    record.update(
        input_sha256=b["provenance"]["input_sha256"],
        mode=b["mode"],
        height_v=b["metrics"]["height_v"],
        width_ui=b["metrics"]["width_ui"],
        height_delta_v=abs(b["metrics"]["height_v"] - a["metrics"]["height_v"]),
        width_delta_ui=abs(b["metrics"]["width_ui"] - a["metrics"]["width_ui"]),
        ports=2 * modes.lines,
        frequencies=len(f),
        matrix_entries=3 * nominal.size,
        complex_max_abs=max(errors),
        samples=len(b["eye"]["waveform_v"]),
        voltage_max_abs_v=_delta(a["eye"]["waveform_v"], b["eye"]["waveform_v"]),
    )
    if program:
        record["standalone"] = standalone(program, path, job, a["eye"], nominal)
    return record


def echoes(native):
    """Integrate rectangular pulses in time and sum repeated reflections at both terminations."""
    job = eye.load_task(EXAMPLES / "eye/step.eye")
    pattern = max_len_seq(7, taps=[6])[0]
    plan = native.plan(job)
    t = np.arange(len(pattern) * plan.samples_per_ui) / plan.samples_per_ui
    sigma = job.channel.edge.rise_ps / (job.ui_ps * 2 * ndtri(0.9))
    delay_ps = 283.967
    answers = []
    for z in (32.0, 50.0, 95.0):
        length = 42.57
        per_m = delay_ps * 1e-9 / length
        cap = np.array([per_m / z])
        lines = [Line(length, 0.35, 0.035, cap, cap, np.array([per_m * z]))]
        model = SimpleNamespace(job=job.channel, lines=lines, coarse=lines, small_domain=lines)
        values = native.waveforms(job, model, plan, {})[0]
        gamma = (z - 50) / (z + 50)
        expected = np.zeros_like(t)
        for k in range(14):
            x = t - 2 * k * delay_ps / job.ui_ps
            base = np.floor(x).astype(int)
            for shift in range(-3, 4):
                idx = base + shift
                step = ndtr((x - idx) / sigma) - ndtr((x - idx - 1) / sigma)
                expected += (1 - gamma**2) * gamma ** (2 * k) * (pattern[idx % 127] - 0.5) * step
        err = _delta(values, expected, 3e-8)
        answers.append({"ohm": z, "samples": len(t), "max_abs_v": err, "tail_v": plan.tail_abs})
    return answers


def _abcd(lines, f, ref, loss):
    """Independent short-line ABCD cascade, with the same specified material law."""
    n = len(lines[0].cm)
    a = d = np.ones((len(f), n), dtype=complex)
    b = c = np.zeros_like(a)
    for line in lines:
        z, y, _, _ = distributed(line, f, loss)
        length = line.length_mm * 1e-3
        g = length * np.sqrt(z * y)
        diag = np.cosh(g)
        factor = np.divide(np.sinh(g), g, out=np.ones_like(g), where=g != 0) * length
        u = z * factor / ref
        v = y * factor * ref
        a, b, c, d = a * diag + b * v, a * u + b * diag, c * diag + d * v, c * u + d * diag
    den = a + b + c + d
    return single_ended(((a + b - c - d) / den, 2 / den, (-a + b - c + d) / den))


def stress(native):
    f = np.r_[0, 1e-7, 1e-3, np.geomspace(1, 40e9, 62)]
    rng = np.random.default_rng(731)
    copper = eye.load_task(EXAMPLES / "eye/lossy.eye").channel.loss

    def inputs():
        for modes in (1, 2):
            for loss in (Lossless(model="lossless"), copper, copper.model_copy(update={"faces": 2})):
                for n in (1, 2, 3, 7, 16, 32, 64, 128):
                    lines = []
                    for _ in range(n):
                        z = rng.uniform(38, 67, modes)
                        speed = rng.uniform(5, 6.8, modes) * 1e-9
                        cap = speed / z
                        lines.append(
                            Line(float(rng.uniform(0.1, 3)), 0.25, 0.035, cap, cap * 0.85, speed * z)
                        )
                    yield lines, loss

    def check(item):
        lines, loss = item
        ref = single_ended(modal_network(lines, f, 50, loss))
        cpp = native.network(lines, f, 50, loss)
        back = native.network(lines[::-1], f, 50, loss)
        ports = cpp.shape[1]
        swapped = np.roll(back, (ports // 2, ports // 2), axis=(1, 2))
        return {
            "entries": cpp.size,
            "reference": _delta(cpp, ref, 1e-9),
            "abcd": _delta(cpp, _abcd(lines, f, 50, loss), 1e-9),
            "reverse": _delta(cpp, swapped, 1e-9),
        }

    cases = list(inputs())
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(check, cases))
    return {
        "cases": len(rows),
        "threads": 4,
        "frequencies": len(f),
        "matrix_entries": sum(r["entries"] for r in rows),
        "max_abs": {k: max(r[k] for r in rows) for k in ("reference", "abcd", "reverse")},
    }


def spice(library, native):
    engine = eye_spice.Engine(library)
    cases = {}
    for name in eye_spice.CASES:
        report = eye.solve_file(EXAMPLES / "eye" / (name + ".eye"), solver=native)
        levels = [eye_spice.run_level(engine, report, n) for n in eye_spice.LEVELS]
        eye_spice.check_levels(levels)
        cases[name] = levels
    return {
        "library_sha256": engine.sha,
        "version": engine.version,
        "cases": cases,
        "scope": "Independent PWL source and transient. Uses shared lossless section impedances and delays, one odd-mode line for the pair. No field or board measurement.",
    }


def _timing(count, trial, before=None):
    results = {"python": [], "native": []}
    for i in range(count):
        pair = {}
        for kind in ("python", "native") if i % 2 == 0 else ("native", "python"):
            if before:
                before()
            start = perf_counter_ns()
            pair[kind] = trial(i, kind == "native")
            results[kind].append((perf_counter_ns() - start) * 1e-6)
        # Verify every varied input after stopping both clocks.
        for key in ("status", "verdict", "checks", "markers", "observation", "metrics"):
            _match(pair["python"].get(key), pair["native"].get(key), key)
    row = {"trials": count}
    for name, values in results.items():
        row[name + "_ms"] = values
        row[name + "_median_ms"] = float(np.median(values))
        row[name + "_p95_ms"] = float(np.percentile(values, 95))
    row["median_speedup"] = row["python_median_ms"] / row["native_median_ms"]
    return row


def latency(native, name, trials):
    path = EXAMPLES / "eye" / (name + ".eye")
    job = eye.load_task(path)
    jobs = [
        job.model_copy(update={"bitrate_bps": job.bitrate_bps * (0.95 + 0.1 * i / (trials - 1))})
        for i in range(trials)
    ]

    def reset():
        analysis.clear_geometry_cache()
        _cached.cache_clear()

    def summary(i, use_library):
        report = eye.solve(
            jobs[i], base_dir=path.parent, include_waveform=False, solver=native if use_library else None
        )
        _same(report["status"], "ok", "timed task")
        return report

    indices = np.linspace(0, trials - 1, min(trials, 21), dtype=int)
    cold = _timing(len(indices), lambda i, backend: summary(indices[i], backend), reset)
    cold["rates_bps"] = [jobs[i].bitrate_bps for i in indices]
    model = prepare(job.channel, analysis.geometry(job.channel, path.parent))

    def prepared(i, use_library):
        task = jobs[i]
        checks = {}
        drive = native.plan(task) if use_library else make_drive(task)
        solve = native.waveforms if use_library else analysis._waveforms
        _, metrics, _ = solve(task, model, drive, checks)
        issues = []
        analysis._assess(model.job, drive, checks, issues)
        _same(issues, [], "timed quality gates")
        return {"metrics": metrics}

    for i in (0, trials // 2, trials - 1):
        for backend in (False, True):
            summary(i, backend)
            prepared(i, backend)
    return {
        "case": name,
        "cold_summary": cold,
        "prepared": _timing(trials, prepared),
        "warm_summary": _timing(trials, summary),
        "varying_rates_bps": [j.bitrate_bps for j in jobs],
    }


def run(library, program, spice_library=None, trials=31):
    if not 5 <= trials <= 1001:
        raise ValueError("Choose 5 to 1001 timing trials")
    native = NativeEye(library)
    program = program.resolve(strict=True)
    cases = {name: compare(path, native, program) for name, path in fixtures()}
    body = {
        "format": "pcbphys.eye.native/1",
        "scope": "Synthetic matched channels and line-level inputs. No device or board measurements.",
        "hardware_validation": "not_established",
        "source_sha256": sources(),
        "code_sha256": analysis.eye_code_hash(),
        "jlceda_sha256": jlceda._code_hash(),
        "native": native.backend,
        "program_sha256": hashlib.sha256(program.read_bytes()).hexdigest(),
        "system": platform.system(),
        "machine": platform.machine(),
        "python": platform.python_version(),
        "threads": {name: os.getenv(name) for name in THREADS},
        "cases": cases,
        "totals": {
            k: sum(c.get(k, 0) for c in cases.values())
            for k in ("matrix_entries", "samples", "checks", "markers")
        },
        "line_stress": stress(native),
        "pulse_echoes": echoes(native),
        "ngspice": spice(spice_library, native) if spice_library else None,
        "method": "Paired, alternating calls with varying bit rate. Prepared includes pattern, three cascades, four inverse transforms, six measurements and numerical gates. Summary includes board reads if applicable, geometry, field solve or cache lookup and result digest. Cold resets both Python caches with imports and native library already loaded. No process start, plotting or full-waveform JSON.",
        "timing": [latency(native, name, trials) for name in TIMED],
    }
    return {**body, "result_sha256": digest(body)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", required=True, type=Path, help="Locally built SI shared library")
    parser.add_argument("--program", required=True, type=Path, help="Standalone si_example executable")
    parser.add_argument("--ngspice", type=Path, help="Also run nine independent circuit transients")
    parser.add_argument("--trials", type=int, default=31)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.out and (
        args.out.suffix.lower() != ".json"
        or args.out.exists()
        or args.out.resolve().is_relative_to(EXAMPLES)
    ):
        parser.error("Choose a new detached JSON file outside examples")
    data = run(args.library, args.program, args.ngspice, args.trials)
    content = json.dumps(data, ensure_ascii=False, allow_nan=False, sort_keys=True, indent=2) + "\n"
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("x", encoding="utf-8", newline="\n") as f:
            f.write(content)
    else:
        print(content, end="")
