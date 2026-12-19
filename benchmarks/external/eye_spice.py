"""Check a repeated PRBS7 transient with ngspice T lines and an independent PWL driver.

The two engines share the extracted lossless impedance and time of flight. Neither
the PCBPhys harmonics nor its receive waveform are used to drive the SPICE circuit.
Run this module from a source checkout with --library pointing to shared ngspice.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from benchmarks.external.si_spice import Engine
from scipy.signal import max_len_seq
from scipy.special import ndtr, ndtri

from pcbphys.contract import digest
from pcbphys.eye import solve_file
from pcbphys.eye.analysis import eye_code_hash

ROOT = Path(__file__).resolve().parents[2]
CASES = ("control", "step", "buried-6")
LEVELS = (64, 128, 256)
PREFIX_UI = 24
PERIOD_UI = 127
OUT = ROOT / "artifacts/eye/reference.json"


def _source(job: dict, samples: int):
    """Sample exact integrals of individual rectangular bits under Gaussian smoothing."""
    ui_ps = 1e12 / job["bitrate_bps"]
    edge = job["channel"]["edge"]
    sigma_ui = edge["rise_ps"] / ui_ps / (2 * ndtri(0.9))
    bits = max_len_seq(7, taps=[6])[0]
    t = np.arange((PREFIX_UI + 2 * PERIOD_UI + 6) * samples + 1) / samples
    k = np.floor(t).astype(int)
    value = np.zeros_like(t)
    radius = math.ceil(10 * sigma_ui + 1)
    for m in range(-radius, radius + 1):
        u = t - k - m
        weight = ndtr(u / sigma_ui) - ndtr((u - 1) / sigma_ui)
        value += (bits[(k + m - PREFIX_UI) % PERIOD_UI] - 0.5) * weight
    # The Thevenin generator drives a matched series resistance.
    return t * ui_ps, value * (2 * edge["incident_v"]), bits


def deck(report: dict, samples: int):
    job = report["specification"]
    if report["status"] != "ok" or job["channel"]["loss"]["model"] != "lossless":
        raise ValueError("Use an accepted lossless channel")
    if samples not in LEVELS:
        raise ValueError("Use a supported PWL resolution")
    times, volts, bits = _source(job, samples)
    if not np.array_equal(bits, report["eye"]["bits"]):
        raise ArithmeticError("Unexpected PRBS orientation")
    pairs = [f"{a * 1e-12:.14g} {v:.14g}" for a, v in zip(times, volts, strict=True)]
    lines = [
        "PCBPhys matched PRBS7 transient",
        ".option reltol=1e-7 abstol=1e-12 vntol=1e-9 method=trap trtol=2",
        "Vsrc drive 0 PWL(",
    ]
    lines.extend("+ " + " ".join(pairs[i : i + 32]) for i in range(0, len(pairs), 32))
    lines.append("+ )")
    zref = report["reference_impedance_ohm"]
    lines.append(f"Rsrc drive a0 {zref:.14g}")
    for i, row in enumerate(report["sections"]):
        z, td = row["nominal_impedance_ohm"], row["flight_ps"] * 1e-12
        lines.append(f"T{i} a{i} 0 a{i + 1} 0 Z0={z:.14g} TD={td:.14g}")
    node = "a" + str(len(report["sections"]))
    dt = times[1] * 1e-12
    lines.extend(
        [
            f"Rload {node} 0 {zref:.14g}",
            f".save v(drive) v({node})",
            f".tran {dt:.14g} {times[-1] * 1e-12:.14g} 0 {dt:.14g}",
            ".end",
        ]
    )
    return "\n".join(lines) + "\n", ["drive", node]


def _metrics(bits, waveform):
    """Find limits per bit then intersect them. Only open eyes are used as fixtures."""
    n = len(waveform) // len(bits)
    mid = n // 2
    centres = waveform[mid::n]
    labelled = np.asarray(bits, dtype=bool)
    high, low = centres[labelled].min(), centres[~labelled].max()
    if not high > 0 > low:
        raise ArithmeticError("Unexpected closed reference eye")
    width = 0.0
    for step in (-1, 1):
        openings = []
        for i, bit in enumerate(bits):
            start = i * n + mid
            v = waveform[(start + step * np.arange(mid + 1)) % len(waveform)]
            q = np.flatnonzero(v <= 0 if bit else v >= 0)
            if len(q):
                end = q[0]
                fraction = abs(v[end - 1]) / abs(v[end] - v[end - 1])
                openings.append((end - 1 + fraction) / n)
            else:
                openings.append(0.5)
        width += min(openings)
    return {"height_v": float(high - low), "width_ui": float(width)}


def run_level(engine, report: dict, samples: int) -> dict:
    text, nodes = deck(report, samples)
    t, native = engine.run(text, nodes)
    eye = report["eye"]
    target = np.array(eye["waveform_v"])
    instants = np.arange(len(target)) * eye["dt_ps"] + eye["advance_ps"]
    windows = instants[None, :] + np.array([[PREFIX_UI], [PREFIX_UI + PERIOD_UI]]) * eye["ui_ps"]
    if windows.min() < t[0] or windows.max() > t[-1]:
        raise ArithmeticError("Transient does not cover two complete receive periods")
    first, second = np.interp(windows, t, native[1])
    delta = second - target
    metrics = _metrics(eye["bits"], second)
    return {
        "pwl_samples_per_ui": samples,
        "netlist_sha256": hashlib.sha256(text.encode("ascii")).hexdigest(),
        "native_samples": len(t),
        "receive_samples_per_period": len(target),
        "repeat_max_abs_v": float(np.max(abs(first - second))),
        "max_abs_difference_v": float(np.max(abs(delta))),
        "rms_difference_v": float(np.sqrt(np.mean(delta**2))),
        "ngspice": metrics,
        "height_difference_v": abs(metrics["height_v"] - report["metrics"]["height_v"]),
        "width_difference_ui": abs(metrics["width_ui"] - report["metrics"]["width_ui"]),
    }


def check_levels(levels: list[dict]) -> None:
    if [r["pwl_samples_per_ui"] for r in levels] != list(LEVELS):
        raise ArithmeticError("Incomplete PWL refinement")
    a, b, c = (r["max_abs_difference_v"] for r in levels)
    final = levels[-1]
    if (
        not a > b > c
        or c > 5e-5
        or final["height_difference_v"] > 1e-4
        or final["width_difference_ui"] > 1e-4
        or final["repeat_max_abs_v"] > 5e-5
    ):
        raise ArithmeticError(f"Unresolved transient: {levels}")


def benchmark(library: Path) -> dict:
    engine = Engine(library)
    cases = {}
    for name in CASES:
        report = solve_file(ROOT / "examples/eye" / (name + ".eye"))
        levels = [run_level(engine, report, n) for n in LEVELS]
        check_levels(levels)
        cases[name] = {
            "task_sha256": report["provenance"]["input_sha256"],
            "board_sha256": report["geometry"]["board_sha256"],
            "mode": report["mode"],
            "pcbphys": {key: report["metrics"][key] for key in ("height_v", "width_ui")},
            "levels": levels,
        }
    body = {
        "format": "pcbphys.eye.ngspice/1",
        "scope": (
            "Independent PRBS7 pulse integral and ngspice T-line transient with shared nominal impedances "
            "and delays. The pair uses a single odd-mode equivalent. No independent field extraction, "
            "lossy-line check, device model or board measurement."
        ),
        "ngspice": engine.version,
        "library_sha256": engine.sha,
        "spinit_missing_warning": engine.no_spinit,
        "solver_code_sha256": eye_code_hash(),
        "driver_sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
        "engine_sha256": hashlib.sha256(
            Path(__file__).with_name("si_spice.py").read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest(),
        "warmup_ui": PREFIX_UI,
        "periods_after_warmup": 2,
        "cases": cases,
    }
    return {**body, "result_sha256": digest(body)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", required=True, type=Path, help="Installed ngspice shared library")
    parser.add_argument("--save", action="store_true", help="Refresh artifacts/eye/reference.json")
    args = parser.parse_args()
    data = benchmark(args.library)
    output = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if args.save:
        OUT.parent.mkdir(parents=True, exist_ok=True)
        if (
            OUT.is_symlink()
            or OUT.resolve().parent != ROOT / "artifacts/eye"
            or (OUT.exists() and OUT.stat().st_nlink != 1)
        ):
            raise ValueError("Expected a regular local reference file")
        OUT.write_text(output, encoding="utf-8", newline="\n")
    else:
        print(output, end="")
