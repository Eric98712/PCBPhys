"""Compare the C++-only plane API against NumPy at the same frequencies and ports."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import platform
import subprocess
from pathlib import Path

import numpy as np

from pcbphys.contract import digest
from pcbphys.pdn import impedance, load_task, solve
from pcbphys.pdn.analysis import _code_hash
from pcbphys.pdn.sweep import target

ROOT = Path(__file__).resolve().parents[1]
CASES = {"shared": 3001, "cavity": 4001}


def sources():
    folder = ROOT / "native/pdn"
    paths = [
        Path(__file__),
        ROOT / "tools/build_pdn.py",
        *(
            folder / name
            for name in (
                "pcbphys_pdn.cpp",
                "pcbphys_pdn.h",
                "plane_pair.cpp",
                "plane_pair.hpp",
                "adaptive.cpp",
                "adaptive.hpp",
                "example_plane.cpp",
            )
        ),
    ]
    return {p.name: hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest() for p in paths}


def _adaptive(job, raw):
    """Recompute the executable's own grid, including every requested drive/observation."""
    ids = [p.id for p in job.ports]
    table = np.loadtxt(io.BytesIO(raw), delimiter=",", usecols=range(7), skiprows=1)
    table = table.reshape(-1, len(job.probes), 7)
    f = table[:, 0, 0]
    if not (f[0] == job.sweep.start_hz and f[-1] == job.sweep.stop_hz and np.all(np.diff(f) > 0)):
        raise ValueError("Invalid adaptive grid")
    np.testing.assert_equal(table[:, :, 0], np.broadcast_to(f[:, None], table.shape[:2]))
    reference = impedance(job, f)
    separate = solve(job, include_curves=False)
    if not reference.accepted or separate["status"] != "ok":
        raise ArithmeticError("Default solver rejected the adaptive task")
    states = np.array([s.rsplit(",", 1)[-1] for s in raw.decode("ascii").splitlines()[1:]])
    states = states.reshape(table.shape[:2])
    records = []
    for column, (probe, baseline) in enumerate(zip(job.probes, separate["probes"], strict=True)):
        i, j = ids.index(probe.observe), ids.index(probe.drive)
        _, obs, drive, real, imag, bound, goal = table[:, column].T
        np.testing.assert_equal(obs, i)
        np.testing.assert_equal(drive, j)
        z = reference.z_ohm[:, i, j] * 1e3
        delta = reference.truncation_ohm[:, i, j] * 1e3
        np.testing.assert_allclose(goal, target(probe, f), rtol=1e-13)
        np.testing.assert_allclose(real + 1j * imag, z, rtol=1e-9, atol=1e-8)
        np.testing.assert_allclose(bound, delta, rtol=1e-8, atol=1e-8)
        mag = np.abs(z)
        guard = 1e-8 + 1e-9 * np.maximum(mag, goal)
        expected = np.where(
            mag - delta - guard > goal,
            "above",
            np.where(mag + delta + guard < goal, "below", "inconclusive"),
        )
        np.testing.assert_array_equal(states[:, column], expected)
        k, t = np.argmax(mag), np.argmax(mag / goal)
        np.testing.assert_allclose(
            [mag[k], mag[t] / goal[t]], [baseline["peak_mohm"], baseline["worst_ratio"]], rtol=1e-8
        )
        records.append(
            {
                "id": probe.id,
                "drive": probe.drive,
                "observe": probe.observe,
                "peak_mohm": float(mag[k]),
                "peak_hz": float(f[k]),
                "worst_hz": float(f[t]),
                "worst_ratio": float(mag[t] / goal[t]),
                "max_complex_difference_ohm": float(np.max(abs(real + 1j * imag - z))) * 1e-3,
                "matched_limits": {
                    s: int(np.sum(expected == s)) for s in ("above", "below", "inconclusive")
                },
            }
        )
    return {
        "csv_sha256": hashlib.sha256(raw).hexdigest(),
        "frequencies": len(f),
        "entries": int(states.size),
        "probes": records,
    }


def _variants(job, raw):
    recorded = list(csv.DictReader(io.StringIO(raw.decode("ascii"))))
    cases = []
    grid = [(l, c) for l in (0.2, 0.48, 1.2) for c in (60, 100, 140)]
    for row, (esl, nf) in zip(recorded, grid, strict=True):
        if float(row["c2_esl_nh"]) != esl or float(row["c2_nf"]) != nf:
            raise ValueError("Unexpected component scenario")
        d = job.model_dump()
        d["shunts"][2].update(l_nh=esl, c_nf=nf)
        point = impedance(d, [13e6])
        z = abs(point.z_ohm[0, 2, 1]) * 1e3
        radius = point.truncation_ohm[0, 2, 1] * 1e3 + 1e-8 + 1e-9 * max(z, 25)
        state = "above" if z - radius > 25 else ("below" if z + radius < 25 else "inconclusive")
        r = solve(d, include_curves=False)
        p = r["probes"][1]
        if not point.accepted or row["point_limit"] != state or p["verdict"] != row["band_verdict"]:
            raise ArithmeticError("Inconsistent sense-port verdict")
        np.testing.assert_allclose(
            [z, p["peak_hz"], p["peak_mohm"]],
            [float(row[k]) for k in ("z13_mohm", "peak_hz", "peak_mohm")],
            rtol=1e-8,
        )
        cases.append(
            {
                "c_nf": nf,
                "l_nh": esl,
                "task_sha256": r["task_sha256"],
                "at_13mhz_mohm": float(row["z13_mohm"]),
                "point_limit": state,
                "peak_hz": float(row["peak_hz"]),
                "peak_mohm": float(row["peak_mohm"]),
                "verdict": p["verdict"],
                "samples": int(row["points"]),
            }
        )
    return {"csv_sha256": hashlib.sha256(raw).hexdigest(), "sense": cases}


def _compare(program, name):
    job = load_task(ROOT / f"examples/pdn/{name}.pdn")
    n = len(job.ports)
    count = CASES[name]

    def output(option):
        return subprocess.check_output([str(program), name, option], timeout=45).replace(b"\r\n", b"\n")

    raw = output("--matrix")
    points = output("--csv")
    table = np.loadtxt(io.BytesIO(raw), delimiter=",", skiprows=1).reshape(count, n, n, 6)
    f = table[:, 0, 0, 0]
    expected_f = np.linspace(job.sweep.start_hz, job.sweep.stop_hz, count)
    np.testing.assert_allclose(f, expected_f, rtol=1e-14)
    np.testing.assert_equal(table[:, :, :, 0], np.broadcast_to(f[:, None, None], table.shape[:3]))
    np.testing.assert_equal(table[:, :, :, 1], np.broadcast_to(np.arange(n)[:, None], table.shape[:3]))
    np.testing.assert_equal(table[:, :, :, 2], np.broadcast_to(np.arange(n), table.shape[:3]))
    actual = table[:, :, :, 3] + 1j * table[:, :, :, 4]
    bound = table[:, :, :, 5]
    reference = impedance(job, f)
    if not reference.accepted:
        raise ArithmeticError("NumPy matrix failed its numerical checks")
    z = reference.z_ohm
    np.testing.assert_allclose(actual, z, rtol=1e-9, atol=1e-11)
    np.testing.assert_allclose(bound, reference.truncation_ohm, rtol=1e-8, atol=1e-11)
    probe = next(p for p in job.probes if p.observe != p.drive)
    ids = [p.id for p in job.ports]
    i, j = ids.index(probe.observe), ids.index(probe.drive)
    goal = target(probe, f)
    exported = np.loadtxt(io.BytesIO(points), delimiter=",", usecols=range(5), skiprows=1)
    np.testing.assert_allclose(exported[:, 0], f, rtol=1e-14)
    np.testing.assert_allclose(exported[:, 1:4], table[:, i, j, 3:], rtol=1e-14)
    np.testing.assert_allclose(exported[:, 4], goal, rtol=1e-13)
    value = np.abs(z[:, i, j]) * 1e3
    radius = reference.truncation_ohm[:, i, j] * 1e3 + 1e-8 + 1e-9 * np.maximum(goal, value)
    verdict = np.where(
        value - radius > goal, "above", np.where(value + radius < goal, "below", "inconclusive")
    )
    recorded = [line.rsplit(",", 1)[-1] for line in points.decode("ascii").splitlines()[1:]]
    np.testing.assert_array_equal(verdict, recorded)
    peak = int(np.argmax(value))
    worst = int(np.argmax(value / goal))
    return {
        "task_sha256": digest(job.model_dump(mode="json")),
        "matrix_csv_sha256": hashlib.sha256(raw).hexdigest(),
        "transfer_csv_sha256": hashlib.sha256(points).hexdigest(),
        "ports": n,
        "samples": count,
        "entries": int(z.size),
        "max_complex_difference_ohm": float(np.max(abs(actual - z))),
        "max_wrapped_phase_difference_deg": float(np.max(abs(np.angle(actual / z, deg=True)))),
        "max_bound_difference_ohm": float(np.max(abs(bound - reference.truncation_ohm))),
        "drive": probe.drive,
        "observe": probe.observe,
        "peak_hz": float(f[peak]),
        "peak_mohm": float(value[peak]),
        "worst_hz": float(f[worst]),
        "worst_ratio": float(value[worst] / goal[worst]),
        "matched_limits": {k: int(np.sum(verdict == k)) for k in ("below", "above", "inconclusive")},
        "adaptive": _adaptive(job, output("--adaptive-csv")),
        **({"variants": _variants(job, output("--variants"))} if name == "shared" else {}),
    }


def run(program):
    exe = Path(program).resolve(strict=True)
    result = {
        "format": "pcbphys.pdn.standalone/1",
        "scope": "Independent C++17 fixed and adaptive grids, geometry, materials, impedance and sampled limits. Both implementations share a passive plane model. No continuous-band claim or hardware measurements.",
        "system": platform.system(),
        "machine": platform.machine(),
        "numpy": np.__version__,
        "python": platform.python_version(),
        "code_sha256": _code_hash(),
        "source_sha256": sources(),
        "binary_sha256": hashlib.sha256(exe.read_bytes()).hexdigest(),
        "cases": {case: _compare(exe, case) for case in CASES},
    }
    result["result_sha256"] = digest(result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--program", required=True, type=Path, help="Locally built, trusted pdn_example executable"
    )
    parser.add_argument("--out", type=Path, help="Optional path to a new JSON file")
    args = parser.parse_args()
    path = args.out
    if path and (
        path.suffix.lower() != ".json"
        or path.exists()
        or path.resolve().is_relative_to(ROOT / "examples")
    ):
        parser.error("Use a new detached JSON file")
    text = json.dumps(run(args.program), indent=2, allow_nan=False) + "\n"
    if path:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("x", encoding="utf-8", newline="\n") as stream:
            stream.write(text)
    else:
        print(text, end="")
