"""Compare the C++-only plane API against NumPy at the same frequencies and ports."""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import platform
import subprocess
from pathlib import Path

import numpy as np

from pcbphys.contract import digest
from pcbphys.pdn import impedance, load_task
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
                "example_plane.cpp",
            )
        ),
    ]
    return {p.name: hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest() for p in paths}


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
    }


def run(program):
    exe = Path(program).resolve(strict=True)
    result = {
        "format": "pcbphys.pdn.standalone/1",
        "scope": "C++17 geometry, materials, impedance and pointwise limits. Both implementations share a passive plane model. No continuous-band claim or hardware measurements.",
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
