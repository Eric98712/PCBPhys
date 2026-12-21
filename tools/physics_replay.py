"""Rebuild the read-only examples, hardware references and numerical comparisons for 0.7."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from hashlib import sha256
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
from benchmarks import (
    board07,
    calibration_reference,
    core_meta,
    magnetic_reference,
    planes_reference,
    thermal_reference,
)
from benchmarks.external import return_spice

from pcbphys import board, physics, planes
from pcbphys.board.report import render_html
from pcbphys.contract import decode, digest
from pcbphys.core import NativeCore, backend
from pcbphys.devices.fit import fit_series_rlc
from pcbphys.review import emit

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
DEST = ROOT / "artifacts/physics"
SAMPLES = (
    "board/mixed.json",
    "board/via.json",
    "board/kicad.json",
    "planes/polygon.json",
    "planes/rectangle.json",
    "planes/sensitivity.json",
    "thermal/plate.thermal",
    "thermal/hotspot.thermal",
    "thermal/electrothermal.thermal",
    "thermal/kicad-via.thermal",
    "thermal/supply-4.thermal",
    "thermal/supply-6.thermal",
    "bounce/shared.json",
    "emi/return.json",
    "devices/decap.json",
    "devices/shunt.json",
    "calibration/windings.json",
)
EXTRA = (
    "board/magnetic.json",
    "board/magnetic-via.json",
    "board/magnetic-six.json",
    "physics.jsonl",
    "board/assembly/Tree.epcb2",
    "board/assembly/tree.json",
    "board/assembly/via-route.json",
    "multilayer/boards/barrel-6-far.kicad_pcb",
    "board/Mixed.epcb2",
    "board/Via.epcb2",
    "devices/reference.s1p",
    "multilayer/boards/surface-4.kicad_pcb",
    "kicad/dc_via.kicad_pcb",
    "multilayer/boards/supply-4.kicad_pcb",
    "multilayer/boards/supply-6.kicad_pcb",
    "pdn/cavity.pdn",
)
DRIVERS = (
    "tools/physics_replay.py",
    "benchmarks/board07.py",
    "benchmarks/magnetic_reference.py",
    "benchmarks/planes_reference.py",
    "benchmarks/thermal_reference.py",
    "benchmarks/calibration_reference.py",
    "benchmarks/external/return_spice.py",
    "benchmarks/external/route_spice.py",
    "benchmarks/external/si_spice.py",
    "benchmarks/windings.py",
    "validation/rf.py",
)
FILES = ("mixed.json", "mixed.html", "mixed.s2p", "kicad.s4p", "responses.jsonl", "reference.json")


def fingerprints():
    return {
        "examples": {k: sha256((EX / k).read_bytes()).hexdigest() for k in (*SAMPLES, *EXTRA)},
        "drivers": {k: core_meta.code(ROOT / k) for k in DRIVERS},
        "native": core_meta.sources(),
        "physics": physics.code_hash(),
    }


def fit_example():
    return fit_series_rlc(
        (EX / "devices/reference.s1p").read_bytes(),
        identifier="sample.fit",
        revision="1",
        source="Synthetic analytic impedance",
        origin="illustrative",
        package="sample",
        reference_plane="mounted_port",
        temperature_c=20,
        bias_v=0,
    )


def _batch():
    return [
        physics.evaluate(decode(line), root=EX)
        for line in (EX / "physics.jsonl").read_bytes().splitlines()
    ]


def _fast():
    """Collect raw times for matrix-only calls after one warmup. Never cache full responses."""
    task = planes.load_task(EX / "planes/polygon.json")
    hz = [1e6, 13e6, 30e6]
    response = planes.impedance(task, hz)
    elapsed = []
    for _ in range(31):
        start = perf_counter()
        fresh = planes.impedance(task, hz)
        elapsed.append(1000 * (perf_counter() - start))
        np.testing.assert_allclose(fresh.z_ohm, response.z_ohm, rtol=1e-12)
    return {
        "frequencies_hz": hz,
        "shape": list(response.z_ohm.shape),
        "runtime_ms": elapsed,
        "median_ms": median(elapsed),
        "p95_ms": float(np.percentile(elapsed, 95)),
        "scope": "three specified frequencies, reused geometry, no sweep or verdict",
    }


def _file_sha(folder):
    return {k: sha256((folder / k).read_bytes()).hexdigest() for k in FILES if k != "reference.json"}


def run(core, ngspice, folder):
    start = fingerprints()
    print("Rectangular conductors, barrels and 2/4/6-layer magnetic checks", flush=True)
    magnetic = magnetic_reference.run(core)
    with backend(None):
        print("Published grouped holdouts and VNA", flush=True)
        hardware = calibration_reference.run()
        print("Python reference, board checks", flush=True)
        board_ref = board07.run(mline=True)
        print("Python reference, 2/4/6-layer steady thermal checks", flush=True)
        heat_ref = thermal_reference.run(multilayer=True)
        fast_ref = _fast()
    with core.activate():
        print("Native board checks and detached views", flush=True)
        board_cpp = board07.run(mline=True)
        mixed = board.solve_file(EX / "board/mixed.json")
        kicad = board.solve_file(EX / "board/kicad.json")
        emit(mixed, folder / "mixed.json", folder / "mixed.html", render_html)
        board.write_touchstone(mixed, folder / "mixed.s2p")
        board.write_touchstone(kicad, folder / "kicad.s4p")
        print("Native polygon and sensitivity checks", flush=True)
        poly = planes_reference.check()
        fast_cpp = _fast()
        print("Native 2/4/6-layer steady thermal checks", flush=True)
        heat_cpp = thermal_reference.run(multilayer=True)
        print("Independent ngspice and prescribed-current checks", flush=True)
        transient = return_spice.run(ngspice)
        batch = _batch()
    # ngspice keeps process-wide callbacks. Use a fresh process for AC excitation.
    print("Two directions of AC excitation on the four- and six-layer fixtures", flush=True)
    subprocess.run(
        [
            sys.executable,
            "-m",
            "benchmarks.external.route_spice",
            "--ngspice",
            ngspice.resolve(strict=True),
            "--core",
            core.path,
            "-o",
            (folder / "routes.json").resolve(),
        ],
        check=True,
        cwd=ROOT,
    )
    routes = decode((folder / "routes.json").read_bytes())
    if start != fingerprints():
        raise ValueError("Replay source changed while the numerical checks were running")
    if any(r["status"] != "ok" for r in batch):
        raise ArithmeticError("Unexpected rejection of an example request")
    (folder / "responses.jsonl").write_text(
        "".join(
            json.dumps(row, separators=(",", ":"), ensure_ascii=False, allow_nan=False) + "\n"
            for row in batch
        ),
        encoding="utf8",
        newline="\n",
    )
    result = {
        "format": "pcbphys.physics.reference/1",
        "scope": "numerical_comparisons_and_published_holdouts",
        "backend": core.identity,
        "fingerprints": start,
        "board": {"reference": board_ref, "cpp17": board_cpp},
        "planes": poly,
        "selected_frequencies": {"reference": fast_ref, "cpp17": fast_cpp},
        "thermal": {"reference": heat_ref, "cpp17": heat_cpp},
        "transients": transient,
        "routes": routes,
        "magnetic": magnetic,
        "devices": fit_example(),
        "hardware": hardware,
        "outputs": _file_sha(folder),
    }
    result["result_sha256"] = digest(result)
    emit(result, folder / "reference.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", type=Path, required=True)
    parser.add_argument("--ngspice", type=Path, required=True)
    opts = parser.parse_args()
    if DEST.is_symlink() or not DEST.resolve().is_relative_to(ROOT):
        raise ValueError("Unexpected physics report directory")
    DEST.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=DEST) as tmp:
        folder = Path(tmp)
        run(NativeCore(opts.core), opts.ngspice, folder)
        for k in FILES:
            (folder / k).replace(DEST / k)
    print("Wrote", len(FILES), "physics evidence files")


if __name__ == "__main__":
    main()
