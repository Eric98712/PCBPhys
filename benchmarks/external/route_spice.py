"""Independent two-direction AC decks for two fixed routing fixtures.

Only Z0 and delay per mm come from the tested cross-section. The branch, pad,
via and trace lengths in the independent circuit are prescribed from the drawings.
No simulated waveform or S matrix is used as a source.
"""

from __future__ import annotations

import argparse
import ctypes as ct
from contextlib import nullcontext
from hashlib import sha256
from pathlib import Path

import numpy as np
from benchmarks.external.si_spice import Engine

from pcbphys import board
from pcbphys.contract import digest
from pcbphys.core import NativeCore
from pcbphys.review import check_outputs, emit

EX = Path(__file__).resolve().parents[2] / "examples/board/assembly"


def _complex(engine, name):
    handle = engine.lib.ngGet_Vec_Info(name.encode("ascii"))
    if not handle or handle.contents.length != 200:
        raise RuntimeError("Missing ngspice AC vector " + name)
    v = handle.contents
    if v.complex:
        buf = ct.cast(v.complex, ct.POINTER(ct.c_double))
        return np.ctypeslib.as_array(buf, shape=(2 * v.length,)).view(np.complex128).copy()
    if v.data:
        return np.ctypeslib.as_array(v.data, shape=(v.length,)).copy()
    raise RuntimeError("Empty ngspice AC vector")


def _run(engine, netlist):
    engine._messages.clear()
    lines = [x.encode("ascii") for x in netlist.splitlines()]
    deck = (ct.c_char_p * (len(lines) + 1))(*lines, None)
    engine._check(engine.lib.ngSpice_Circ(deck))
    try:
        engine._check(engine.lib.ngSpice_Command(b"run"))
        hz = _complex(engine, "frequency")
        np.testing.assert_allclose(hz, np.arange(1, 201) * 5e6, rtol=1e-11, atol=1e-9)
        return np.column_stack([_complex(engine, "v(p1)"), _complex(engine, "v(p2)")])
    finally:
        engine._check(engine.lib.ngSpice_Command(b"destroy all"))
        engine._check(engine.lib.ngSpice_Command(b"remcirc"))


def _deck(stem, port, z0, ps_mm):
    parts = [
        f"Independent {stem} AC check with unit incident voltage",
        "Vdrive src 0 DC 0 AC 2",
        f"Rdrive src p{port} 50",
        f"Rterm p{3 - port} 0 50",
    ]
    if stem == "tree":
        # Top: 450 mil to the tee, then 500 + 260 mil to the signal via.
        # Side arm has an RC tap at half length and an open end. Bottom: 850 mil.
        spans = [
            ("p1", "tap", 11.43),
            ("tap", "up", 19.304),
            ("tap", "load", 8.89),
            ("load", "tip", 8.89),
            ("down", "p2", 21.59),
        ]
        parts.extend(["Rtap load 0 1000", "Ctap load 0 4.7p"])
    else:
        spans = [("p1", "up", 15), ("down", "p2", 15)]
    for i, (a, b, length) in enumerate(spans):
        parts.append(f"T{i} {a} 0 {b} 0 Z0={z0:.17g} TD={ps_mm * length * 1e-12:.17g}")
    parts.extend(
        [
            "C1 up 0 .25p",
            "Rvia up mid .002",
            "Lvia mid down 1.1n",
            "C2 down 0 .25p",
            ".save v(p1) v(p2)",
            ".ac lin 200 5meg 1g",
            ".end",
        ]
    )
    return "\n".join(parts) + "\n"


def check(engine, stem):
    r = board.solve_file(EX / (stem + ".json"))
    item = r["analyses"]["path"]
    c = item["result"]["circuit"]
    if item["status"] != "ok" or not c["quality"]["passed"]:
        raise ValueError("Fixture not accepted")
    lines = [e for e in c["links"].values() if e["kind"] == "line"]
    z0 = lines[0]["z0_ohm"]
    ps_mm = lines[0]["flight_ps"] / lines[0]["length_mm"]
    for e in lines:
        np.testing.assert_allclose(
            [z0, ps_mm], [e["z0_ohm"], e["flight_ps"] / e["length_mm"]], rtol=1e-11
        )
    sweep = c["sweep"]
    np.testing.assert_allclose(sweep["frequency_hz"], np.arange(201) * 5e6, rtol=1e-12)
    pred = np.array(sweep["s_real"]) + 1j * np.array(sweep["s_imag"])
    reference = np.empty_like(pred)
    # At DC the trace arms are shorts, via capacitors are open and L is a short.
    y = 0.001 if stem == "tree" else 0.0
    z = 0.002
    a, b, g, d = 1.0, z / 50, y * 50, 1 + y * z
    reference[0] = np.array([[a + b - g - d, 2.0], [2.0, d + b - g - a]]) / (a + b + g + d)
    decks = []
    for j in range(2):
        deck = _deck(stem, j + 1, z0, ps_mm)
        decks.append(sha256(deck.encode()).hexdigest())
        reference[1:, :, j] = _run(engine, deck)
        reference[1:, j, j] -= 1
    diff = np.abs(reference - pred)
    if not np.isfinite(diff).all() or np.max(diff) > 1e-8:
        raise ArithmeticError(f"AC difference exceeds tolerance: {diff.max()}")
    return {
        "status": "ok",
        "board_sha256": r["board"]["board_sha256"],
        "request_sha256": r["provenance"]["input_sha256"],
        "board_code_sha256": board.code_hash(),
        "windows": item["result"]["summary"]["windows_ok"],
        "circuit_metrics": c["metrics"],
        "circuit_sha256": c["result_sha256"],
        "backend": r["provenance"].get("backend", "python"),
        "deck_sha256": decks,
        "ac_points_per_direction": 200,
        "dc_closed_form_max_abs": float(diff[0].max()),
        "max_abs_ac_by_port": diff[1:].max(axis=0).tolist(),
        "max_abs": float(diff.max()),
        "z0_ohm": z0,
        "ps_per_mm": ps_mm,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ngspice", type=Path, required=True)
    p.add_argument("--core", type=Path)
    p.add_argument("-o", "--out", type=Path)
    args = p.parse_args()
    check_outputs(
        inputs=[x for x in (args.ngspice, args.core) if x], out=args.out, html=None, protected=EX
    )
    engine = Engine(args.ngspice)
    with NativeCore(args.core).activate() if args.core else nullcontext():
        r = {
            "format": "pcbphys.route.spice/1",
            "hardware_validation": "not_established",
            "ngspice_version": engine.version,
            "ngspice_sha256": engine.sha,
            "scope": "Circuit assembly only, common Z0 and delay per mm. No hardware validation.",
            "examples": {k: check(engine, k) for k in ("tree", "via-route")},
        }
    r["result_sha256"] = digest(r)
    emit(r, args.out)


if __name__ == "__main__":
    main()
