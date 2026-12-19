"""Circuit-side transient check using physical-basis LC ladders and a real ngspice library.

Each deck consumes the report's lossless L and C matrices, never modal S or time
samples as an excitation. A matched Thevenin source drives the physical circuit.
Only the comparison step interpolates results to PCBPhys observation times.
"""

from __future__ import annotations

import argparse
import ctypes as ct
import json
import math
import os
import re
from hashlib import sha256
from pathlib import Path
from statistics import NormalDist

import numpy as np

from pcbphys.contract import decode
from pcbphys.si.analysis import si_code_hash
from pcbphys.si.export import accepted_arrays

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "artifacts/si"
CASES = ("step", "control", "pair", "wide", "sampling", "sampling-control")
LEVELS = ((40, 64), (80, 128), (160, 256))


class _Vector(ct.Structure):
    """ngspice sharedspice.h vector_info. Only real transient data are read."""

    _fields_ = [
        ("name", ct.c_char_p),
        ("type", ct.c_int),
        ("flags", ct.c_short),
        ("data", ct.POINTER(ct.c_double)),
        ("complex", ct.c_void_p),
        ("length", ct.c_int),
    ]


class Engine:
    """Synchronous API. Keep callbacks alive for the lifetime of this process."""

    def __init__(self, library: Path):
        library = library.resolve(strict=True)
        if os.name == "nt":
            self._search = os.add_dll_directory(str(library.parent))
        self._messages = []
        self._exit = None
        self.lib = ng = ct.CDLL(str(library))
        self.sha = sha256(library.read_bytes()).hexdigest()
        ng.ngSpice_Init.argtypes = [ct.c_void_p] * 7
        ng.ngSpice_Command.argtypes = [ct.c_char_p]
        ng.ngSpice_Circ.argtypes = [ct.POINTER(ct.c_char_p)]
        ng.ngGet_Vec_Info.argtypes = [ct.c_char_p]
        ng.ngGet_Vec_Info.restype = ct.POINTER(_Vector)

        @ct.CFUNCTYPE(ct.c_int, ct.c_char_p, ct.c_int, ct.c_void_p)
        def message(payload, ident, data):
            self._messages.append(payload.decode("utf-8", "replace"))
            return 0

        @ct.CFUNCTYPE(ct.c_int, ct.c_int, ct.c_bool, ct.c_bool, ct.c_int, ct.c_void_p)
        def stop(rc, unload, quit_, ident, data):
            self._exit = rc
            return 0

        self._callbacks = (message, stop)
        self._check(ng.ngSpice_Init(message, None, stop, None, None, None, None))
        self._check(ng.ngSpice_Command(b"version"))
        match = re.search(r"ngspice-([\d.]+)", "\n".join(self._messages), re.IGNORECASE)
        if not match:
            raise RuntimeError("Cannot identify ngspice version")
        self.version = match.group(1)
        self.no_spinit = any("spinit" in line and "Warning" in line for line in self._messages)
        self._check(ng.ngSpice_Command(b"set nomoremode"))

    def _check(self, rc):
        faults = [s for s in self._messages if re.search(r"error|fatal|aborted", s, re.IGNORECASE)]
        if rc or self._exit is not None or faults:
            raise RuntimeError(f"ngspice failure ({rc}, {self._exit}): {self._messages[-8:]}")

    def _vector(self, key):
        handle = self.lib.ngGet_Vec_Info(key.encode("ascii"))
        if not handle or not handle.contents.data or handle.contents.length < 2:
            raise RuntimeError("Missing real ngspice vector " + key)
        v = handle.contents
        return np.ctypeslib.as_array(v.data, shape=(v.length,)).copy()

    def run(self, text, nodes):
        self._messages.clear()
        lines = [line.encode("ascii") for line in text.splitlines()]
        raw = (ct.c_char_p * (len(lines) + 1))(*lines, None)
        self._check(self.lib.ngSpice_Circ(raw))
        self._check(self.lib.ngSpice_Command(b"run"))
        time_ps = self._vector("time") * 1e12
        values = np.array([self._vector("v(" + n + ")") for n in nodes])
        self._check(self.lib.ngSpice_Command(b"destroy all"))
        self._check(self.lib.ngSpice_Command(b"remcirc"))
        if not np.all(np.diff(time_ps) > 0) or not np.all(np.isfinite(values)):
            raise ArithmeticError("Invalid ngspice record")
        return time_ps, values


def ladder(report, cells, ticks):
    """Generate a standalone ASCII netlist from constants in a saved SI result."""
    job = report["specification"]
    if report["status"] != "ok" or job["loss"]["model"] != "lossless" or not job["edge"]:
        raise ValueError("Expected an accepted lossless transient report")
    tr = job["edge"]["rise_ps"]
    t0 = tr * 4
    end = report["time"]["time_ps"][-1] + t0
    z0 = job["reference_ohm"]
    lines = len(report["port_order"]) // 2
    step = tr / ticks
    g = [
        "PCBPhys lossless LC ladder - ideal port planes",
        "* SI result " + report["result_sha256"],
        f"* Input midpoint {t0:g} ps, {ticks} PWL steps per 10-90 rise time",
        ".option reltol=1e-7 abstol=1e-12 vntol=1e-9 method=trap trtol=2",
        "Vsrc src 0 PWL(",
    ]
    scale = math.sqrt(2) * NormalDist().inv_cdf(0.9)
    for i in range(8 * ticks + 1):
        t = step * i
        # Vs=2*V_incident because the series resistor equals the port reference.
        voltage = job["edge"]["incident_v"] * math.erfc((t0 - t) / tr * scale)
        g.append(f"+ {t * 1e-12:.14g} {voltage:.14g}")
    g.extend(["+ )", f"Rsrc src a0 {z0:.14g}"])

    def caps(k, side, mat):
        for label, value in zip("ab"[:lines], mat.sum(axis=1), strict=True):
            if value <= 0:
                raise ArithmeticError("Nonpositive ground capacitance")
            g.append(f"C{label}{k}{side} {label}{k} 0 {value:.14g}")
        if lines == 2:
            if mat[0, 1] >= 0:
                raise ArithmeticError("Expected negative Maxwell off-diagonal")
            g.append(f"Cx{k}{side} a{k} b{k} {-mat[0, 1]:.14g}")

    k = 0
    total = sum(s["length_mm"] for s in report["sections"])
    for s in report["sections"]:
        count = max(1, round(cells * s["length_mm"] / total))
        dx = s["length_mm"] * 1e-3 / count
        mat = s["rlgc"][0]
        inductance = np.array(mat["l_h_m"]) * dx
        capacitance = np.array(mat["c_f_m"]) * dx / 2
        for _ in range(count):
            caps(k, "r", capacitance)
            for label, value in zip("ab"[:lines], inductance.diagonal(), strict=True):
                g.append(f"L{label}{k} {label}{k} {label}{k + 1} {value:.14g}")
            if lines == 2:
                ratio = inductance[0, 1] / math.sqrt(inductance[0, 0] * inductance[1, 1])
                if not 0 < ratio < 1:
                    raise ArithmeticError("Unexpected mutual inductance")
                g.append(f"K{k} La{k} Lb{k} {ratio:.14g}")
            caps(k + 1, "l", capacitance)
            k += 1
    if k != cells:
        raise ValueError("Choose a cell count compatible with all sections")
    g.append(f"Rend a{k} 0 {z0:.14g}")
    nodes = ["src", "a0", f"a{k}"]
    if lines == 2:
        nodes.extend(["b0", f"b{k}"])
        for index, side in [(0, "near"), (k, "far")]:
            load = job["victim"][side] if job["victim"] else {"resistance_ohm": z0, "capacitance_pf": 0}
            g.append(f"Rt{index} b{index} 0 {load['resistance_ohm']:.14g}")
            if load["capacitance_pf"] > 0:
                g.append(f"Ct{index} b{index} 0 {load['capacitance_pf'] * 1e-12:.14g}")
    g.extend(
        [
            ".save " + " ".join(f"v({name})" for name in nodes),
            f".tran {step * 1e-12:.14g} {end * 1e-12:.14g} 0 {step * 1e-12:.14g}",
            ".end",
        ]
    )
    return "\n".join(g) + "\n", nodes


def _wave_comparison(time, voltage, target_time, target):
    """Check the waveform on the shared grid, and also report raw adaptive-grid peaks."""
    truth = np.interp(target_time, time, voltage)
    delta = np.asarray(target) - truth

    def peak(t, v):
        index = int(np.argmax(abs(np.asarray(v))))
        return {"voltage_v": float(v[index]), "time_ps": float(t[index])}

    return {
        "max_abs_error_v": float(np.max(abs(delta))),
        "spice_on_si_grid_v": truth.tolist(),
        "rmse_v": float(np.sqrt(np.mean(delta**2))),
        "si_peak": peak(target_time, target),
        "spice_on_si_grid_peak": peak(target_time, truth),
        "spice_raw_peak": peak(time, voltage),
    }


def run_level(engine, report, cells, ticks):
    deck, nodes = ladder(report, cells, ticks)
    measured_time, measured = engine.run(deck, nodes)
    measured_time -= 4 * report["specification"]["edge"]["rise_ps"]
    target = report["time"]
    time = np.array(target["time_ps"])
    if measured_time[0] > time[0] + 1e-4 or measured_time[-1] < time[-1] - 1e-4:
        raise ArithmeticError("Incomplete ngspice record")
    if len(nodes) == 3:
        # Matched source. Decompose near-end terminal voltage into incident and reflected.
        quantities = {
            "reflected": (measured[1] - measured[0] / 2, target["reflected_v"]),
            "through": (measured[2], target["through_v"]),
        }
    elif "loaded_victim" in target:
        quantities = {
            "loaded_near": (measured[3], target["loaded_victim"]["near_v"]),
            "loaded_far": (measured[4], target["loaded_victim"]["far_v"]),
        }
    else:
        quantities = {"next": (measured[3], target["next_v"]), "fext": (measured[4], target["fext_v"])}
    return {
        "cells": cells,
        "steps_per_rise": ticks,
        "points": len(measured_time),
        "deck_sha256": sha256(deck.encode("ascii")).hexdigest(),
        "signals": {
            key: _wave_comparison(measured_time, measured_v, time, si_v)
            for key, (measured_v, si_v) in quantities.items()
        },
    }, deck


def benchmark(library):
    engine = Engine(library)
    evidence = {
        "format": "pcbphys.si.ngspice/1",
        "ngspice": engine.version,
        "library_sha256": engine.sha,
        "spinit_missing_warning": engine.no_spinit,
        "code_sha256": si_code_hash(),
        "benchmark_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "scope": (
            "Separate LC circuit transients using shared extracted quasi-static L and C. "
            "No independent field extraction, board measurement or device model."
        ),
        "cases": {},
    }
    decks = {}
    for name in CASES:
        report = decode((OUT / f"{name}.json").read_bytes())
        accepted_arrays(report)
        if report["provenance"]["code_sha256"] != evidence["code_sha256"]:
            raise ValueError("Recompute stale input " + name)
        levels = []
        for cells, ticks in LEVELS:
            level, deck = run_level(engine, report, cells, ticks)
            label = name if cells == LEVELS[-1][0] else f"{name}-{cells}"
            decks[label] = deck
            level["deck"] = f"spice/{label}.cir"
            levels.append(level)
        for key, last in levels[-1]["signals"].items():
            errors = [row["signals"][key]["max_abs_error_v"] for row in levels]
            if not errors[0] > errors[1] > errors[2] or errors[-1] > 1e-3:
                raise ArithmeticError(f"Unresolved {name} {key} {errors}")
            if last["si_peak"]["voltage_v"] * last["spice_raw_peak"]["voltage_v"] <= 0:
                raise ArithmeticError(f"Peak polarity disagreement {name} {key}")
        evidence["cases"][name] = {"result_sha256": report["result_sha256"], "levels": levels}
        print(f"{name} ngspice {engine.version} OK", flush=True)
    for name, deck in decks.items():
        path = OUT / f"spice/{name}.cir"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(deck.encode("ascii"))
    path = OUT / "reference/ngspice.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(evidence, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    return evidence


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--library", type=Path, required=True, help="Path to an installed ngspice shared library"
    )
    benchmark(parser.parse_args().library)
