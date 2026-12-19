"""End-to-end SI and asymmetric four-port checks with and without incremental reuse.

Run in a fresh, single-threaded process. A timed call accepts an input JSON object
or path and returns the compact result, including model gates and provenance.
No request is repeated. File creation, process startup and stdout are excluded.
"""

from __future__ import annotations

import argparse
import json
import platform
import tempfile
from collections import Counter
from hashlib import sha256
from pathlib import Path
from time import perf_counter_ns

import numpy as np
import scipy

from benchmarks import stream_windows
from benchmarks.core_meta import provenance
from pcbphys.contract import decode, digest
from pcbphys.core import NativeCore, backend, current
from pcbphys.coupling import solve as coupled
from pcbphys.coupling.coating import _coated
from pcbphys.coupling.field import _asymmetric
from pcbphys.si import analysis
from pcbphys.stream import Evaluator, stream_code_hash

EX = Path(__file__).resolve().parents[1] / "examples"
CASES = tuple(
    EX / family / (name + ".json")
    for family, names in {
        "si": "control lossy narrow pair-wide pair sampling-control sampling-wide sampling split step stripline uniform wide",
        "multilayer": "buried-4 buried-6-gap buried-6-mixed buried-6-wide buried-6 surface-4-gap surface-4 surface-6",
        "coupling": "contiguous inner-6-gap inner-6 intrinsic partial-4-slot partial-4-wide partial-4 separated stepped-4 varying",
    }.items()
    for name in names.split()
)
GROUPS = (
    "cold_step",
    "step_width_edit",
    "loaded_six_layer",
    "window_only",
    "unequal_edit",
    "cascade_64",
)


def clear(core):
    if core is None:
        analysis._cached.cache_clear()
        _asymmetric.cache_clear()
        _coated.cache_clear()
    else:
        core.clear_cache()


def difference(left, right):
    if left["status"] != right["status"] or left["quality"]["reasons"] != right["quality"]["reasons"]:
        raise AssertionError("Status or rejection changed")
    if left["quality"].get("coordinates_mm") != right["quality"].get("coordinates_mm"):
        raise AssertionError("Different rejection coordinates")
    if left["provenance"]["input_sha256"] != right["provenance"]["input_sha256"]:
        raise AssertionError("Different input")
    if left.get("geometry", {}).get("board_sha256") != right.get("geometry", {}).get("board_sha256"):
        raise AssertionError("Different board")
    result = {}
    if not right.get("sweep"):
        if left.get("sweep"):
            raise AssertionError("One solver omitted the sweep")
        return result

    def spectrum(row):
        sweep = row["sweep"]
        return np.array(sweep["s_real"]) + 1j * np.array(sweep["s_imag"])

    delta = abs(spectrum(left) - spectrum(right))
    result.update(complex_entries=delta.size, max_complex_abs=float(delta.max()))
    if result["max_complex_abs"] > 5e-10:
        raise AssertionError("Complex port mismatch")
    if right["format"] == "pcbphys.coupling.result/1":
        checks = right["quality"]["diagnostics"]
        result["reconstruction_max_abs"] = checks["reconstruction_max_abs"]
        result["terminal_wave_residual"] = checks["terminal_wave_residual"]
        if max(result["reconstruction_max_abs"], result["terminal_wave_residual"]) > 1e-9:
            raise AssertionError("Coupling reconstruction mismatch")
        return result

    rlgc = Counter()
    for a, b in zip(left["sections"], right["sections"], strict=True):
        for x, y in zip(a["rlgc"], b["rlgc"], strict=True):
            if x["frequency_hz"] != y["frequency_hz"]:
                raise AssertionError("RLGC grids differ")
            for k in ("r_ohm_m", "l_h_m", "g_s_m", "c_f_m"):
                scale = max(float(np.max(np.abs(x[k]))), 1e-24)
                rlgc[k] = max(rlgc[k], float(abs(np.subtract(x[k], y[k])).max()) / scale)
    if max(rlgc.values()) > 1e-8:
        raise AssertionError("RLGC matrix mismatch")
    result["max_relative_to_matrix_peak"] = dict(rlgc)
    if not right["time"]:
        return result
    a, b = left["time"], right["time"]
    np.testing.assert_array_equal(a["time_ps"], b["time_ps"])
    wave, tdr = [], []
    for key in ("reflected_v", "through_v", "next_v", "fext_v", "tdr_ohm", "differential_tdr_ohm"):
        if key in a:
            (wave if key.endswith("_v") else tdr).append(abs(np.subtract(a[key], b[key])))
    if "loaded_victim" in a:
        for key in ("near_v", "far_v"):
            wave.append(abs(np.subtract(a["loaded_victim"][key], b["loaded_victim"][key])))
    result.update(
        voltage_samples=np.size(wave),
        tdr_samples=np.size(tdr),
        max_step_abs_v=float(np.max(wave)),
        max_tdr_abs_ohm=float(np.max(tdr)),
    )
    if result["max_step_abs_v"] > 1e-10 or result["max_tdr_abs_ohm"] > 1e-7:
        raise AssertionError("Time response mismatch")
    return result


def verify(path, core):
    job = decode(path.read_bytes())
    solver = analysis.solve if job["format"] == "pcbphys.si/1" else coupled
    reference = solver(job, base_dir=path.parent)
    with core.activate():
        result = solver(job, base_dir=path.parent)
    if result["provenance"]["backend"] != core.identity:
        raise AssertionError("Incorrect library")
    return {
        "file": path.relative_to(EX).as_posix(),
        "family": job["format"],
        "status": result["status"],
        "reasons": result["quality"]["reasons"],
        "coordinates_mm": result["quality"].get("coordinates_mm"),
        "board_sha256": result.get("geometry", {}).get(
            "board_sha256", result["provenance"].get("board_sha256")
        ),
        "input_sha256": result["provenance"]["input_sha256"],
        "reference_result_sha256": reference["result_sha256"],
        "cpp_result_sha256": result["result_sha256"],
        **difference(reference, result),
    }


def requests(group, n, folder):
    name = {
        "cold_step": "si/step",
        "step_width_edit": "si/step",
        "loaded_six_layer": "multilayer/buried-6",
        "window_only": "si/sampling",
        "unequal_edit": "coupling/varying",
        "cascade_64": "si/uniform",
    }[group]
    task = EX / (name + ".json")
    for i in range(n + 1):
        job = decode(task.read_bytes())
        req = {"id": "proposal", "task": job}
        if group in ("cold_step", "step_width_edit"):
            board = (task.parent / job["kicad"]["path"]).read_bytes()
            piece = b"(width 0.2)"
            if board.count(piece) != 1:
                raise AssertionError("Missing neck")
            width = 0.205 + 0.08 * i / n
            data = board.replace(piece, f"(width {width:.9f})".encode("ascii"))
            (folder / "step.kicad_pcb").write_bytes(data)
            job["kicad"]["path"] = "step.kicad_pcb"
        elif group in ("loaded_six_layer", "window_only"):
            if group == "loaded_six_layer":
                job["victim"]["far"]["capacitance_pf"] = 3 + 4 * i / n
            shift = 250 * i / n if group == "window_only" else 0
            req["sampling_windows"] = [
                {
                    "id": "sample",
                    "port": "far",
                    "start_ps": 1950 + shift,
                    "stop_ps": 2050 + shift,
                    "limit_v": 0.001,
                }
            ]
        elif group == "unequal_edit":
            job["sections"][1]["length_mm"] += i / n
        else:
            job["segments"] = [{"length_mm": 1.6, "width_mm": (0.37, 0.44)[j % 2]} for j in range(64)]
            job["segments"][27]["length_mm"] += i / n
            job["edge"] = None
            job["sweep"].update(points=241, stop_hz=2e9)
        root = folder if group in ("cold_step", "step_width_edit") else task.parent
        yield root, req


def _reading(row):
    if row["status"] != "ok":
        raise AssertionError(row["quality"])
    m = row["metrics"]
    if row["family"] == "coupling":
        return [m[k]["peak_abs"] for k in ("next", "fext")], None
    values = [m["max_s11_abs"], m["max_flight_ps"]]
    if "max_through_v" in m:
        values.append(m["max_through_v"])
    if "sampling" not in row:
        return values, None
    w = row["sampling"]["readings"][0]
    return [*values, w["worst_abs_v"], w["uniform_mean_v"]], w["worst_case_budget"]


def measure(core, group, trials):
    solvers = {"reference": None, "cpp17": core}
    engines = {}
    elapsed = {k: [] for k in solvers}
    inputs = []
    fresh = group == "cold_step"
    with tempfile.TemporaryDirectory(prefix="pcbphys-steps-") as tmp:
        for i, (root, req) in enumerate(requests(group, trials, Path(tmp))):
            result = {}
            for key in solvers if i % 2 else reversed(solvers):
                host = solvers[key]
                with backend(host):
                    if not i:
                        engines[key] = Evaluator(root, cache_size=8 if group == "window_only" else 0)
                    if not i or fresh:
                        clear(host)
                    start = perf_counter_ns()
                    result[key] = engines[key].evaluate(req)
                    dt = perf_counter_ns() - start
                    if i:
                        elapsed[key].append(dt * 1e-6)
            left, right = result.values()
            a, b = _reading(left), _reading(right)
            if a[1] != b[1] or not np.allclose(a[0], b[0], rtol=1e-8, atol=5e-10):
                raise AssertionError(f"{group} changed the physical answer")
            if result["cpp17"]["provenance"]["backend"] != core.identity:
                raise AssertionError("Wrong backend")
            identity = [
                left["provenance"][k] for k in ("input_sha256", "board_sha256", "sampling_windows")
            ]
            inputs.append(digest(identity))
    hits = engines["cpp17"].waveform_hits
    if len(set(inputs)) != trials + 1 or any(e.hits for e in engines.values()):
        raise AssertionError("Repeated evaluation in timed work")
    if hits != (trials if group == "window_only" else 0):
        raise AssertionError("Unexpected waveform reuse")
    median = {k: float(np.median(v)) for k, v in elapsed.items()}
    counts = core.cache_info()
    return {
        "group": group,
        "inputs_sha256": digest(inputs),
        "trials": trials,
        "runtime_ms": elapsed,
        "median_ms": median,
        "p95_ms": {k: float(np.percentile(v, 95)) for k, v in elapsed.items()},
        "speedup": median["reference"] / median["cpp17"],
        "waveform_hits": hits,
        "response_hits": engines["cpp17"].hits,
        "final_cache": {k: counts[k] for k in ("kicad_records", "windows", "signal", "coupling")},
    }


def run(library, trials=31):
    if current() or not 3 <= trials <= 401:
        raise ValueError("Expected 3 to 401 trials and no active backend")
    core = NativeCore(library)
    cases = [verify(path, core) for path in CASES]
    with core.activate():
        evidence, _ = stream_windows.evaluate(stream_windows.stream_rows())
    rows = [measure(core, group, trials) for group in GROUPS]
    body = {
        "format": "pcbphys.core.native/1",
        **provenance(__file__),
        "backend": core.identity,
        "code_sha256": stream_code_hash(),
        "python": platform.python_version(),
        "system": [platform.system(), platform.machine()],
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "scope": "Paired alternating Evaluator calls, no repeated request. Includes parsing, model screens, geometry, numerics and report construction. Excludes process startup, materializing each board edit and stdout. One warm-up per workload. Cold resets all solver caches. Waveform reuse only in window_only. Coupled ladder uses shared L/C, not hardware.",
        "comparisons": cases,
        "ngspice_trace_sha256": sha256(stream_windows.native.OUT.read_bytes()).hexdigest(),
        "ngspice_windows": evidence["summary"],
        "timing": rows,
    }
    return {**body, "result_sha256": digest(body)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--trials", type=int, default=31)
    parser.add_argument("--out", type=Path, required=True)
    opt = parser.parse_args()
    if opt.out.exists() or opt.out.suffix.lower() != ".json":
        parser.error("Choose a new detached JSON output")
    report = run(opt.library, opt.trials)
    opt.out.parent.mkdir(parents=True, exist_ok=True)
    with opt.out.open("x", encoding="utf-8", newline="\n") as file:
        json.dump(report, file, ensure_ascii=False, allow_nan=False, indent=2)
        file.write("\n")
    print(
        len(report["comparisons"]),
        "line jobs",
        report["ngspice_windows"]["matching_budget_count"],
        "matching windows",
    )
    for entry in report["timing"]:
        print(entry["group"], entry["median_ms"], entry["speedup"])
