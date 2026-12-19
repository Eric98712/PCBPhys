"""Recheck a loaded victim screening example against native ngspice time grids.

The circuit solution is independent of the FFT time reconstruction. It uses the
same lossless L and C matrices as the SI solver, not a second field extraction.
"""

from __future__ import annotations

import json
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np
from scipy.interpolate import make_interp_spline

from benchmarks.external import sampling_spice as native
from benchmarks.external import si_spice as sp
from pcbphys.contract import decode, digest
from pcbphys.si import analysis as si
from pcbphys.si.schema import SiTask
from pcbphys.stream import Evaluator, stream_code_hash
from pcbphys.stream.__main__ import run
from pcbphys.stream.result import RESULT
from pcbphys.stream.sampling import traces

ROOT = native.ROOT
OUT = ROOT / "artifacts/stream"
LABELS = ("gap30", "gap80")
CAPS = (2, 5, 10)
IDS = [f"{label}-{c}pF" for label in LABELS for c in CAPS]
WINDOWS = {
    "early": (350, 450),
    "instant": (2000, 2000),
    "late": (1950, 2050),
    "later": (2450, 2550),
}


def require(ok, why):
    if not ok:
        raise ValueError("Sampling example verification failed: " + why)


def sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def stream_rows():
    target = BytesIO()
    source = native.DATA.read_bytes()
    stats = run(BytesIO(source), target, Evaluator(native.EX, cache_size=0))
    require(
        stats == {"total": 6, "ok": 6, "invalid": 0, "abstain": 0, "cache_hits": 0, "cache_misses": 6},
        "six different lines / conditions",
    )
    blob = target.getvalue()
    responses = [decode(s) for s in blob.splitlines()]
    require([r["id"] for r in responses] == IDS, "case ordering")
    for r in responses:
        RESULT.validate_python(r)
    return blob


def independent_window(t, v, start, stop):
    """Native-grid extrema and exact integration of a first-order spline."""
    require(t[0] <= start <= stop <= t[-1], "time interval")
    spline = make_interp_spline(t, v, k=1)
    times = np.concatenate(([start], t[(start < t) & (t < stop)], [stop]))
    data = spline(times)
    peak = int(abs(data).argmax())
    return {
        "min_v": float(min(data)),
        "max_v": float(max(data)),
        "worst_abs_v": float(abs(data[peak])),
        "worst_at_ps": float(times[peak]),
        "worst_signed_v": float(data[peak]),
        "uniform_mean_v": float(spline.integrate(start, stop) / (stop - start))
        if stop > start
        else float(data[0]),
    }


def _decode_deck(saved, expected, si_hash):
    """Match all elements. Allow last-digit platform differences in numeric literals."""
    a, b = saved.splitlines(), expected.splitlines()
    require(len(a) == len(b) and a[1] == "* SI result " + si_hash, "netlist source")
    for i, (row, new) in enumerate(zip(a, b, strict=True)):
        if i == 1 or row == new:
            continue
        for token, ref in zip(row.split(), new.split(), strict=True):
            if token != ref:
                require(np.isclose(float(token), float(ref), rtol=1e-8, atol=1e-24), "element value")


def _native(data, manifest, name, task, report, index):
    info = manifest["cases"][name]
    require(
        info["task_sha256"] == digest(task)
        and info["board_sha256"] == report["geometry"]["board_sha256"],
        "task and layout",
    )
    for level, (n, ticks) in zip(info["levels"], native.LEVELS, strict=True):
        key = level["key"]
        require(
            key == f"case{index}_{n}" and level["cells"] == n and level["steps_per_rise"] == ticks,
            "refinement identity",
        )
        record = data[key]
        require(
            record.shape == (2, level["points"])
            and record.dtype == np.float64
            and level["points"] > 5000
            and native.hash_array(record) == level["samples_sha256"]
            and np.all(np.isfinite(record)),
            "native trace",
        )
        t, v = record
        require(
            np.all(np.diff(t) > 0)
            and t[0] <= -1000
            and t[-1] >= 9000
            and np.max(np.diff(t)) <= 1.00001 * 280 / ticks
            and max(abs(v)) > 1e-3,
            "ngspice time base and amplitude",
        )
        raw = data[key + "_deck"].tobytes()
        require(sha256(raw).hexdigest() == level["deck_sha256"], "netlist digest")
        expected, _ = sp.ladder(report, n, ticks)
        _decode_deck(raw.decode("ascii"), expected, info["si_result_sha256"])
        yield t, v


def _design(request, row, index):
    task = request["task"]
    job = SiTask.model_validate(task)
    report = si.solve(job, base_dir=native.EX)
    require(row["status"] == report["status"] == "ok", "upstream SI screening")
    require(row["id"] == request["id"] == IDS[index], "response routing")
    p = row["provenance"]
    require(
        p["board_sha256"] == report["geometry"]["board_sha256"]
        and p["input_sha256"] == digest(job.model_dump())
        and p["sampling_windows"] == request["sampling_windows"]
        and p["code_sha256"] == stream_code_hash(),
        "upstream provenance",
    )
    require(
        row["evaluation_sha256"]
        == digest({k: v for k, v in row.items() if k not in ("evaluation_sha256", "id")}),
        "compact result digest",
    )
    gap = (0.3, 0.8)[index // len(CAPS)]
    c = CAPS[index % len(CAPS)]
    require(
        row["segments"] == [{"width_mm": 0.4, "length_mm": 50, "gap_mm": gap}]
        and job.victim.far.capacitance_pf == c
        and job.victim.far.resistance_ohm == 1e6
        and job.victim.near.capacitance_pf == 0
        and job.victim.near.resistance_ohm == 50
        and job.edge.rise_ps == 280
        and job.edge.incident_v == 1
        and job.edge.window_ps == 9000
        and job.reference_ohm == 50
        and job.loss.model == "lossless"
        and job.stackup.height_mm == 0.2
        and job.stackup.er == 4.2
        and job.stackup.thickness_mm == 0.035,
        "controlled geometry and conditions",
    )
    require(len(row["sampling"]["readings"]) == len(WINDOWS), "window count")
    for w, (key, times) in zip(row["sampling"]["readings"], WINDOWS.items(), strict=True):
        require(
            w["port"] == "far"
            and w["id"] == key
            and w["limit_v"] == 0.001
            and (w["start_ps"], w["stop_ps"]) == times,
            "declared sampling budget",
        )
    return report, job, gap, c


def _check_native_meta(meta):
    require(
        meta["format"] == "pcbphys.stream.spice-windows/1"
        and meta["code_sha256"] == si.si_code_hash()
        and meta["generator_sha256"] == sha(native.__file__)
        and meta["netlist_script_sha256"] == sha(sp.__file__)
        and set(meta["cases"]) == set(IDS),
        "ngspice metadata",
    )


def _circuit(row, report, levels):
    time = report["time"]
    t = np.array(time["time_ps"])
    v = np.array(time["loaded_victim"]["far_v"])
    require(np.isclose(max(abs(v)), row["metrics"]["loaded_far_peak_v"], rtol=1e-8, atol=1e-12), "peak")
    tests = {}
    for w in row["sampling"]["readings"]:
        a, b = w["start_ps"], w["stop_ps"]
        independent = independent_window(t, v, a, b)
        for k in independent:
            require(np.isclose(w[k], independent[k], rtol=1e-7, atol=1e-11), "piecewise-linear " + k)
        ref80, ref160 = (independent_window(x, y, a, b) for x, y in levels)
        worst = w["worst_abs_v"]
        tests[w["id"]] = {
            "si": w,
            "ngspice_80": ref80,
            "ngspice_160": ref160,
            "peak_difference_v": worst - ref160["worst_abs_v"],
            "mean_difference_v": w["uniform_mean_v"] - ref160["uniform_mean_v"],
            "circuit_refinement_v": ref160["worst_abs_v"] - ref80["worst_abs_v"],
            "same_side_of_budget": all(
                w["worst_case_budget"] == ("within" if r["worst_abs_v"] <= w["limit_v"] else "exceeded")
                for r in (ref80, ref160)
            ),
        }
    return {
        "peak_v": row["metrics"]["loaded_far_peak_v"],
        "ngspice_peak_v": float(max(abs(levels[-1][1]))),
        "max_full_waveform_difference_on_si_grid_v": float(max(abs(v - np.interp(t, *levels[-1])))),
        "windows": tests,
    }


def _display(job, report, native_high):
    model = si.prepare(job, si.geometry(job, native.EX))
    t, solutions, period = traces(model, report["quality"])
    simulation = report["time"]["loaded_victim"]["far_v"]
    np.testing.assert_allclose(solutions[0][1], simulation, rtol=1e-10, atol=1e-12)
    z, h = native_high
    # Keep extra knots outside the selectable range for interpolation and both phases.
    count = int(np.searchsorted(t, 3650)) + 2
    visible = (z >= -500) & (z <= 3650)
    return {
        "t": t[:count].tolist(),
        "main": solutions[0][1, :count].tolist(),
        "mesh": solutions[1][1, :count].tolist(),
        "extent": solutions[2][1, :count].tolist(),
        "period": period,
        "spice_t": z[visible].tolist(),
        "spice_v": h[visible].tolist(),
    }


def summarize(cases):
    pairs = [w for c in cases.values() for w in c["windows"].values()]
    late = [v for key, row in cases.items() for name, v in row["windows"].items() if name == "late"]
    return {
        "cases": len(cases),
        "windows": len(pairs),
        "matching_budget_count": sum(w["same_side_of_budget"] for w in pairs),
        "max_abs_peak_difference_v": max(abs(w["peak_difference_v"]) for w in pairs),
        "max_abs_mean_difference_v": max(abs(w["mean_difference_v"]) for w in pairs),
        "max_abs_late_peak_difference_v": max(abs(w["peak_difference_v"]) for w in late),
        "max_abs_circuit_refinement_v": max(abs(w["circuit_refinement_v"]) for w in pairs),
        "max_abs_waveform_difference_on_si_grid_v": max(
            r["max_full_waveform_difference_on_si_grid_v"] for r in cases.values()
        ),
        "late_budget_by_gap": {
            label: [cases[f"{label}-{c}pF"]["windows"]["late"]["si"]["worst_case_budget"] for c in CAPS]
            for label in LABELS
        },
    }


def evaluate(blob, *, display=False):
    requests = [decode(row) for row in native.DATA.read_bytes().splitlines()]
    results = [decode(row) for row in blob.splitlines()]
    require(len(results) == len(IDS), "example coverage")
    cases, view = {}, {}
    with np.load(native.OUT, allow_pickle=False) as data:
        meta = decode(data["manifest"].tobytes())
        _check_native_meta(meta)
        require(len(data.files) == 1 + 2 * len(native.LEVELS) * len(IDS), "archive inventory")
        for index, (request, row) in enumerate(zip(requests, results, strict=True)):
            name = row["id"]
            report, job, gap, pf = _design(request, row, index)
            levels = list(_native(data, meta, name, request["task"], report, index))
            cases[name] = {
                "gap_mm": gap,
                "far_capacitance_pf": pf,
                "board_sha256": row["provenance"]["board_sha256"],
                "evaluation_sha256": row["evaluation_sha256"],
                **_circuit(row, report, levels),
            }
            if display:
                view[name] = _display(job, report, levels[-1])
    summary = summarize(cases)
    evidence = {
        "format": "pcbphys.stream.window-check/1",
        "hardware_validation": "not_established",
        "evidence": "independent_time_reconstruction_shared_lossless_sections",
        "native": meta,
        "code_sha256": stream_code_hash(),
        "processor_sha256": sha(__file__),
        "cases": cases,
        "summary": summary,
        "requests_sha256": sha(native.DATA),
        "response_sha256": sha256(blob).hexdigest(),
        "native_sha256": sha(native.OUT),
    }
    return {**evidence, "result_sha256": digest(evidence)}, view


if __name__ == "__main__":
    rows = stream_rows()
    r, _ = evaluate(rows)
    print(json.dumps(r["summary"], indent=2, allow_nan=False))
