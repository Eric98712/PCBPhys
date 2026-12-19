"""Check continuous load results by port solves, direct Fourier sums and ngspice."""

from __future__ import annotations

from bisect import bisect_right
from hashlib import sha256
from pathlib import Path

import numpy as np

from benchmarks import stream_windows as original
from benchmarks.external import caprange_spice as native
from benchmarks.external import sampling_spice, si_spice
from pcbphys.caprange import Request, code_hash
from pcbphys.contract import decode, digest
from pcbphys.si import solve
from pcbphys.si.analysis import geometry, prepare, si_code_hash
from pcbphys.si.network import modal_network, single_ended
from pcbphys.si.time import time_grid

GRID = np.arange(40, 201) / 20


def require(flag, label):
    if not flag:
        raise ArithmeticError("Capacitance check failed: " + label)


def sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def direct(job, caps, a, b):
    """No affine reduction, FFT, or adaptive sampling. Evaluate a fixed window."""
    model = prepare(job, geometry(job, native.EX))
    g = time_grid(job.edge, float(model.delays.max()))
    n, dt = g.nfft, g.dt_s
    f = np.fft.rfftfreq(n, dt)
    f = f[f <= g.bandwidth_hz]
    w = 2 * np.pi * f
    s = single_ended(modal_network(model.lines, f, job.reference_ohm, job.loss))
    vv = s[:, [1, 3]][:, :, [1, 3]]
    va = s[:, [1, 3], :1]
    # Include the two outside time samples needed for linear interpolation.
    t = g.times_ps
    ts = t[np.searchsorted(t, a, side="right") - 1 : np.searchsorted(t, b, side="left") + 1]
    basis = np.exp(1j * ts[:, None] * 1e-12 * w[None, :]) - np.exp(1j * t[0] * 1e-12 * w)
    basis[:, 1:] *= 2 * np.exp(-0.5 * (g.sigma_s * w[1:]) ** 2) / (1j * w[1:])
    basis[:, 0] = (ts - t[0]) * 1e-12
    basis *= job.edge.incident_v / (n * dt)
    y = job.reference_ohm / job.victim.near.resistance_ohm
    require(job.victim.near.capacitance_pf == 0, "reference near load")
    gn = (1 - y) / (1 + y)
    voltage = []
    for group in np.array_split(caps, max(1, (len(caps) + 15) // 16)):
        yf = job.reference_ohm * (1 / job.victim.far.resistance_ohm + 1j * w * group[:, None] * 1e-12)
        gamma = np.stack([np.full_like(yf, gn), (1 - yf) / (1 + yf)], axis=-1)
        b_v = np.linalg.solve(np.eye(2) - vv * gamma[..., None, :], va)[..., 0]
        h = ((1 + gamma) * b_v)[..., 1]
        voltage.extend((h @ basis.T).real)
    # Keep true interior grid points and interpolate both window edges.
    result = []
    for wave in voltage:
        ends = np.interp([a, b], ts, wave)
        result.append(np.concatenate((ends, wave[(ts > a) & (ts < b)])))
    return np.asarray(result)


def inspect_case(report):
    req = Request.model_validate(report["specification"])
    m = report["metrics"]
    start, stop = req.window.start_ps, req.window.stop_ps
    require(
        req.window.port == "far"
        and (start, stop) == (3150, 3250)
        and req.window.limit_v == 1e-3
        and req.task.victim.near.resistance_ohm == 100
        and req.task.victim.far.resistance_ohm == 1e6
        and req.task.edge.incident_v == 1
        and req.task.edge.rise_ps == 280
        and req.min_pf == 2
        and req.max_pf == 10,
        "experimental conditions",
    )
    edges = [p["pf"] for p in m["points"]]
    mids = [(p["lo_pf"] + p["hi_pf"]) / 2 for p in m["intervals"]]
    caps = np.unique(np.r_[edges, mids, GRID])
    samples = direct(req.task, caps, start, stop)
    by_pf = dict(zip(caps, samples, strict=True))
    peaks = {c: float(max(abs(values))) for c, values in by_pf.items()}
    worst = max(abs(peaks[p["pf"]] - p["peak_v"]) for p in m["points"])
    require(worst < 1e-11, "direct Fourier sums at search points")
    ratios = []
    for pf, wave in by_pf.items():
        j = min(bisect_right(edges, pf) - 1, len(edges) - 2)
        row = m["intervals"][j]
        left, right = row["lo_pf"], row["hi_pf"]
        x = (pf - left) / (right - left)
        residue = float(max(abs(wave - (1 - x) * by_pf[left] - x * by_pf[right])))
        require(
            0 <= x <= 1 and residue <= row["chord_change_v"] and peaks[pf] <= row["upper_v"],
            "leaf error",
        )
        ratios.append(residue / row["chord_change_v"])
    require(max(peaks.values()) <= m["peak_upper_v"], "global upper estimate")
    return {
        "direct_checks": len(caps),
        "midpoints": len(mids),
        "max_direct_node_difference_v": worst,
        "max_observed_to_chord_ratio": max(ratios),
        "grid_peaks_v": [peaks[c] for c in GRID],
        "max_grid_v": max(peaks[c] for c in GRID),
        "sampled_2_5_10_v": [peaks[c] for c in (2, 5, 10)],
        "adaptive_peak_v": [m["peak_lower_v"], m["peak_upper_v"]],
        "witness_pf": m["peak_witness_pf"],
        "screened_peak_v": [m["screened_floor_v"], m["screened_ceiling_v"]],
        "worst_case_budget": m["worst_case_budget"],
    }


def circuit(data, reports, summary):
    manifest = decode(data["manifest"].tobytes())
    require(
        manifest["format"] == "pcbphys.caprange.spice/1"
        and manifest["code_sha256"] == si_code_hash()
        and manifest["generator_sha256"] == sha(native.__file__)
        and manifest["helper_sha256"] == sha(sampling_spice.__file__)
        and manifest["netlist_script_sha256"] == sha(si_spice.__file__)
        and set(manifest["cases"]) == {k for k, *_ in native.jobs()},
        "ngspice sources",
    )
    rows = {}
    for i, (key, name, cap, task) in enumerate(native.jobs()):
        rpt = solve(task, base_dir=native.EX)
        req = reports[name]["specification"]
        require(
            rpt["status"] == "ok"
            and rpt["geometry"]["board_sha256"] == reports[name]["provenance"]["board_sha256"],
            "SI identity",
        )
        a, b = req["window"]["start_ps"], req["window"]["stop_ps"]
        refs = [
            original.independent_window(t, v, a, b)["worst_abs_v"]
            for t, v in original._native(data, manifest, key, task, rpt, i)
        ]
        pred = summary[name]["grid_peaks_v"][round((cap - 2) * 20)]
        si = original.independent_window(
            np.array(rpt["time"]["time_ps"]), np.array(rpt["time"]["loaded_victim"]["far_v"]), a, b
        )["worst_abs_v"]
        require(abs(pred - si) < 1e-11 and len(refs) == 2, "matched native predictions")
        verdicts = [x > req["window"]["limit_v"] for x in [pred, *refs]]
        rows[key] = {
            "name": name,
            "pf": cap,
            "direct_v": pred,
            "circuit_80_v": refs[0],
            "circuit_160_v": refs[1],
            "same_side_of_limit": len(set(verdicts)) == 1,
        }
    return manifest, rows


def evaluate(reports):
    summary = {name: inspect_case(r) for name, r in reports.items()}
    with np.load(native.OUT, allow_pickle=False) as raw:
        manifest, checks = circuit(raw, reports, summary)
    data = {
        "format": "pcbphys.caprange.check/1",
        "hardware_validation": "not_established",
        "code_sha256": code_hash(),
        "processor_sha256": sha(__file__),
        "native_sha256": sha(native.OUT),
        "reference": manifest,
        "grid_pf": GRID.tolist(),
        "cases": summary,
        "circuits": checks,
        "summary": {
            "circuit_points": len(checks),
            "matching_budget_count": sum(r["same_side_of_limit"] for r in checks.values()),
            "max_abs_ngspice_160_v": max(
                abs(r["direct_v"] - r["circuit_160_v"]) for r in checks.values()
            ),
            "max_abs_refinement_v": max(
                abs(r["circuit_80_v"] - r["circuit_160_v"]) for r in checks.values()
            ),
            "direct_checks": sum(r["direct_checks"] for r in summary.values()),
        },
    }
    return {**data, "result_sha256": digest(data)}
