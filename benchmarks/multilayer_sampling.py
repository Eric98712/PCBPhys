"""Check the far-end sampler independently, from a P2 electrostatic solution to voltage.

For the specific two six-layer lines here the two near ports are both terminated
in 50 ohms. We can eliminate the near boundary analytically in the modal basis.
No PCBPhys field values, S matrices, termination routines or FFTs enter the P2
prediction. The coincident fast cross section is a separate numerical control.
"""

from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.special import ndtri, roots_legendre

from pcbphys.contract import digest

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "artifacts/multilayer/reference"
LINES = ("buried-6", "buried-6-wide")
PF = (2, 5, 10)
START_PS, STOP_PS, STEP_PS = 300.0, 650.0, 0.25
RISE_PS = 280.0
SIGMA = RISE_PS / (2 * ndtri(0.9))
R0, RFAR = 50.0, 1e6


def loaded_voltage(modes, omega, capacitance_pf):
    """Far quiet voltage divided by incident wave. Units are ohms, ps, rad/ps, pF."""
    modes = np.asarray(modes, float)
    if modes.shape != (2, 2) or not np.isfinite(modes).all() or np.any(modes <= 0):
        raise ValueError("Need two positive [Z, delay] rows in even, odd order")
    if not np.isfinite(capacitance_pf) or capacitance_pf < 0:
        raise ValueError("Invalid capacitance")
    z, delay = modes.T
    w = np.asarray(omega, float)[..., None]
    theta = w * delay
    cos = np.cos(theta)
    js = 1j * np.sin(theta)
    # Vnear + R0 Inear = A Vfar + B Ifar. Far currents point into their loads.
    a = cos + (R0 / z) * js
    b = z * js + R0 * cos
    k = a + b / R0
    p = a + b * (1 / RFAR + 1j * w * capacitance_pf)
    den = k[..., 0] * p[..., 1] + k[..., 1] * p[..., 0]
    if not np.isfinite(den).all() or np.any(abs(den) < 1e-10):
        raise ArithmeticError("Invalid modal load equations")
    return 2 * (k[..., 1] - k[..., 0]) / den


def samples(modes, capacitance_pf, times_ps, *, order=24, cutoff=9):
    """Integrate positive frequencies in unit panels of x=omega*sigma.

    The transfer vanishes at DC so the half-step distribution makes no
    contribution. Direct Gauss-Legendre integration has no periodic wraparound.
    """
    node, weight = roots_legendre(order)
    x = ((node + 1) / 2 + np.arange(cutoff)[:, None]).ravel()
    omega = x / SIGMA
    kernel = np.tile(weight / 2, cutoff) * np.exp(-0.5 * x**2) / (1j * np.pi * x)
    kernel *= loaded_voltage(modes, omega, capacitance_pf)
    t = np.atleast_1d(times_ps)
    return (np.exp(1j * np.outer(t, omega)) @ kernel).real


def _sha(path):
    return sha256(path.read_bytes()).hexdigest()


def _peak(t, v):
    j = int(np.argmax(abs(v)))
    return {"peak_v": float(abs(v[j])), "signed_v": float(v[j]), "at_ps": float(t[j])}


def _case(report, field, pf):
    td = report["time"]
    time = np.asarray(td["time_ps"])
    wave = np.asarray(td["loaded_victim"]["far_v"])
    mask = (time >= 0) & (time <= 1500)
    sample_t = time[mask]
    in_window = (time > START_PS) & (time < STOP_PS)
    sample_window = np.r_[START_PS, time[in_window], STOP_PS]
    fast = _peak(sample_window, np.interp(sample_window, time, wave))
    fine_t = np.linspace(START_PS, STOP_PS, 1 + round((STOP_PS - START_PS) / STEP_PS))
    t = np.r_[sample_t, fine_t]

    def integrate(modes):
        result = samples(modes, pf, t)
        alternate = samples(modes, pf, t, order=16, cutoff=8)
        return {
            **_peak(fine_t, result[len(sample_t) :]),
            "quadrature_change_v": float(np.max(abs(result - alternate))),
            "max_waveform_difference_v": float(np.max(abs(result[: len(sample_t)] - wave[mask]))),
        }

    control = integrate(field["fast"])
    refs = [{"n": r["n"], **integrate(r["values"])} for r in field["triangles"]]
    return {
        "si_result_sha256": report["result_sha256"],
        "si": fast,
        "same_modes_quadrature": control,
        "p2_quadrature": refs,
        "peak_difference_v": abs(refs[-1]["peak_v"] - fast["peak_v"]),
        "p2_refinement_v": abs(refs[-1]["peak_v"] - refs[-2]["peak_v"]),
        "sample_step_change_v": abs(control["peak_v"] - fast["peak_v"]),
    }


def benchmark():
    from benchmarks.external.multilayer_spice import cases

    src = BASE / "triangles.json"
    tri = json.loads(src.read_bytes())
    rows = {}
    if tri["columns"] != ["z_ohm", "delay_ps"] or tri["rows"] != ["even", "odd"]:
        raise ValueError("P2 column or mode order")
    outputs = dict(cases())
    for name in LINES:
        field = tri["records"][name]
        for pf in PF:
            key = f"{name}-{pf}pF"
            report = outputs[key]
            spec = report["specification"]
            (section,) = report["sections"]
            if (
                spec["reference_ohm"] != R0
                or spec["edge"]["rise_ps"] != RISE_PS
                or spec["edge"]["incident_v"] != 1.0
                or spec["loss"]["model"] != "lossless"
                or spec["victim"]["near"] != {"resistance_ohm": R0, "capacitance_pf": 0.0}
                or spec["victim"]["far"] != {"resistance_ohm": RFAR, "capacitance_pf": pf}
                or section["length_mm"] != tri["length_mm"]
            ):
                raise ValueError("Line or load outside the independent experiment")
            modes = np.column_stack([section["z_quasistatic_ohm"], section["flight_ps"]])
            np.testing.assert_allclose(modes, field["fast"], rtol=1e-11, atol=0)
            rows[key] = _case(report, field, pf)
    pairs = {}
    for pf in PF:
        narrow, wide = [rows[f"{name}-{pf}pF"] for name in LINES]
        pairs[str(pf)] = {
            "si_reduction_fraction": 1 - wide["si"]["peak_v"] / narrow["si"]["peak_v"],
            "p2_reduction_fraction": 1
            - wide["p2_quadrature"][-1]["peak_v"] / narrow["p2_quadrature"][-1]["peak_v"],
            "all_meshes_wide_lower": all(
                b["peak_v"] < a["peak_v"]
                for a, b in zip(narrow["p2_quadrature"], wide["p2_quadrature"], strict=True)
            ),
        }
    summary = {
        k: max(r[k] for r in rows.values())
        for k in ("peak_difference_v", "p2_refinement_v", "sample_step_change_v")
    }
    summary.update(
        max_waveform_difference_v=max(
            r["p2_quadrature"][-1]["max_waveform_difference_v"] for r in rows.values()
        ),
        max_quadrature_change_v=max(
            item["quadrature_change_v"]
            for r in rows.values()
            for item in [*r["p2_quadrature"], r["same_modes_quadrature"]]
        ),
        all_meshes_wide_lower=all(p["all_meshes_wide_lower"] for p in pairs.values()),
    )
    body = {
        "format": "pcbphys.multilayer.sampling/1",
        "script_sha256": _sha(Path(__file__)),
        "triangles_sha256": _sha(src),
        "summary": summary,
        "rows": rows,
        "pairs": pairs,
        "window_ps": [START_PS, STOP_PS],
        "window_sample_ps": STEP_PS,
        "waveform_check_ps": [0, 1500],
        "scope": "P2 electrostatics and independent uniform lossless modal boundary equations with positive-frequency quadrature. Three capacitances, no hardware, package or ADC model. Sampled peaks only.",
    }
    return {**body, "result_sha256": digest(body)}


if __name__ == "__main__":
    result = benchmark()
    (BASE / "sampling.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8", newline="\n"
    )
    print(result["summary"])
    print(result["pairs"])
