"""One public stepped-line DUT. No fitting, absolute TRL impedance inference or frequency extrapolation."""

from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from pcbphys.si import solve
from pcbphys.si.analysis import si_code_hash

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "artifacts/si/reference/vna.json"


def _score(pred, reference, mask):
    return {
        name: float(np.mean(np.abs(abs(pred[mask, i, 0]) - abs(reference[mask, i, 0]))))
        for i, name in enumerate(("s11_mag_mae", "s21_mag_mae"))
    }


def _transfer(rf, reference, narrow):
    """Exploratory sibling-line transfer, no calibration from the step DUT.

    Use only the four shortest reference lines for both gamma and this DUT's
    calibration. Keep reference attenuation, scale beta by the nominal
    quasi-static delay ratio. A frequency-independent discontinuity remains.
    """
    from skrf.calibration import TUGMultilineTRL

    lines, lengths, switch, short, dut = rf.load()
    calibration = TUGMultilineTRL(
        line_meas=lines[:-1],
        line_lengths=lengths[:-1],
        er_est=rf.TRL_ER_EST,
        reflect_meas=short,
        reflect_est=-1,
        switch_terms=switch,
    )
    measured = calibration.apply_cal(dut)
    ratio = narrow["flight_ps"][0] / reference["flight_ps"][0]
    gamma = calibration.gamma
    if not np.isfinite(gamma).all() or np.any(gamma.real < 0) or np.any(gamma.imag <= 0):
        raise ArithmeticError("Invalid reference propagation constant")
    rho = narrow["ideal_entrance_reflection"][0]
    flight = np.exp(-rf.LENGTH_M * (gamma.real + 1j * ratio * gamma.imag))
    den = 1 - (rho * flight) ** 2
    pred = np.empty_like(measured.s)
    pred[:, 0, 0] = pred[:, 1, 1] = rho * (1 - flight**2) / den
    pred[:, 1, 0] = pred[:, 0, 1] = flight * (1 - rho**2) / den
    return pred, measured.s, ratio


def benchmark():
    from skrf import __version__ as skrf_version
    from validation import rf

    tug, nist = rf.calibrate()
    f = tug.f
    if not np.allclose(f, np.linspace(1e8, 14e9, 279), rtol=0, atol=1e-3):
        raise ValueError("Unexpected kit sweep")
    if not np.isfinite(tug.s).all() or not np.isfinite(nist.s).all():
        raise ValueError("Nonfinite calibration")
    manifest = rf.DATA / "provenance.json"
    meta = json.loads(manifest.read_bytes())
    # Model the same real voltage-wave reference with the same extraction method.
    # Geometry and er are inherited from the pre-existing validation protocol.
    task = {
        "format": "pcbphys.si/1",
        "name": "mTRL line geometry, no fit",
        "stackup": {
            "kind": "microstrip",
            "height_mm": rf.HEIGHT_MM,
            "thickness_mm": 0.0,
            "er": rf.ER,
            "source": "Nominal board thickness as h, assumed er, ideal sheet",
        },
        "loss": {"model": "lossless"},
        "settings": {"resolution": 16, "extent_h": 96},
        "sweep": {"start_hz": 1e8, "stop_hz": 1e9, "points": 19},
        "reference_ohm": 50.0,
        "segments": [{"width_mm": rf.REF_WIDTH_MM, "length_mm": rf.LENGTH_M * 1e3}],
    }
    ref = solve(task)
    if ref["status"] != "ok":
        raise ArithmeticError("Reference extraction failed")
    zref = ref["sections"][0]["z_quasistatic_ohm"][0]
    task = {
        **task,
        "reference_ohm": zref,
        "segments": [{"width_mm": rf.WIDTH_MM, "length_mm": rf.LENGTH_M * 1e3}],
        "sweep": {"start_hz": float(f[0]), "stop_hz": float(f[-1]), "points": len(f)},
    }
    report = solve(task)
    # Intentionally retain the out-of-domain diagnostic sweep. It cannot be
    # exported or accepted as an SI score. Also solve the reported low band alone.
    if "sweep" not in report:
        raise ArithmeticError(report["quality"])
    low = solve({**task, "sweep": {"start_hz": 1e8, "stop_hz": 6e9, "points": 119}})
    data = report["sweep"]
    np.testing.assert_allclose(data["frequency_hz"], f, rtol=0, atol=1e-3)
    pred = np.array(data["s_real"]) + 1j * np.array(data["s_imag"])
    np.testing.assert_allclose(low["sweep"]["s_real"], pred[:119].real, rtol=1e-11, atol=1e-12)
    transfer, cal4, ratio = _transfer(rf, ref["sections"][0], report["sections"][0])
    bands = {}
    for name, mask in (("0.1-6GHz", f <= 6e9), ("above6-14GHz", f > 6e9)):
        bands[name] = {
            "points": int(mask.sum()),
            "model_vs_tug": _score(pred, tug.s, mask),
            "nist_vs_tug": _score(nist.s, tug.s, mask),
            "model_vs_four_standard_cal": _score(pred, cal4, mask),
            "transfer_vs_four_standard_cal": _score(transfer, cal4, mask),
        }
    curves = {"model": pred, "tug": tug.s, "nist": nist.s, "transfer": transfer, "tug4": cal4}
    return {
        "format": "pcbphys.si.vna/1",
        "code_sha256": si_code_hash(),
        "skrf": skrf_version,
        "source": {
            "url": meta["upstream"],
            "revision": meta["revision"],
            "manifest_sha256": sha256(manifest.read_bytes()).hexdigest(),
            "calibration_sha256": sha256((ROOT / "validation/rf.py").read_bytes()).hexdigest(),
            "benchmark_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        },
        "task": task,
        "reference_width_mm": rf.REF_WIDTH_MM,
        "nominal_zref_ohm": zref,
        "narrow_z_ohm": report["sections"][0]["z_quasistatic_ohm"][0],
        "transfer": {
            "delay_ratio": ratio,
            "standards_mm": [0, 2.5, 10, 15],
            "scope": "Exploratory reuse of same-kit measured propagation. No extra independent DUT or extended validity.",
        },
        "status_low_band": low["status"],
        "status_full_band": report["status"],
        "quality_full_band": report["quality"],
        "bands": bands,
        "features": {name: rf.features(f * 1e-9, s[:, 0, 0]) for name, s in curves.items()},
        "frequency_hz": f.tolist(),
        "curves": {
            name: {"s11_abs": np.abs(s[:, 0, 0]).tolist(), "s21_abs": np.abs(s[:, 1, 0]).tolist()}
            for name, s in curves.items()
        },
        "held_out_50mm": rf.held_out_line(),
        "scope": "One public DUT, two calibrations of the same measurements. Linear-magnitude differences, not dB. Out-of-scope points for diagnosis only.",
    }


if __name__ == "__main__":
    result = benchmark()
    DEST.parent.mkdir(parents=True, exist_ok=True)
    DEST.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(result["status_low_band"], result["status_full_band"], result["features"], result["bands"])
