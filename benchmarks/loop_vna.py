"""Stress-test a low-band odd-mode extraction on two public VNA line measurements.

The 15 and 10 mm lines are held out of BOTH mTRL calibrations. They are NOT
slot or via specimens. A reference-impedance-normalized slope measured in ps
equals the delay only in the matched, lossless low-frequency line limit.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from pcbphys.contract import decode
from pcbphys.loops.evaluate import loop_code_hash
from pcbphys.loops.observe import _fit, _odd

ROOT = Path(__file__).resolve().parents[1]
EXPERIMENT = ROOT / "validation/measurements/mtrl"
FREQ = np.arange(2, 11, dtype=float) * 50e6
CAL = (0, 1, 4)
TEST = (3, 2)


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _delay_fit(f, ps):
    """Re-use identical regression weights without treating time as inductance."""
    raw, issues = _fit(f, ps)
    if issues or not np.all(np.isfinite(ps)):
        raise ArithmeticError(f"Invalid reference band: {issues}")
    return {
        "intercept_ps": raw["delta_nh"],
        "low_band_ps": raw["lower_band_nh"],
        "fit_change_ps": raw["fit_change_nh"],
        "peak_residual_ps": raw["peak_residual_nh"],
        "values_ps": raw["apparent_delta_nh"],
    }


def _chain(s):
    """ABCD for a common normalized reference. No assumption of reciprocity."""
    a, b, c, d = s[:, 0, 0], s[:, 0, 1], s[:, 1, 0], s[:, 1, 1]
    if min(abs(c)) < 1e-6:
        raise ArithmeticError("Degenerate transmission")
    return np.stack(
        [
            (1 + a) * (1 - d) + b * c,
            (1 + a) * (1 + d) - b * c,
            (1 - a) * (1 - d) - b * c,
            (1 - a) * (1 + d) + b * c,
        ],
        axis=-1,
    ).reshape(-1, 2, 2) / (2 * c[:, None, None])


def _odd_slope(f, a, b):
    za, da, ea = _odd(a, 1.0)
    zb, db, eb = _odd(b, 1.0)
    if ea or eb:
        raise ArithmeticError(f"Port checks failed: {ea}, {eb}")
    return 1e12 * (za - zb).imag / (np.pi * f), [da, db]


def _line_methods(f, a, b, phase_per_m, delta_m):
    """Analyze long minus short. Assumes a small positive unwrapped delay."""
    factor = 1e12 / (2 * np.pi * f)
    odd, diag = _odd_slope(f, a, b)
    # Algebraic counterfactual to expose reflection sensitivity, not a calibration.
    offdiagonal = 1 - np.eye(2)
    zero, _ = _odd_slope(f, a * offdiagonal, b * offdiagonal)
    # For common left and right error boxes A and B, T_long T_short^-1
    # is similar to T_difference. Eigenangles avoid assuming a perfect match.
    eig = np.linalg.eigvals(_chain(a) @ np.linalg.inv(_chain(b)))
    angles = np.angle(eig)
    if np.max(abs(angles)) > np.pi / 2 or np.any(np.prod(angles, axis=1) >= 0):
        raise ArithmeticError("Ambiguous low-band eigenphase branch")
    methods = {
        "odd": odd,
        "forward_phase": np.angle(b[:, 1, 0] / a[:, 1, 0]) * factor,
        "reverse_phase": np.angle(b[:, 0, 1] / a[:, 0, 1]) * factor,
        "chain_eigenphase": 0.5 * np.ptp(angles, axis=1) * factor,
        "calibration_gamma": phase_per_m * delta_m * factor,
        "zero_reflection_diagnostic": zero,
        "reflection_effect": odd - zero,
    }
    fits = {key: _delay_fit(f, y) for key, y in methods.items()}
    contrast = fits["odd"]["intercept_ps"] - fits["chain_eigenphase"]["intercept_ps"]
    return {
        "ports": diag,
        "peak_reflection": float(max(abs(np.diagonal(s, axis1=1, axis2=2)).max() for s in (a, b))),
        "min_eigenvalue_gap": float(np.min(abs(eig[:, 0] - eig[:, 1]))),
        "fits": fits,
        "odd_minus_chain_ps": contrast,
        "relative_to_chain": contrast / fits["chain_eigenphase"]["intercept_ps"],
    }


def _synthetic(f):
    # Exactly matched lines with known 90 and 60 ps delay. Exercises all factors of two.
    def line(delay):
        t = np.exp(-2j * np.pi * f * 1e-12 * delay)
        return t[:, None, None] * (1 - np.eye(2))

    ideal = _line_methods(f, line(90), line(60), 2 * np.pi * f * 6e-9, 0.005)
    fits = ideal["fits"]
    return {
        "known_delta_ps": 30.0,
        "odd_ps": fits["odd"]["intercept_ps"],
        "chain_ps": fits["chain_eigenphase"]["intercept_ps"],
        "forward_ps": fits["forward_phase"]["intercept_ps"],
    }


def evaluate():
    from skrf.calibration import NISTMultilineTRL, TUGMultilineTRL
    from validation import rf

    lines, lengths, switch, short, _ = rf.load()
    if set(CAL) & set(TEST) or set(CAL + TEST) != set(range(len(lines))):
        raise ArithmeticError("Reference and test lines must be disjoint")
    if not np.allclose(lines[0].f[: len(FREQ)], FREQ, rtol=0, atol=1e-4):
        raise ArithmeticError("Unexpected measurement grid")
    lines = [s[: len(FREQ)] for s in lines]
    short = short[: len(FREQ)]
    switch = tuple(s[: len(FREQ)] for s in switch)
    reference = [lines[i] for i in CAL]
    standards = [lengths[i] for i in CAL]
    a, b = TEST
    delta_m = lengths[a] - lengths[b]
    common = {"er_est": rf.TRL_ER_EST, "switch_terms": switch}
    calibrations = {
        "TUG": TUGMultilineTRL(
            line_meas=reference, line_lengths=standards, reflect_meas=short, reflect_est=-1, **common
        ),
        "NIST": NISTMultilineTRL(
            measured=[reference[0], short, *reference[1:]], Grefls=[-1], l=standards, **common
        ),
    }
    result = {}
    for name, cal in calibrations.items():
        left, right = (cal.apply_cal(lines[i]) for i in TEST)
        result[name] = _line_methods(left.f, left.s, right.s, cal.gamma.imag, delta_m)
    manifest = EXPERIMENT / "provenance.json"
    upstream = decode(manifest.read_bytes())
    return {
        "format": "pcbphys.loop.vna-lines/1",
        "evidence": "measured_uniform_lines_only",
        "hardware_validation": "not_established",
        "processor_sha256": _sha(__file__),
        "loader_sha256": _sha(rf.__file__),
        "manifest_sha256": _sha(manifest),
        "upstream": upstream["upstream"],
        "revision": upstream["revision"],
        "code_sha256": loop_code_hash(),
        "calibration_lengths_mm": [1e3 * x for x in standards],
        "held_out_lengths_mm": [1e3 * lengths[i] for i in TEST],
        "frequency_hz": lines[0].f.tolist(),
        "matched_control": _synthetic(FREQ),
        "calibrations": result,
        "odd_intercept_spread_ps": abs(
            result["TUG"]["fits"]["odd"]["intercept_ps"] - result["NIST"]["fits"]["odd"]["intercept_ps"]
        ),
        "limitations": [
            "Both calibrations use the same acquisition and share systematic errors.",
            "No absolute impedance assumption, no conversion to PCB inductance or hardware verdict.",
            "Odd response, transmission phase and propagation constant are distinct observables.",
            "Removing reflection is a sensitivity calculation, not a correction to the data.",
            "Eigenphase requires a common fixture, single-mode line and well-separated eigenvalues.",
        ],
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("-o", type=Path, default=ROOT / "artifacts/loop/reference/vna-lines.json")
    args = cli.parse_args()
    data = evaluate()
    args.o.parent.mkdir(exist_ok=True, parents=True)
    args.o.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("Matched control (ps)", data["matched_control"])
    for key, item in data["calibrations"].items():
        print(key, {k: v["intercept_ps"] for k, v in item["fits"].items()})
