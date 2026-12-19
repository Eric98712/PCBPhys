"""Band-limited, matched step responses evaluated directly from the line model."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.fft import irfft, next_fast_len
from scipy.special import ndtr, ndtri

from ..core import current
from .network import Line, modal_network
from .schema import Edge, SiTask, Victim

# The Gaussian impulse spectrum at 2.2/tr is below 5e-7. We zero-pad above
# this frequency instead of interpreting the reporting grid as an FFT grid.
_BW = 2.2
_PER_RISE = 64
_RATIO = 2 * ndtri(0.9)


@dataclass(frozen=True)
class Grid:
    times_ps: np.ndarray
    dt_s: float
    nfft: int
    sigma_s: float
    bandwidth_hz: float


def time_grid(edge: Edge, delay_ps: float) -> Grid:
    if (core := current()) is not None:
        return core.signal.grid(edge, delay_ps)
    rise = edge.rise_ps
    window = edge.window_ps if edge.window_ps is not None else 8 * delay_ps + 6 * rise
    if window < 2 * delay_ps + 3 * rise:
        raise ArithmeticError("Step window must include a round trip and three rise times")
    dt_ps = rise / _PER_RISE
    end = math.ceil(window / dt_ps)
    if end > 32768:
        raise ArithmeticError(
            "Post-trigger record exceeds 32768 intervals. Use a slower edge or shorter route"
        )
    steps = np.arange(-4 * _PER_RISE, end + 1)
    period_n = next_fast_len(2 * (end + 8 * _PER_RISE), real=True)
    return Grid(steps * dt_ps, dt_ps * 1e-12, 2 * period_n, rise * 1e-12 / _RATIO, _BW * 1e12 / rise)


def loaded_victim(modal, f: np.ndarray, reference: float, victim: Victim) -> np.ndarray:
    """Voltages per unit incident wave at ports 2 and 4 for parallel RC loads."""
    left, through, right = modal
    r1, t, r2 = (arr.mean(axis=1) for arr in (left, through, right))
    near, far = ((arr[:, 0] - arr[:, 1]) / 2 for arr in (left, through))
    gn, gf = [
        (1 - y) / (1 + y)
        for port in (victim.near, victim.far)
        for y in [reference * (1 / port.resistance_ohm + 2j * np.pi * f * port.capacitance_pf * 1e-12)]
    ]
    # (I - S_vv Gamma) b_v = S_va. V_v = (I + Gamma)b_v.
    a, d = 1 - r1 * gn, 1 - r2 * gf
    den = a * d - t * t * gn * gf
    if np.min(abs(den)) < 1e-9:
        raise ArithmeticError("Ill-conditioned passive victim terminations")
    return np.stack(
        [(1 + gn) * (d * near + t * gf * far) / den, (1 + gf) * (a * far + t * gn * near) / den]
    )


def _transfer(lines: list[Line], job: SiTask, f: np.ndarray) -> np.ndarray:
    modal = modal_network(lines, f, job.reference_ohm, job.loss)
    left, through, _ = modal
    if job.lines == 1:
        return np.stack([left[:, 0], through[:, 0]], axis=0)
    # Single-ended aggressor on port 1. Also keep the odd-mode TDR/to load
    # for a differential stimulus with opposite incident voltages.
    standard = np.stack(
        [
            (left[:, 0] + left[:, 1]) / 2,
            (through[:, 0] + through[:, 1]) / 2,
            (left[:, 0] - left[:, 1]) / 2,
            (through[:, 0] - through[:, 1]) / 2,
            left[:, 1],
            through[:, 1],
        ],
        axis=0,
    )
    if job.victim:
        return np.vstack([standard, loaded_victim(modal, f, job.reference_ohm, job.victim)])
    return standard


def _integrate(h: np.ndarray, f: np.ndarray, grid: Grid, n: int) -> np.ndarray:
    """Integrate the periodic Gaussian impulse response from t=-4tr.

    Restore the DC ramp exactly. Differencing at the two endpoints removes
    the unknown constant of integration and the artificial delay offset.
    """
    spectrum = np.zeros((h.shape[0], n // 2 + 1), complex)
    omega = 2 * np.pi * f[1:]
    spectrum[:, 1 : len(f)] = h[:, 1:] * (np.exp(-0.5 * (omega * grid.sigma_s) ** 2) / (1j * omega))
    integral = irfft(spectrum, n=n, axis=-1) / grid.dt_s
    steps = np.arange(len(grid.times_ps)) - 4 * _PER_RISE
    relative = integral[:, steps] - integral[:, steps[0], None]
    return relative + h[:, 0, None].real * ((steps - steps[0]) / n)


def waveforms(lines: list[Line], job: SiTask, grid: Grid, *, check_wrap: bool, lane="step"):
    if (core := current()) is not None:
        return core.signal.waveforms(lines, job, grid, check_wrap, lane)
    n = grid.nfft
    bins = math.floor(grid.bandwidth_hz * grid.dt_s * n)
    f = np.arange(0, bins + 1) / (grid.dt_s * n)
    h = _transfer(lines, job, f)
    waves = _integrate(h, f, grid, n)
    diagnostics = {}
    if check_wrap:
        short = _integrate(h[:, ::2], f[::2], grid, n // 2)
        diagnostics = {
            "period_ps": n * grid.dt_s * 1e12,
            "frequency_step_hz": float(f[1]),
            "highest_bin_hz": float(f[-1]),
            "dt_ps": grid.dt_s * 1e12,
            "samples_per_rise": _PER_RISE,
            "wrap_change_abs": float(np.max(np.abs(waves - short))),
            "precursor_max_abs": float(np.max(np.abs(waves[:, grid.times_ps < -2 * job.edge.rise_ps]))),
        }
    if not np.all(np.isfinite(waves)):
        raise ArithmeticError("Nonfinite step response")
    return waves, diagnostics


def wave_metrics(waves: np.ndarray, edge: Edge) -> dict[str, float]:
    if (core := current()) is not None:
        return core.signal.peaks(waves, edge)[0]
    metrics = {
        "max_reflected_fraction": float(np.max(abs(waves[0]))),
        "max_through_v": float(np.max(waves[1]) * edge.incident_v),
    }
    if len(waves) > 2:
        metrics.update(
            {
                "next_peak_v": float(np.max(abs(waves[2])) * edge.incident_v),
                "fext_peak_v": float(np.max(abs(waves[3])) * edge.incident_v),
                "max_differential_reflected_fraction": float(np.max(abs(waves[4]))),
            }
        )
    if len(waves) == 8:
        metrics["loaded_near_peak_v"] = float(np.max(abs(waves[6])) * edge.incident_v)
        metrics["loaded_far_peak_v"] = float(np.max(abs(waves[7])) * edge.incident_v)
    return metrics


def _tdr(rho, zref):
    # This is apparent TDR impedance, not a layer-by-layer inversion.
    if (core := current()) is not None:
        return core.signal.tdr(rho, zref)
    return [float(zref * (1 + r) / (1 - r)) if abs(r) < 1 - 1e-9 else None for r in rho]


def time_report(waves: np.ndarray, grid: Grid, job: SiTask) -> dict:
    v = job.edge.incident_v
    native = current()
    peaks = native.signal.peaks(waves, job.edge)[1] if native is not None and job.lines == 2 else None

    def signed(labels, first, offset):
        result = {}
        for j, label in enumerate(labels):
            if peaks is None:
                trace = waves[first + j]
                i = np.argmax(np.abs(trace))
                value = float(trace[i] * v)
            else:
                i = peaks.at[offset + j]
                value = peaks.signed_v[offset + j]
            result[label] = {"time_ps": float(grid.times_ps[i]), "voltage_v": value}
        return result

    result = {
        "time_ps": grid.times_ps.tolist(),
        "incident_v": (ndtr(grid.times_ps * 1e-12 / grid.sigma_s) * v).tolist(),
        "reflected_v": (waves[0] * v).tolist(),
        "through_v": (waves[1] * v).tolist(),
        "tdr_ohm": _tdr(waves[0], job.reference_ohm),
        "zero": "incident_50_percent",
        "termination": "matched_real_all_ports",
        "shape": "gaussian_step_10_90",
    }
    if job.lines == 2:
        result.update(
            {
                "next_v": (waves[2] * v).tolist(),
                "fext_v": (waves[3] * v).tolist(),
                "differential_tdr_ohm": _tdr(waves[4], 2 * job.reference_ohm),
                "odd_through_fraction": waves[5].tolist(),
                "signed_peaks": signed(("next", "fext"), 2, 0),
            }
        )
    if job.victim:
        result["loaded_victim"] = {
            "termination": "parallel_rc_each_end_matched_aggressor",
            "near_v": (waves[6] * v).tolist(),
            "far_v": (waves[7] * v).tolist(),
            "signed_peaks": signed(("near", "far"), 6, 2),
        }
    return result
