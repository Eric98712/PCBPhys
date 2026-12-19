"""Exact rectangular-bit Fourier coefficients and periodic, clock-referenced eye metrics."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.fft import fft, irfft
from scipy.special import ndtri

from .schema import EyeTask

_SIGMA_FACTOR = 2 * ndtri(0.9)
_BANDWIDTH = 2.2  # Gaussian impulse magnitude below 5e-7 above this multiple of 1/tr
_CHECK_BANDWIDTH = 1.8
_SAMPLES_PER_RISE = 32
_MAX_SAMPLES_PER_UI = 4096


class UnresolvedEye(ArithmeticError):
    def __init__(self, code: str, message: str):
        super().__init__(message)
        self.code = code


def prbs7() -> np.ndarray:
    """One full 127-bit period, b[n+7] = b[n+6] XOR b[n], seed 1111111."""
    bits = [1] * 7
    for _ in range(127 - 7):
        bits.append(bits[-1] ^ bits[-7])
    return np.array(bits, dtype=np.int8)


@dataclass(frozen=True)
class Drive:
    bits: np.ndarray
    samples_per_ui: int
    frequency_hz: np.ndarray
    coefficients: np.ndarray
    check_bins: int
    tail_abs: float

    def period(self, transfer: np.ndarray, delay_ps: float, *, cut: bool = False) -> np.ndarray:
        """V(t + flight) / incident swing over one steady period. No phase optimization."""
        if transfer.shape != self.frequency_hz.shape:
            raise ValueError("Provide one through coefficient per PRBS harmonic")
        spectrum = (
            self.coefficients * transfer * np.exp(2j * np.pi * self.frequency_hz * (delay_ps * 1e-12))
        )
        if cut:
            spectrum = spectrum[: self.check_bins + 1]
        # All unused bins up to Nyquist are zero. Inverse Fourier series has no 1/N.
        y = irfft(spectrum, n=len(self.bits) * self.samples_per_ui, norm="forward")
        if not np.all(np.isfinite(y)):
            raise ArithmeticError("Nonfinite matched-channel waveform")
        return y


def make_drive(job: EyeTask) -> Drive:
    bits = prbs7()
    rise_ps = job.channel.edge.rise_ps
    required = math.ceil(_SAMPLES_PER_RISE * job.ui_ps / rise_ps)
    n = max(job.samples_per_ui, 1 << (required - 1).bit_length())
    if n > _MAX_SAMPLES_PER_UI:
        raise UnresolvedEye(
            "sampling_budget",
            "Resolving the edge at 32 samples per rise would exceed 4096 samples per UI",
        )
    spacing = job.bitrate_bps / len(bits)
    bins = math.floor(_BANDWIDTH * 1e12 / (spacing * rise_ps))
    if bins < 1:
        raise UnresolvedEye("no_ac_harmonics", "Input bandwidth lies below the PRBS fundamental")
    k = np.arange(bins + 1)
    f = spacing * k
    frac = k / len(bits)
    # Exact Fourier series of a zero-order hold on [i UI, (i+1) UI). Sampling a
    # staircase first would introduce a sample-dependent half-bin delay.
    levels = bits - 0.5
    hold = np.exp(-1j * np.pi * frac) * np.sinc(frac)
    hold[(k > 0) & (k % len(bits) == 0)] = 0
    impulse = np.exp(-0.5 * (2 * np.pi * f * rise_ps * 1e-12 / _SIGMA_FACTOR) ** 2)
    coefficients = fft(levels, norm="forward")[k % len(bits)] * hold * impulse
    # For a step train |c_k| <= total variation / (2 pi k). Include the
    # first omitted term plus an integral bound for the remaining Gaussian tail.
    # The same bound applies after an ideal matched, passive channel (|H| <= 1).
    variation = float(np.sum(abs(levels - np.roll(levels, 1))))
    x = 0.5 * (2 * np.pi * spacing * (bins + 1) * rise_ps * 1e-12 / _SIGMA_FACTOR) ** 2
    tail_abs = variation / math.pi * math.exp(-x) * (1 / (bins + 1) + 0.5 / x)
    check_bins = math.floor(_CHECK_BANDWIDTH * 1e12 / (spacing * rise_ps))
    return Drive(bits, n, f, coefficients, check_bins, float(tail_abs))


def _crossing(signed: np.ndarray, n: int, direction: int) -> float:
    """Nearest zero from the centre, interpolating each bit separately."""
    mid = n // 2
    order = mid + direction * np.arange(1, mid + 1)
    bad = np.flatnonzero(np.min(signed[:, order], axis=0) <= 0)
    if not len(bad):
        return 0.5 * direction
    q = order[bad[0]]
    p = q - direction
    mask = signed[:, q] <= 0
    fraction = np.min(signed[mask, p] / (signed[mask, p] - signed[mask, q]))
    return float((p + direction * fraction - mid) / n)


def measure(period_v: np.ndarray, bits: np.ndarray, ui_ps: float) -> dict:
    """Worst-pattern opening at fixed nominal centre and 0 V threshold."""
    n, remainder = divmod(len(period_v), len(bits))
    if remainder or n < 2 or n % 2:
        raise ValueError("An integral, even number of samples per bit is required")
    rows = period_v.reshape(len(bits), n)
    centers = rows[:, n // 2]
    ones = np.flatnonzero(bits == 1)
    zeros = np.flatnonzero(bits == 0)
    i = int(ones[np.argmin(centers[ones])])
    j = int(zeros[np.argmax(centers[zeros])])
    high, low = float(centers[i]), float(centers[j])
    signed = np.column_stack((rows, np.roll(rows[:, 0], -1))) * (2 * bits[:, None] - 1)
    missed = int(np.sum(signed[:, n // 2] <= 0))
    if missed:
        left, right = None, None
    else:
        left = _crossing(signed, n, -1)
        right = _crossing(signed, n, +1)
    return eye_metrics(high, low, i, j, missed, left, right, ui_ps)


def eye_metrics(high, low, i, j, missed, left, right, ui_ps) -> dict:
    """The same voltage, clock and closed-eye conventions for both backends."""
    width = 0.0 if missed else right - left
    return {
        "height_v": max(0.0, high - low),
        "signed_height_v": high - low,
        "min_high_v": high,
        "max_low_v": low,
        "min_high_bit": i,
        "max_low_bit": j,
        "sample_margin_v": min(high, -low),
        "bits_outside_decision_at_sample": missed,
        "left_ui": left,
        "right_ui": right,
        "width_ui": width,
        "width_ps": width * ui_ps,
    }


def coarsen(period: np.ndarray, start: int) -> np.ndarray:
    """Keep either even or odd phases, linearly reconstruct the missing samples."""
    result = period.copy()
    kept = period[start::2]
    result[1 - start :: 2] = (kept + np.roll(kept, 2 * start - 1)) / 2
    return result
