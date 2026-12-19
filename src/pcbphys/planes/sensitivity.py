"""Dominant interior |Z| peak tracking under one-at-a-time component changes."""

from __future__ import annotations

from math import log, log1p

import numpy as np

from ..pdn.cavity import Unsupported


def _locate(f, amplitude, radius):
    k = int(np.argmax(amplitude))
    lower = float(np.max(amplitude - radius))
    upper = float(np.max(amplitude + radius))
    n = len(f)
    reason = "unresolved_peak", "No isolated dominant interior peak within the numerical guard"
    if k == 0 or k == n - 1 or lower <= 0:
        raise Unsupported(*reason)
    candidates = np.flatnonzero(amplitude + radius >= lower)
    lo, hi = int(candidates[0]), int(candidates[-1])
    if not lo or hi + 1 == n or f[hi + 1] > 1.25 * f[lo - 1] or len(candidates) != hi - lo + 1:
        raise Unsupported(*reason)
    # Record the number and position of materially competing peaks on each
    # side. A switch in dominance must not appear as a component derivative.
    neighbours = []
    for sign in (-1, 1):
        valley = amplitude[k]
        found = []
        for i in range(k + sign, n if sign > 0 else -1, sign):
            valley = min(valley, amplitude[i])
            if (
                0 < i < n - 1
                and amplitude[i - 1] < amplitude[i] >= amplitude[i + 1]
                and amplitude[i] >= 0.1 * amplitude[k]
                and valley <= 0.998 * amplitude[i]
            ):
                found.append(f[i])
        if valley > 0.998 * amplitude[k]:
            raise Unsupported(*reason)
        neighbours.append(found)
    peak = (f[k], amplitude[k], f[lo - 1], f[hi + 1], lower, upper)
    return tuple(map(float, peak)), neighbours


def _slopes(peaks, d, index):
    values, lower, upper = [], [], []
    for i, step in enumerate((d, d / 2)):
        a, b = peaks[i], peaks[4 - i]
        denom = log1p(step) - log1p(-step)
        j = 2 + 2 * index
        values.append((log(b[index]) - log(a[index])) / denom)
        lower.append((log(b[j]) - log(a[j + 1])) / denom)
        upper.append((log(b[j + 1]) - log(a[j])) / denom)
    drift = abs(values[0] - values[1])
    return values[1], values[0], min(lower) - drift, max(upper) + drift


def reference_change(curves, d):
    peaks, neighbours = zip(*(_locate(*curve) for curve in curves), strict=True)
    base = peaks[2][0]
    before, after = neighbours[2]
    for peak, (left, right) in zip(peaks, neighbours, strict=True):
        f = peak[0]
        if (
            len(left) != len(before)
            or len(right) != len(after)
            or abs(log(f / base)) > 3 * d
            or (before and f * f <= before[0] * base)
            or (after and f * f >= after[0] * base)
        ):
            raise Unsupported("peak_switch", "Dominant peak identity changed during perturbation")
    return peaks, _slopes(peaks, d, 0), _slopes(peaks, d, 1)


def _slope(values, peaks, column):
    half, full, lo, hi = values
    if lo <= 0 <= hi:
        return {"status": "abstain", "reason": "direction_within_numerical_resolution"}
    # A positive central secant can straddle a local maximum. Only publish
    # direction if the five nominal peak samples also follow that direction.
    adjacent = np.diff([point[column] for point in peaks])
    if not np.all(adjacent * half > 0):
        return {"status": "abstain", "reason": "nonmonotone_peak_response"}
    return {
        "status": "ok",
        "direction": "increases" if lo > 0 else "decreases",
        "log_slope": half,
        "full_step_log_slope": full,
        "empirical_interval": [lo, hi],
    }


def _extract(scan, index, tolerance):
    samples, _, changes, _ = scan
    amplitude = np.abs(samples.z[:, index])
    radius = samples.delta[:, index] + 1e-8 + 1e-9 * np.maximum(amplitude, samples.goals[:, index])
    if changes[index] > tolerance or not np.isfinite(radius).all():
        raise Unsupported("unresolved_peak", "Peak refinement or spatial truncation is unresolved")
    return samples.f, amplitude, radius


def sensitivity(job, spec, baseline, scanner, change):
    """Repeat every network solve, reusing only the geometry and material-independent basis."""
    col = next(i for i, probe in enumerate(job.probes) if probe.id == spec.probe)
    d = spec.fraction
    base = _extract(baseline, col, job.settings.peak_rtol)
    parts = {p.id: i for i, p in enumerate(job.shunts)}
    positions = {p.id: p.at_mm for p in job.ports}
    results = []
    for variable in spec.variables:
        j = parts[variable.shunt]
        part = job.shunts[j]
        value = getattr(part, variable.parameter)
        row = {
            **variable.model_dump(),
            "port": part.port,
            "at_mm": positions[part.port],
            "nominal": value,
            "root_cause": None,
        }
        try:
            curves = []
            values = []
            for step in (-d, -d / 2, 0.0, d / 2, d):
                perturbed = value * (1 + step)
                values.append(perturbed)
                if step == 0:
                    curves.append(base)
                    continue
                branches = list(job.shunts)
                branches[j] = part.model_copy(update={variable.parameter: perturbed})
                variant = job.model_copy(update={"shunts": branches})
                curves.append(_extract(scanner(variant), col, job.settings.peak_rtol))
            peaks, freq, mag = change(curves, d)
            frequency, magnitude = _slope(freq, peaks, 0), _slope(mag, peaks, 1)
            if frequency["status"] == magnitude["status"] == "abstain":
                reasons = {frequency["reason"], magnitude["reason"]}
                reason = (
                    "nonmonotone_peak_response"
                    if "nonmonotone_peak_response" in reasons
                    else frequency["reason"]
                )
                raise Unsupported(reason, "Neither slope has a stable sign")
            row.update(
                status="ok",
                frequency=frequency,
                magnitude=magnitude,
                samples=[
                    {
                        "value": v,
                        "peak_hz": p[0],
                        "peak_mohm": p[1],
                        "sampled_frequency_window_hz": list(p[2:4]),
                        "sampled_amplitude_window_mohm": list(p[4:6]),
                    }
                    for v, p in zip(values, peaks, strict=True)
                ],
            )
        except Unsupported as exc:
            row.update(status="abstain", reason=exc.reason)
        results.append(row)
    if not any(item["status"] == "ok" for item in results):
        reasons = {item["reason"] for item in results}
        reason = next(iter(reasons)) if len(reasons) == 1 else "no_resolved_sensitivity"
        raise Unsupported(reason, "No component has a resolved sensitivity for the selected peak")
    return {
        "probe": spec.probe,
        "fraction": d,
        "method": "one_at_a_time_two_step_log_secant",
        "tracking": "dominant_interior_magnitude_peak",
        "causal_attribution": False,
        "variables": results,
    }
