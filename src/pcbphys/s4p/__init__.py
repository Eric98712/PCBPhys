"""Check a matched-port prediction against an explicitly mapped pair of S4P files."""

from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..contract import digest
from ..coupling.export import accepted_arrays
from ..feedback import _conditions, _issues, _snapshot, _task
from ..feedback import code_hash as feedback_hash
from .reader import read_s4p
from .schema import RESULT, Observation

__all__ = ["Observation", "check_pair", "code_hash"]
EPSILON = 1e-12


@dataclass(frozen=True)
class _Comparison:
    frequencies: np.ndarray
    observed_s: np.ndarray
    predicted_mag: np.ndarray
    observed_mag: np.ndarray
    record: dict
    reasons: list[str]


def code_hash():
    h = sha256(feedback_hash().encode())
    for path in sorted(Path(__file__).parent.glob("*.py")):
        h.update(path.name.encode())
        h.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def _band(freq, s, cfg):
    def close(a, b):
        return np.isclose(a, b, rtol=1e-12, atol=1e-9)

    endpoints = []
    for hz in (cfg.min_hz, cfg.max_hz):
        indices = np.flatnonzero(close(freq, hz))
        if indices.size != 1:
            raise ValueError("Both band endpoints must occur exactly once on each frequency grid")
        endpoints.append(int(indices[0]))
    a, b = endpoints
    if a >= b:
        raise ValueError("Band requires at least two distinct frequencies")
    return freq[a : b + 1], s[a : b + 1]


def _peak(f, z):
    index = int(abs(z).argmax())
    a = z[index]
    return {
        "magnitude": float(abs(a)),
        "frequency_hz": float(f[index]),
        "response_ri": [float(a.real), float(a.imag)],
    }


def _one(report, model, capture, cfg, metric, base_dir):
    if report["result_sha256"] != capture.prediction_sha256:
        raise ValueError("Manifest and prediction digest disagree")
    f, predicted = _band(*model, cfg)
    actual_f, actual_s, z = read_s4p(base_dir, capture, cfg.provenance)
    if z != report["reference_ohm"] or z != cfg.reference_ohm:
        raise ValueError("Observation, file and prediction must use the same real reference")
    target, observed = _band(actual_f, actual_s, cfg)
    if target.shape != f.shape or not np.allclose(f, target, rtol=1e-12, atol=1e-9):
        raise ValueError("Use identical frequency samples in the band. No interpolation is applied")
    port = 1 if metric == "next" else 3
    p, v = predicted[:, port, 0], observed[:, port, 0]
    at = int(np.argmax(abs(p - v)))
    peak, outside = _peak(f, p), _peak(f, v)
    sigma = float(np.max(np.linalg.svd(observed, compute_uv=False)))
    row = {
        "predicted": peak,
        "observed": outside,
        "observation_error_abs": capture.absolute_error,
        "model_sensitivity_abs": report["metrics"][metric]["sensitivity_abs"],
        "predicted_minus_observed_peak": peak["magnitude"] - outside["magnitude"],
        "max_complex_difference_abs": float(abs(p[at] - v[at])),
        "max_magnitude_difference_abs": float(np.max(abs(abs(p) - abs(v)))),
        "worst_complex_frequency_hz": float(f[at]),
        "matrix_max_complex_difference_abs": float(abs(predicted - observed).max()),
        "reciprocity_abs": float(abs(observed - observed.transpose(0, 2, 1)).max()),
        "sigma_max": sigma,
        "passivity_excess": max(0.0, sigma - 1),
    }
    reasons = []
    if row["reciprocity_abs"] > cfg.max_reciprocity_abs:
        reasons.append("reciprocity")
    if row["passivity_excess"] > cfg.max_passivity_excess:
        reasons.append("passivity")
    if row["matrix_max_complex_difference_abs"] <= EPSILON:
        reasons.append("indistinguishable_from_prediction")
    return _Comparison(f, observed, abs(p), abs(v), row, reasons)


def _interval(delta, errors):
    if any(e is None for e in errors):
        return None, None
    spread = sum(errors) + EPSILON
    lo, hi = delta - spread, delta + spread
    return [lo, hi], "lower" if hi < 0 else ("higher" if lo > 0 else None)


def check_pair(baseline, candidate, specification, *, metric, base_dir="."):
    """Check the sign of the change in sampled peak NEXT or FEXT.

    A valid comparison may contradict the prediction. Explicit per-sample
    magnitude errors widen the observed peak difference by their sum. Neither
    these declarations nor the physical origin of the files are authenticated.
    """
    if metric not in ("next", "fext"):
        raise ValueError("Select next or fext")
    cfg = Observation.model_validate(
        specification.model_dump() if isinstance(specification, Observation) else specification
    )
    reports = (baseline, candidate)
    models = [accepted_arrays(r) for r in reports]
    if _conditions(_task(baseline["specification"])) != _conditions(_task(candidate["specification"])):
        raise ValueError("Different prediction conditions")
    issues = _issues(_snapshot(baseline, metric), _snapshot(candidate, metric), False)
    if issues:
        raise ValueError("Incompatible board predictions: " + ", ".join(issues))
    a, b = [
        _one(r, m, c, cfg, metric, base_dir)
        for r, m, c in zip(reports, models, (cfg.baseline, cfg.candidate), strict=True)
    ]
    if not np.array_equal(a.frequencies, b.frequencies):
        raise ValueError("Prediction frequency grids differ")
    reasons = [
        name + "_" + issue for name, x in (("baseline", a), ("candidate", b)) for issue in x.reasons
    ]
    if abs(a.observed_s - b.observed_s).max() <= EPSILON:
        reasons.append("indistinguishable_captures")
    left, right = a.record, b.record
    predicted = right["predicted"]["magnitude"] - left["predicted"]["magnitude"]
    observed = right["observed"]["magnitude"] - left["observed"]["magnitude"]
    pc, ps = _interval(predicted, [row["model_sensitivity_abs"] for row in (left, right)])
    oc, osign = _interval(observed, [row["observation_error_abs"] for row in (left, right)])
    if ps is None:
        reasons.append("prediction_direction_unresolved")
    if oc is None:
        reasons.append("observation_error_unknown")
    elif osign is None:
        reasons.append("observation_direction_unresolved")
    dp = b.predicted_mag - a.predicted_mag
    dv = b.observed_mag - a.observed_mag
    clear = (abs(dp) > EPSILON) & (abs(dv) > EPSILON)
    diag = {
        "baseline": left,
        "candidate": right,
        "predicted_delta": predicted,
        "observed_delta": observed,
        "observed_minus_predicted_delta": observed - predicted,
        "predicted_interval": pc,
        "observed_interval": oc,
        "predicted_direction": ps,
        "observed_direction": osign,
        "nominal_same_direction_samples": int((clear & (dp * dv > 0)).sum()),
        "nominal_opposite_direction_samples": int((clear & (dp * dv < 0)).sum()),
        "nominal_unresolved_samples": int((~clear).sum()),
        "max_delta_difference_abs": float(abs(dp - dv).max()),
    }
    metrics = (
        None
        if reasons
        else {
            "predicted_direction": ps,
            "observed_direction": osign,
            "comparison": "consistent" if ps == osign else "contradicted",
        }
    )
    data = {
        "format": "pcbphys.s4p.result/1",
        "specification": cfg.model_dump(),
        "code_sha256": code_hash(),
        "metric": metric,
        "frequency_hz": a.frequencies.tolist(),
        "status": "abstain" if reasons else "ok",
        "reasons": reasons,
        "diagnostics": diag,
        "metrics": metrics,
        "hardware_validation": "not_established",
        "provenance_verified": False,
        "scope": "Direction of the change in sampled matched-port peak magnitude, candidate minus baseline. The files and uncertainties are caller declarations. Point counts are descriptive only. No interpolation, fitting, renormalization, de-embedding, continuous-band or hardware claim.",
    }
    result = {**data, "result_sha256": digest(data)}
    RESULT.validate_python(result)
    return result
