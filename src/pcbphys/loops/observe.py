"""Check an existing paired prediction against matched, calibrated two-port data.

The files may be numerical. This reader never authenticates physical provenance.
Only a restricted unambiguous Touchstone 1.x S2P subset is accepted.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Annotated, Literal, Self

import numpy as np
from pydantic import Field, model_validator

from ..contract import digest
from ..schema import Name, Spec
from .evaluate import HASH, finalize, loop_code_hash, verify_physics
from .schema import CompareSpec, Frequency, LoopJob, Scenario, Slot, Via
from .variants import _compatible, _judge, _scaled

Tolerance = Annotated[float, Field(gt=0, le=1e3)]


class Capture(Spec):
    path: Name
    sha256: HASH


class Pair(Spec):
    id: Name
    left: Capture
    right: Capture


class Observation(Spec):
    format: Literal["pcbphys.loop.observe/1"]
    provenance: Literal["numerical", "measured"]
    source: Name
    reference_planes: Name
    calibration: Name
    prediction_sha256: HASH
    min_hz: Frequency
    max_hz: Frequency
    extraction_tolerance_nh: Tolerance
    agreement_tolerance_nh: Tolerance
    pairs: list[Pair] = Field(min_length=1, max_length=50)
    zero_controls: list[Pair] = Field(
        default_factory=list,
        max_length=50,
        description="Independent pairs of nominally identical fixtures. Expected difference is zero.",
    )

    @model_validator(mode="after")
    def validate_pairs(self) -> Self:
        if self.max_hz <= self.min_hz:
            raise ValueError("Need an increasing low-frequency interval")
        captures = [*self.pairs, *self.zero_controls]
        if len({p.id for p in captures}) != len(captures):
            raise ValueError("Duplicate acquisition ID")
        # A copied file is not an independent repeat.
        if len({file.sha256 for p in captures for file in (p.left, p.right)}) != 2 * len(captures):
            raise ValueError("No duplicate captures within a paired observation")
        return self


def read_s2p(path, expected):
    path = Path(path)
    if path.suffix.lower() != ".s2p":
        raise ValueError("Expected two-port Touchstone input (.s2p)")
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("Capture hash mismatch")
    scales = {"HZ": 1.0, "KHZ": 1e3, "MHZ": 1e6, "GHZ": 1e9}
    header = None
    entries = []
    for line in raw.decode("utf-8-sig").splitlines():
        if "port impedance" in line.lower() or "mixed-mode" in line.lower():
            raise ValueError("Renormalize to a common real reference and use single-ended ports")
        tokens = line.partition("!")[0].upper().split()
        if not tokens:
            continue
        if tokens[0] == "#":
            if (
                header is not None
                or len(tokens) != 6
                or tokens[1] not in scales
                or tokens[2] != "S"
                or tokens[3] not in {"RI", "MA", "DB"}
                or tokens[4] != "R"
            ):
                raise ValueError("Expected one explicit option line: # unit S RI/MA/DB R ohms")
            header = tokens
            continue
        if header is None or len(tokens) != 9:
            raise ValueError("Need Touchstone 1.x with one frequency and four complex values per line")
        entries.append([float(t) for t in tokens])
    if not header or not entries:
        raise ValueError("Empty two-port file")
    resistance = float(header[-1])
    data = np.asarray(entries)
    if not np.isfinite(data).all() or not np.isfinite(resistance) or not 0 < resistance <= 1e5:
        raise ValueError("Non-finite data or invalid impedance")
    f = data[:, 0] * scales[header[1]]
    if not np.all(np.isfinite(f)) or f[0] < 0 or not np.all(np.diff(f) > 0):
        raise ValueError("Frequency must be finite, nonnegative and increasing")
    u, v = data[:, 1::2], data[:, 2::2]
    if header[3] == "RI":
        flat = u + 1j * v
    else:
        if header[3] == "DB":
            if np.max(u) > 300:
                raise ValueError("Unphysical decibel data")
            u = np.power(10.0, u / 20)
        if np.any(u < 0):
            raise ValueError("Negative linear magnitude")
        flat = u * np.exp(1j * np.deg2rad(v))
    if not np.isfinite(flat).all() or np.max(abs(flat)) > 1e6:
        raise ValueError("Invalid complex amplitude")
    # Touchstone 1.x uses 11,21,12,22, including nonreciprocal data.
    return f, flat.reshape(-1, 2, 2).transpose(0, 2, 1), resistance


def _prediction(r, cfg):
    if (
        not isinstance(r, dict)
        or r.get("format") != "pcbphys.loop.compare-result/1"
        or r.get("status") != "ok"
    ):
        raise ValueError("Require an accepted, previously generated paired prediction")
    h = digest({k: v for k, v in r.items() if k != "result_sha256"})
    if (
        h != cfg.prediction_sha256
        or h != r["result_sha256"]
        or digest(r["inputs"]) != r["provenance"]["input_sha256"]
    ):
        raise ValueError("Paired prediction hash mismatch")
    a, b = [LoopJob.model_validate(r["inputs"][k]) for k in ("left", "right")]
    spec = CompareSpec.model_validate(r["inputs"]["spec"])
    if (
        r.get("scope") != "local_pec_external_inductance"
        or r.get("hardware_validation") != "not_established"
        or r["decision"] not in {"left_lower", "right_lower", "equivalent"}
        or r["input_pair_sha256"] != [digest(j.model_dump()) for j in (a, b)]
    ):
        raise ValueError("Unexpected prediction identity or decision")
    if len(r["rows"]) != len(spec.scenarios) + 1:
        raise ValueError("Missing nominal or scenario results")
    nominal = r["rows"][0]
    names = ("left", "right")
    source = [
        (Slot if job.geometry.kind.startswith("slot") else Via).model_validate(nominal[key]["resolved"])
        for key, job in zip(names, (a, b), strict=True)
    ]
    _compatible(a, b, spec, *source)
    for row, sample in zip(r["rows"], [Scenario(id="nominal"), *spec.scenarios], strict=True):
        if row["decision"] != r["decision"] or row["scenario"] != sample.model_dump():
            raise ValueError("Prediction has conflicting design scenarios")
        for key, job, geom in zip(names, (a, b), source, strict=True):
            side = row[key]
            if isinstance(job.geometry, (Slot, Via)) and geom != job.geometry:
                raise ValueError("Explicit geometry differs from nominal prediction")
            if side["status"] != "ok" or not side["quality"]["passed"]:
                raise ValueError("Prediction quality gate failed")
            expected = _scaled(geom, sample, r[key + "_geometry"])
            if side["resolved"] != expected.model_dump():
                raise ValueError("Prediction scenario geometry differs from its inputs")
            verify_physics(job, expected, side)
        proof = _judge(row["left"], row["right"], spec.margin_nh)
        if any(row.get(k) != v for k, v in proof.items()):
            raise ValueError("Inconsistent predicted change or decision")
    shift = nominal["primary"]["left_minus_right_nh"]
    size = max(nominal[key]["quality"]["electrical_length"] for key in names)
    size *= cfg.max_hz / a.test_frequency_hz
    return shift, a.reference_ohm, size


def _odd(s, r):
    gamma = 0.5 * (s[:, 0, 0] + s[:, 1, 1] - s[:, 0, 1] - s[:, 1, 0])
    diag = {
        "max_singular_value": float(np.linalg.svd(s, compute_uv=False).max()),
        "mirror_error": float(np.max(abs(s[:, 0, 0] - s[:, 1, 1]))),
        "reciprocity_error": float(np.max(abs(s[:, 0, 1] - s[:, 1, 0]))),
        "min_odd_denominator": float(np.min(abs(1 - gamma))),
    }
    problems = [
        label
        for label, fail in [
            ("nonpassive", diag["max_singular_value"] > 1.01),
            ("asymmetric_fixture", diag["mirror_error"] > 0.02),
            ("nonreciprocal", diag["reciprocity_error"] > 0.01),
            ("singular_odd_port", diag["min_odd_denominator"] < 0.1),
        ]
        if fail
    ]
    if problems:
        return None, diag, problems
    return r * (1 + gamma) / (1 - gamma), diag, []


def _fit(f, values):
    x = (f / f[-1]) ** 2
    lower = x <= 0.65**2
    if (
        len(x) < 9
        or lower.sum() < 5
        or x[0] > 0.25**2
        or np.linalg.cond(np.vander(x, 3)) > 1e3
        or np.linalg.cond(np.vander(x[lower], 2)) > 1e3
    ):
        return None, ["insufficient_low_band"]
    c = np.polynomial.polynomial.polyfit(x, values, 2)
    lo = np.polynomial.polynomial.polyfit(x[lower], values[lower], 1)
    residual = values - np.polynomial.polynomial.polyval(x, c)
    return {
        "delta_nh": float(c[0]),
        "lower_band_nh": float(lo[0]),
        "fit_change_nh": float(abs(c[0] - lo[0])),
        "peak_residual_nh": float(np.max(abs(residual))),
        "frequency_hz": f.tolist(),
        "apparent_delta_nh": values.tolist(),
    }, []


def _directions(s, r):
    """Use each measured column alone under the assumed mirror symmetry.

    The two projections agree for a symmetric fixture. Their spread can catch
    small absolute S asymmetries amplified by the 1/f extraction. It cannot
    diagnose common calibration errors or justify removing true reflections.
    """
    gamma = np.array([s[:, 0, 0] - s[:, 1, 0], s[:, 1, 1] - s[:, 0, 1]])
    if np.min(abs(1 - gamma)) < 0.1:
        return None
    return r * (1 + gamma) / (1 - gamma)


def _uncertainty(info):
    return max(info[k] for k in ("peak_residual_nh", "fit_change_nh", "direction_change_nh"))


def observe(prediction, spec, *, base_dir="."):
    cfg = Observation.model_validate(spec)
    expected, r, size = _prediction(prediction, cfg)
    reasons = [] if size <= 0.05 else ["electrically_large"]
    pairs = []
    grid = None
    estimates = []
    controls = []
    control_spread = []
    seen = set()
    for index, capture in enumerate([*cfg.pairs, *cfg.zero_controls]):
        control = index >= len(cfg.pairs)
        diagnostics = []
        z = []
        directions = []
        fingerprints = []
        for item in [capture.left, capture.right]:
            f, s, ref = read_s2p(Path(base_dir) / item.path, item.sha256)
            if r != ref:
                raise ValueError("Port normalization must match the prediction in both files")
            keep = (f >= cfg.min_hz) & (f <= cfg.max_hz)
            f = f[keep]
            if not len(f):
                raise ValueError("No samples inside requested band")
            if grid is None:
                grid = f
            if not np.array_equal(grid, f):
                raise ValueError("Use the same frequency points. No interpolation is performed")
            samples = s[keep]
            fingerprints.append(hashlib.sha256(samples.tobytes()).digest())
            p, details, problems = _odd(samples, r)
            diagnostics.append(details)
            reasons.extend(problems)
            z.append(p)
            directions.append(_directions(samples, r))
        # File comments or a changed name cannot turn one pair into two acquisitions.
        identity = tuple(sorted(fingerprints))
        if identity in seen:
            raise ValueError("Repeated pair has identical in-band samples")
        seen.add(identity)
        row = {"id": capture.id, "port_checks": diagnostics}
        if any(p is None for p in directions):
            reasons.append("singular_directional_port")
        elif all(p is not None for p in z):
            value = 1e9 * np.imag(z[0] - z[1]) / (np.pi * grid)
            info, problems = _fit(grid, value)
            reasons.extend(problems)
            if info:
                if max(info["fit_change_nh"], info["peak_residual_nh"]) > cfg.extraction_tolerance_nh:
                    reasons.append("band_sensitivity")
                projections = 1e9 * np.imag(directions[0] - directions[1]) / (np.pi * grid)
                columns = [_fit(grid, v)[0]["delta_nh"] for v in projections]
                info["direction_estimates_nh"] = columns
                info["direction_change_nh"] = max(abs(v - info["delta_nh"]) for v in columns)
                if info["direction_change_nh"] > cfg.extraction_tolerance_nh:
                    reasons.append("direction_sensitivity")
                if control:
                    # Do not subtract a control drift from the prediction or measurement.
                    bound = abs(info["delta_nh"]) + _uncertainty(info)
                    control_spread.append(bound)
                    if bound > cfg.extraction_tolerance_nh:
                        reasons.append("zero_control_disagreement")
                else:
                    estimates.append(info["delta_nh"])
                row["fit_diagnostic"] = info
        (controls if control else pairs).append(row)
    if estimates and np.ptp(estimates) > cfg.extraction_tolerance_nh:
        reasons.append("repeat_disagreement")
    details = None
    if not reasons:
        value = float(np.median(estimates))
        # Report the whole observed spread and extraction change, not a CI.
        variation = max(
            abs(p["fit_diagnostic"]["delta_nh"] - value) + _uncertainty(p["fit_diagnostic"])
            for p in pairs
        ) + max(control_spread, default=0.0)
        mismatch = abs(value - expected)
        verdict = "unresolved"
        if mismatch + variation <= cfg.agreement_tolerance_nh:
            verdict = "within_declared_tolerance"
        elif mismatch - variation > cfg.agreement_tolerance_nh:
            verdict = "outside_declared_tolerance"
        details = {
            "predicted_delta_nh": expected,
            "observed_delta_nh": value,
            "observed_minus_predicted_nh": value - expected,
            "observed_variation_nh": variation,
            "verdict": verdict,
        }
        if verdict == "unresolved":
            reasons.append("agreement_unresolved")
    inputs = cfg.model_dump(exclude_defaults=True)
    return finalize(
        {
            "status": "abstain" if reasons else "ok",
            "specification": inputs,
            "quality": {
                "passed": not reasons,
                "reasons": sorted(set(reasons)),
                "pairs": pairs,
                "zero_controls": controls,
                "max_zero_control_effect_nh": (
                    max(control_spread) if controls and len(control_spread) == len(controls) else None
                ),
                "electrical_length": size,
            },
            "metrics": None if reasons else details,
            "interpretation": "Odd-mode paired terminal slope. No fixture de-embedding, certification or fitting to the prediction.",
            "prediction_code_sha256": prediction["provenance"]["code_sha256"],
        },
        inputs,
        "observe-result",
        loop_code_hash(),
    )
