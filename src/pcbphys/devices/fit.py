"""Fit a de-embedded one-port impedance to a *single* passive series resonance."""

from __future__ import annotations

import argparse
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..contract import digest
from ..review import check_outputs, emit
from ..s4p.reader import _decode, _header, _numbers
from . import code_hash
from .schema import Device


def _read(raw):
    if not isinstance(raw, bytes) or len(raw) > 4 * 1024 * 1024:
        raise ValueError("Supply up to 4 MiB of one-port Touchstone bytes")
    header = None
    rows = []
    for line in raw.decode("utf-8-sig").splitlines():
        text, _, comment = line.partition("!")
        if any(s in comment.lower() for s in ("port impedance", "mixed-mode", "mixed mode")):
            raise ValueError("Require an explicit real constant reference")
        text = text.strip()
        if not text:
            continue
        if text.startswith("#") and header is None:
            header = _header(text.upper().split())
        elif header is not None and len(text.split()) == 3:
            rows.append(_numbers(text.split()))
        else:
            raise ValueError("Expected Touchstone 1.x, one S parameter per line after the option line")
    if header is None or not 9 <= len(rows) <= 65536:
        raise ValueError("Expected 9 to 65536 one-port samples")
    scale, encoding, r = header
    data = np.array(rows)
    f = data[:, 0] * scale
    if not np.isfinite(data).all() or f[0] < 1 or f[-1] > 1e12 or np.any(np.diff(f) <= 0):
        raise ValueError("Use an increasing positive frequency grid, 1 Hz to 1 THz")
    s = _decode(data[:, 1:], encoding)
    if (np.abs(s) >= 1).any() or (np.abs(1 - s) < 1e-8).any():
        raise ValueError("Expected a dissipative one-port with a well-defined impedance")
    return f, r * (1 + s) / (1 - s), r


def fit_series_rlc(
    raw,
    *,
    identifier,
    revision,
    source,
    origin,
    package,
    reference_plane,
    temperature_c,
    bias_v,
    max_relative_error=0.05,
):
    """Fit two thirds of the frequencies and check the interleaved holdout.

    The holdout tests interpolation on one capture only. It cannot establish
    new operating conditions, part tolerances or independent hardware accuracy.
    """
    if origin not in ("illustrative", "local_measurement", "vendor_data"):
        raise ValueError("Identify the source of the Touchstone samples")
    if not 0 < max_relative_error <= 0.2:
        raise ValueError("Supply a maximum relative error in (0, 0.2]")
    f, z, r0 = _read(raw)
    hold = np.arange(len(f)) % 3 == 1
    hold[-1] = False
    train = ~hold
    w = 2 * np.pi * f
    mid = np.sqrt(w[0] * w[-1])
    u = w / mid
    scale = abs(z[train])
    if not (z[train].imag.min() < 0 < z[train].imag.max()) or scale.min() < 1e-8:
        raise ValueError("The fit needs a resolved resonance bracketed by the training frequencies")
    design = np.column_stack([u[train], -1 / u[train]]) / scale[:, None]
    if np.linalg.cond(design) > 1e6:
        raise ValueError("Ill-conditioned series resonance fit")
    a, b = np.linalg.lstsq(design, z[train].imag / scale, rcond=None)[0]
    r = np.average(z[train].real, weights=scale**-2)
    if min(r, a, b) <= 0:
        raise ValueError("Fit did not produce passive R, L and C")
    values = {"r_mohm": float(r * 1000), "l_nh": float(a / mid * 1e9), "c_nf": float(1e9 / (mid * b))}
    residual = np.abs(r + 1j * (a * u - b / u) - z) / np.abs(z)
    if not np.isfinite(residual).all() or residual.max() > max_relative_error:
        raise ValueError("Single-resonance error exceeds the chosen ceiling, no model produced")
    model = Device.model_validate(
        {
            "format": "pcbphys.device/1",
            "id": identifier,
            "revision": revision,
            "source": source,
            "origin": origin,
            "data_sha256": sha256(raw).hexdigest(),
            "kind": "series_rlc",
            "package": package,
            "pins": ["port", "return"],
            "reference_plane": reference_plane,
            "parameters": {k: {"low": v, "high": v, "nominal": v} for k, v in values.items()},
            "domain": {
                "min_hz": float(f[0]),
                "max_hz": float(f[-1]),
                "min_temp_c": temperature_c,
                "max_temp_c": temperature_c,
                "min_bias_v": bias_v,
                "max_bias_v": bias_v,
            },
            "exclusions": [
                "No tolerance inferred from one capture. Equal bounds denote a point scenario.",
                "No fixture removal or reference shift performed",
                "No temperature, bias, frequency or lot extrapolation",
            ],
        }
    ).model_dump()
    report = {
        "format": "pcbphys.devices.fit/1",
        "model": model,
        "model_sha256": digest(model),
        "code_sha256": code_hash(),
        "reference_ohm": r0,
        "max_allowed_relative_error": max_relative_error,
        "fit_points": int(train.sum()),
        "holdout_hz": f[hold].tolist(),
        "fit_max_relative_error": float(residual[train].max()),
        "holdout_max_relative_error": float(residual[hold].max()),
        "scope": "interleaved_frequencies_of_one_capture",
    }
    report["result_sha256"] = digest(report)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    for k in ("identifier", "revision", "source", "package"):
        parser.add_argument("--" + k, required=True)
    parser.add_argument(
        "--origin", required=True, choices=["illustrative", "local_measurement", "vendor_data"]
    )
    parser.add_argument("--reference-plane", required=True, choices=["component_pins", "mounted_port"])
    parser.add_argument("--temperature-c", type=float, required=True)
    parser.add_argument("--bias-v", type=float, required=True)
    parser.add_argument("--max-relative-error", type=float, default=0.05)
    parser.add_argument("-o", "--out", type=Path)
    options = vars(parser.parse_args(argv))
    path, out = options.pop("capture"), options.pop("out")
    try:
        check_outputs(inputs=[path], out=out, html=None)
        if path.suffix.lower() != ".s1p":
            raise ValueError("Select a local .s1p file")
        with path.open("rb") as handle:
            raw = handle.read(4 * 1024 * 1024 + 1)
        emit(fit_series_rlc(raw, **options), out)
        return 0
    except (ValueError, ArithmeticError, OSError) as exc:
        print(f"pcbphys.devices.fit: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
