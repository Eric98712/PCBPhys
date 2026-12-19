"""Apply the public four-port input path to the two independent numerical exports."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from benchmarks import coupling_multiport as multi
from benchmarks import coupling_wave as wave
from jsonschema import Draft202012Validator

from pcbphys.s4p import Observation, check_pair, code_hash
from pcbphys.s4p.schema import RESULT
from tools.multilayer_replay import ROOT, read, sha, write

REF = wave.REF
MANIFEST = "spacing.capture"
METRICS = ("next", "fext")


def manifest(data, reports, folder):
    def entry(key):
        row = data["cases"][key][-1]
        path = Path(folder) / (key + "-fdtd.s4p")
        if data["model_reports"][key] != reports[key][
            "result_sha256"
        ] or path.read_bytes() != multi.network_bytes(data, key):
            raise ValueError("Observation must match the independent record")
        # Use the same screen for NEXT and FEXT. No reference to the value or sign of
        # the predicted improvement, and no use of the fast-model residual to set it.
        change = max(row["ports"][k]["max_grid_change_abs"] for k in METRICS)
        return {
            "path": path.name,
            "sha256": sha(path),
            "port_order": list(multi.NAMES),
            "prediction_sha256": data["model_reports"][key],
            "absolute_error": change + row["checks"]["max_cut_change_abs"],
        }

    cfg = {
        "format": "pcbphys.s4p/1",
        "provenance": "numerical",
        "source": "openEMS four independent drives, finest stored grid for each spacing. Numerical demonstration.",
        "calibration": "Solve B = S A at equal real 50 ohm ports. No calibration or fixture removal.",
        "reference_planes": "At finite vertical ports. Ideal line model uses corresponding ends without launch fields.",
        "uncertainty_source": "Screening perturbation only. Larger medium-to-fine complex change of NEXT and FEXT plus largest matrix change after trimming 20% of the time samples. No discretization bound or measurement uncertainty claim.",
        "reference_ohm": data["reference_ohm"],
        "min_hz": data["frequency_hz"][0],
        "max_hz": data["frequency_hz"][-1],
        "max_reciprocity_abs": 0.002,
        "max_passivity_excess": 0.01,
        "baseline": entry(wave.CASES[0]),
        "candidate": entry(wave.CASES[1]),
    }
    return Observation.model_validate(cfg).model_dump()


def compare(data, reports, folder):
    meta = manifest(data, reports, folder)
    out = {MANIFEST: meta}
    for key in METRICS:
        out[f"spacing-{key}.json"] = check_pair(
            *(reports[k] for k in wave.CASES), meta, metric=key, base_dir=folder
        )
    return out


def schemas():
    return {"request": Observation.model_json_schema(), "result": RESULT.json_schema()}


def generate(data, reports, folder=REF, *, contracts=True):
    if contracts:
        for name, obj in schemas().items():
            write(ROOT / f"docs/s4p.{name}.schema.json", obj)
    files = compare(data, reports, folder)
    for name, result in files.items():
        write(folder / name, result)
    return {metric: files[f"spacing-{metric}.json"]["metrics"] for metric in METRICS}


def audit():
    data = read(REF / "multiport.json")
    reports = {k: read(REF.parent / (k + ".json")) for k in wave.CASES}
    schema = schemas()
    for name, obj in schema.items():
        Draft202012Validator.check_schema(obj)
        if read(ROOT / f"docs/s4p.{name}.schema.json") != obj:
            raise ValueError("Four-port observation schema changed")
    files = compare(data, reports, REF)
    summary = {}
    for name, obj in files.items():
        if read(REF / name) != obj:
            raise ValueError("Stale four-port comparison " + name)
        Draft202012Validator(schema["request" if name == MANIFEST else "result"]).validate(obj)
        if name == MANIFEST:
            continue
        metric = obj["metric"]
        d = obj["diagnostics"]
        if (
            obj["provenance_verified"]
            or obj["hardware_validation"] != "not_established"
            or obj["specification"]["provenance"] != "numerical"
        ):
            raise ValueError("Incorrect comparison scope")
        for k, side in zip(wave.CASES, ("baseline", "candidate"), strict=True):
            p = data["cases"][k][-1]["ports"][metric]
            q = d[side]
            np.testing.assert_allclose(
                [
                    p["peak_abs"],
                    p["model_peak_abs"],
                    p["max_complex_difference_abs"],
                    p["max_magnitude_difference_abs"],
                ],
                [
                    q["observed"]["magnitude"],
                    q["predicted"]["magnitude"],
                    q["max_complex_difference_abs"],
                    q["max_magnitude_difference_abs"],
                ],
                rtol=0,
                atol=2e-15,
            )
        if (
            d["nominal_same_direction_samples"]
            != data["ranking"]["fine"][metric]["same_direction_points"]
        ):
            raise ValueError("Inconsistent observed direction")
        summary[metric] = {k: obj[k] for k in ("status", "metrics", "reasons", "result_sha256")}
    return {"s4p_code_sha256": code_hash(), "s4p_checks": summary}
