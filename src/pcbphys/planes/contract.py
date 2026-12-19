"""Versioned input and evidence schemas for the plane-pair studies."""

from __future__ import annotations

from copy import deepcopy

from ..contract import digest
from ..pdn.contract import schema_for as pdn_schema
from .schema import PlanesTask

_NUMBER = {"type": "number"}
_STRING = {"type": "string"}
_NULL = {"type": "null"}
_DIGEST = {"type": "string", "pattern": "^[0-9a-f]{64}$"}


def _array(items, size=None):
    result = {"type": "array", "items": items}
    if size is not None:
        result.update(minItems=size, maxItems=size)
    return result


def _object(required, **optional):
    return {
        "type": "object",
        "properties": {**required, **optional},
        "required": list(required),
        "additionalProperties": False,
    }


def _outcome(fields, common=None):
    return {
        "oneOf": [
            _object({**(common or {}), "status": {"const": "ok"}, **fields}),
            _object({**(common or {}), "status": {"const": "abstain"}, "reason": _STRING}),
        ]
    }


def _sensitivity():
    interval = _array(_NUMBER, 2)
    slope = _outcome(
        {
            "direction": {"enum": ["increases", "decreases"]},
            "log_slope": _NUMBER,
            "full_step_log_slope": _NUMBER,
            "empirical_interval": interval,
        }
    )
    sample = _object(
        {
            "value": _NUMBER,
            "peak_hz": _NUMBER,
            "peak_mohm": _NUMBER,
            "sampled_frequency_window_hz": interval,
            "sampled_amplitude_window_mohm": interval,
        }
    )
    variable = _outcome(
        {"frequency": slope, "magnitude": slope, "samples": _array(sample, 5)},
        {
            "shunt": _STRING,
            "parameter": {"enum": ["r_mohm", "l_nh", "c_nf"]},
            "port": _STRING,
            "at_mm": interval,
            "nominal": _NUMBER,
            "root_cause": _NULL,
        },
    )
    return _object(
        {
            "probe": _STRING,
            "fraction": _NUMBER,
            "method": {"const": "one_at_a_time_two_step_log_secant"},
            "tracking": {"const": "dominant_interior_magnitude_peak"},
            "causal_attribution": {"const": False},
            "variables": {**_array(variable), "minItems": 1},
        }
    )


def _evidence(item):
    # Preserve finite rectangular truncation bounds and empirical polygon
    # differences under distinct keys throughout markers and frequency curves.
    polygon = deepcopy(item)
    for obj in (polygon, polygon["properties"].get("curve")):
        if obj is None:
            continue
        for key in list(obj["required"]):
            if key.endswith("spatial_bound_mohm"):
                name = key.replace("spatial_bound", "spatial_indicator")
                obj["required"].remove(key)
                obj["required"].append(name)
                obj["properties"][name] = obj["properties"].pop(key)
    return {"oneOf": [item, polygon]}


def schema_for(kind="request"):
    task = PlanesTask.model_json_schema()
    pdn = pdn_schema("result")
    defs = task["$defs"]
    for key in ("Probe", "Shunt"):
        defs[key] = pdn["$defs"][key]
    if kind in {"request", "task"}:
        return task
    if kind != "result":
        raise ValueError("Choose request or result")
    task.pop("$defs")
    common = {
        "format": {"const": "pcbphys.planes.result/1"},
        "name": _STRING,
        "scope": {"const": "sampled_passive_plane_pair"},
        "model": {"enum": ["polygon_fem_block_krylov", "rectangular_cavity"]},
        "hardware_validation": {"const": "not_established"},
        "backend": _STRING,
        "task_sha256": _DIGEST,
        "code_sha256": _DIGEST,
        "result_sha256": _DIGEST,
        "task": task,
    }
    per_probe = pdn["properties"]["probes"]["items"]
    marker = pdn["properties"]["markers"]["items"]
    ok = _object(
        {
            **common,
            "status": {"const": "ok"},
            "verdict": {"enum": ["pass", "fail"]},
            "quality": {
                "type": "object",
                "properties": {"continuous_band_proof": {"const": False}},
                "required": ["continuous_band_proof"],
            },
            "probes": {**_array(_evidence(per_probe)), "minItems": 1},
            "markers": _array(_evidence(marker)),
        },
        frequency_hz=_array(_NUMBER),
        sensitivity=_sensitivity(),
    )
    abstain = _object(
        {
            **common,
            "status": {"const": "abstain"},
            "verdict": {"const": "inconclusive"},
            "reason": _STRING,
            "detail": _STRING,
            "probes": {"const": []},
            "markers": {"const": []},
        }
    )
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$defs": defs,
        "title": "PCBPhys polygon plane-pair and sensitivity evidence",
        "oneOf": [ok, abstain],
    }


def verify(report):
    """Detect accidental edits to stored evidence. A digest is not authentication."""
    if not isinstance(report, dict) or report.get("format") != "pcbphys.planes.result/1":
        raise ValueError("Expected pcbphys.planes.result/1")
    body = {key: value for key, value in report.items() if key != "result_sha256"}
    if digest(body) != report.get("result_sha256") or digest(report.get("task")) != report.get(
        "task_sha256"
    ):
        raise ValueError("Modified plane-pair evidence or input")
    PlanesTask.model_validate(report["task"])
