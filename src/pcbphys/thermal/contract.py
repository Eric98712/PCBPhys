"""Thermal schemas, stored result integrity and passive matrix replay."""

from __future__ import annotations

import numpy as np

from ..contract import digest
from ..evaluate import _matrix
from .schema import ThermalTask


def schema_for(kind: str = "request") -> dict:
    request = ThermalTask.model_json_schema()
    if kind in ("request", "task"):
        return request
    if kind != "result":
        raise ValueError("Choose request or result")
    defs = request.pop("$defs")
    number, text = {"type": "number"}, {"type": "string"}
    hash_value = {"type": "string", "pattern": "^[0-9a-f]{64}$"}

    def array(item, n=None):
        data = {"type": "array", "items": item}
        if n is not None:
            data.update(minItems=n, maxItems=n)
        return data

    def record(fields):
        return {"type": "object", "properties": fields, "required": list(fields)}

    point = {
        "layer": text,
        "at_mm": array(number, 2),
        "cell_mm": array(number, 4),
        "temperature_c": number,
    }
    marker = record(
        {
            **point,
            "type": {"const": "thermal_excess"},
            "role": {"const": "observation"},
            "limit_c": number,
            "decision_margin_k": number,
            "root_cause": {"type": "null"},
        }
    )
    common = {
        "format": {"const": "pcbphys.thermal.result/1"},
        "task": request,
        "name": text,
        "task_sha256": hash_value,
        "result_sha256": hash_value,
        "code_sha256": hash_value,
        "backend": text,
        "scope": {"enum": ["steady_thermal", "steady_electrothermal"]},
        "hardware_validation": {"const": "not_established"},
        "model": {"const": "layer_midplanes_fvm_robin_faces_insulated_edges"},
        "status": {"enum": ["ok", "abstain"]},
        "verdict": {"enum": ["pass", "fail", "unrated", "inconclusive"]},
        "markers": array(marker),
        "warnings": array(text),
    }
    quality = record(
        {
            "levels": array(
                record(
                    {
                        "nx": {"type": "integer"},
                        "ny": {"type": "integer"},
                        "nodes": {"type": "integer"},
                        "injected_w": number,
                        "rejected_w": number,
                        "max_local_residual_normalized": number,
                        "max_heat_imbalance_relative": number,
                    }
                ),
                2,
            ),
            "passed": {"type": "boolean"},
            "reasons": array(text),
            "rth_max_change_normalized": number,
            "peak_change_k": number,
            "decision_margin_k": number,
        }
    )
    solved = {
        "quality": quality,
        "peak": record(point),
        "rth_k_per_w": array(array(number)),
        "site_order": array(text),
        "site_temperature_c": array(number),
        "electrical": {
            "anyOf": [
                {"type": "null"},
                record(
                    {
                        "iterations": {"type": "integer", "minimum": 1},
                        "fixed_point_residual_k": number,
                        "ambient_joule_w": number,
                        "joule_w": number,
                        "port_v": {"type": "object", "additionalProperties": number},
                        "links": array({"type": "object"}),
                    }
                ),
            ]
        },
    }
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "title": "PCBPhys steady thermal assessment",
        "$defs": defs,
        "type": "object",
        "required": list(common),
        "additionalProperties": False,
        "properties": {
            **common,
            **solved,
            "reason": text,
            "detail": text,
            "dc_provenance": {"type": "object", "additionalProperties": hash_value},
            "temperature_field_c": array(array(array(number))),
        },
        "if": {"properties": {"status": {"const": "ok"}}},
        "then": {
            "required": list(solved),
            "properties": {
                "quality": {"properties": {"passed": {"const": True}}},
                "verdict": {"enum": ["pass", "fail", "unrated"]},
            },
        },
        "else": {
            "required": ["reason"],
            "properties": {"verdict": {"const": "inconclusive"}, "markers": {"maxItems": 0}},
        },
    }


def verify(report):
    """Check integrity and the dimensions of a previously produced report."""
    if not isinstance(report, dict) or report.get("format") != "pcbphys.thermal.result/1":
        raise ValueError("Expected a pcbphys.thermal.result/1 report")
    if digest({k: v for k, v in report.items() if k != "result_sha256"}) != report.get("result_sha256"):
        raise ValueError("Thermal result digest mismatch")
    if digest(report.get("task")) != report.get("task_sha256"):
        raise ValueError("Thermal task digest mismatch")
    task = ThermalTask.model_validate(report.get("task"))
    if report.get("status") == "abstain":
        if report.get("verdict") != "inconclusive" or report.get("markers") != []:
            raise ValueError("An abstention cannot certify a threshold")
        return
    if (
        report.get("status") != "ok"
        or not isinstance(report.get("quality"), dict)
        or report["quality"].get("passed") is not True
        or report["quality"].get("reasons") != []
        or report.get("hardware_validation") != "not_established"
        or report.get("scope") != ("steady_electrothermal" if task.electrical else "steady_thermal")
    ):
        raise ValueError("Invalid thermal status or quality")
    n = len(task.sources)
    r = _matrix(report.get("rth_k_per_w"))
    t = np.asarray(report.get("site_temperature_c"))
    if (
        report.get("site_order") != [s.id for s in task.sources]
        or t.shape != (n,)
        or r.shape != (n, n)
        or r.dtype.kind not in "iuf"
        or t.dtype.kind not in "iuf"
        or not np.isfinite(r).all()
        or not np.isfinite(t).all()
        or r.diagonal().min() <= 0
        or r.min() < -1e-8
        or np.max(np.abs(r - r.T)) > 1e-8 * r.diagonal().max()
        or np.linalg.eigvalsh((r + r.T) * 0.5).min() < -1e-10 * r.diagonal().max()
    ):
        raise ValueError("Invalid thermal sites or resistance matrix")
    if task.electrical is None:
        expected = task.boundary.ambient_c + r @ [s.power_w for s in task.sources]
        if report.get("electrical") is not None or not np.allclose(t, expected, rtol=1e-9, atol=1e-8):
            raise ValueError("Thermal matrix and site temperatures disagree")
    elif not isinstance(report.get("electrical"), dict):
        raise ValueError("Missing DC feedback")


def site_temperatures(report: dict, powers_w) -> np.ndarray:
    """Replay passive site averages for an array of [cases, sites] nonnegative powers."""
    verify(report)
    if report["status"] != "ok" or report["task"]["electrical"] is not None:
        raise ValueError("Matrix replay requires an accepted thermal-only result")
    data = _matrix(powers_w)
    if (
        data.ndim != 2
        or data.shape[1] != len(report["site_order"])
        or data.dtype.kind not in "iuf"
        or not np.isfinite(data).all()
        or np.any(data < 0)
    ):
        raise ValueError("Expected a nonnegative finite array [cases, sites] in watts")
    with np.errstate(over="ignore", invalid="ignore"):
        result = report["task"]["boundary"]["ambient_c"] + data @ np.asarray(report["rth_k_per_w"]).T
    if not np.isfinite(result).all() or np.any(result > report["task"]["settings"]["max_model_c"]):
        raise ValueError("Site temperature exceeds max_model_c")
    return result
