"""Machine-readable contracts and integrity checks for stored PDN results."""

from __future__ import annotations

from ..contract import digest
from .schema import PdnTask


def schema_for(kind: str = "task"):
    task = PdnTask.model_json_schema()
    defs = task["$defs"]
    target = {
        "required": ["target_mohm"],
        "properties": {
            "target_mohm": {"type": ["number", "array"]},
            "budget_mv": {"type": "null"},
            "step_a": {"type": "null"},
        },
    }
    budget = {
        "required": ["budget_mv", "step_a"],
        "properties": {
            "target_mohm": {"type": "null"},
            "budget_mv": {"type": "number"},
            "step_a": {"type": "number"},
        },
    }
    defs["Probe"]["oneOf"] = [target, budget]
    defs["Shunt"]["oneOf"] = [
        {"properties": {"kind": {"const": "source"}, "c_nf": {"type": "null"}}},
        {"properties": {"kind": {"const": "decap"}, "c_nf": {"type": "number"}}, "required": ["c_nf"]},
    ]
    if kind == "task":
        return task
    if kind != "result":
        raise ValueError("Choose task or result")
    number = {"type": "number"}
    vector = {"type": "array", "items": number}
    digest_schema = {"type": "string", "pattern": "^[a-f0-9]{64}$"}
    verdict = {"enum": ["pass", "fail", "inconclusive"]}
    location = {"type": "array", "minItems": 2, "maxItems": 2, "items": number}
    curve = {key: vector for key in ("real_mohm", "imag_mohm", "abs_mohm", "target_mohm")}
    curve["spatial_bound_mohm"] = {"type": "array", "items": {"type": ["number", "null"]}}
    per_probe = {
        "id": {"type": "string"},
        "drive": {"type": "string"},
        "observe": {"type": "string"},
        "kind": {"enum": ["self", "transfer"]},
        "verdict": verdict,
        "worst_ratio": number,
        "worst_hz": number,
        "peak_mohm": number,
        "peak_hz": number,
        "at_worst_mohm": number,
        "at_worst_target_mohm": number,
        "at_worst_spatial_bound_mohm": {"type": ["number", "null"]},
        "at_worst_numeric_guard_mohm": number,
        "peak_stable": {"type": "boolean"},
        "ambiguous_samples": {"type": "integer", "minimum": 0},
        "sampled_excess_bands": {"type": "array", "items": {"type": "object"}},
    }
    probe = {
        "type": "object",
        "required": list(per_probe),
        "properties": {
            **per_probe,
            "curve": {"type": "object", "required": list(curve), "properties": curve},
        },
    }
    evidence = {
        "type": {"const": "impedance_excess"},
        "role": {"const": "observation"},
        "port": {"type": "string"},
        "drive": {"type": "string"},
        "drive_mm": location,
        "at_mm": location,
        "probe_id": {"type": "string"},
        "frequency_hz": number,
        "magnitude_mohm": number,
        "target_mohm": number,
        "ratio": number,
        "spatial_bound_mohm": number,
        "numeric_guard_mohm": number,
        "root_cause": {"type": "null"},
    }
    task.pop("$defs")
    fields = {
        "format": {"const": "pcbphys.pdn.result/1"},
        "status": {"enum": ["ok", "abstain"]},
        "verdict": verdict,
        "name": {"type": "string"},
        "scope": {"const": "sampled_passive_plane_pair"},
        "hardware_validation": {"const": "not_established"},
        "model": {"type": "string"},
        "task_sha256": digest_schema,
        "code_sha256": digest_schema,
        "result_sha256": digest_schema,
        "backend": {"type": "string"},
        "task": task,
        "probes": {"type": "array", "items": probe},
        "markers": {
            "type": "array",
            "items": {"type": "object", "properties": evidence, "required": list(evidence)},
        },
    }
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$defs": defs,
        "title": "PCBPhys plane-pair impedance assessment",
        "type": "object",
        "required": list(fields),
        "additionalProperties": False,
        "properties": {
            **fields,
            "frequency_hz": vector,
            "quality": {"type": "object"},
            "reason": {"type": "string"},
            "detail": {"type": "string"},
            "board": {"type": "object"},
        },
        "if": {"properties": {"status": {"const": "ok"}}},
        "then": {
            "required": ["quality"],
            "properties": {
                "verdict": {"enum": ["pass", "fail"]},
                "probes": {"minItems": 1},
            },
        },
        "else": {"required": ["reason"], "properties": {"verdict": {"const": "inconclusive"}}},
    }


def verify(report):
    if report.get("format") != "pcbphys.pdn.result/1":
        raise ValueError("Expected a pcbphys.pdn.result/1 report")
    if digest({k: v for k, v in report.items() if k != "result_sha256"}) != report.get("result_sha256"):
        raise ValueError("PDN result digest mismatch")
    if digest(report["task"]) != report.get("task_sha256"):
        raise ValueError("PDN task digest mismatch")
    if "frequency_hz" in report:
        length = len(report["frequency_hz"])
        if not length or any(
            len(column) != length for p in report["probes"] for column in p["curve"].values()
        ):
            raise ValueError("Inconsistent PDN curve lengths")
