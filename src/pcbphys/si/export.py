"""Portable full reports and Touchstone 1.x RI export."""

from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np

from ..contract import digest
from .network import inspect_network
from .schema import SiTask


def accepted_arrays(report: dict) -> tuple[np.ndarray, np.ndarray]:
    if (
        not isinstance(report, dict)
        or report.get("format") != "pcbphys.si.result/1"
        or report.get("status") != "ok"
        or report.get("quality", {}).get("passed") is not True
    ):
        raise ValueError("An accepted SI report is required")
    if digest({k: v for k, v in report.items() if k != "result_sha256"}) != report.get("result_sha256"):
        raise ValueError("SI report digest mismatch")
    task = SiTask.model_validate(report["specification"])
    if report["provenance"]["input_sha256"] != digest(task.model_dump()):
        raise ValueError("Task digest mismatch")
    data = report["sweep"]
    f = np.asarray(data["frequency_hz"], dtype=float)
    re, im = (np.asarray(data[k], dtype=float) for k in ("s_real", "s_imag"))
    n = task.lines * 2
    ports = ["near1", "far1"] if n == 2 else ["near1", "near2", "far1", "far2"]
    if (
        re.shape != im.shape
        or re.shape != (task.sweep.points, n, n)
        or report["port_order"] != ports
        or report["reference_ohm"] != task.reference_ohm
        or not np.array_equal(f, np.linspace(task.sweep.start_hz, task.sweep.stop_hz, task.sweep.points))
    ):
        raise ValueError("Inconsistent frequency grid or ports")
    s = re + 1j * im
    diagnostics = inspect_network(s, task.loss.model == "lossless")
    if (
        not np.isfinite(s).all()
        or diagnostics["max_singular_value"] > 1 + 1e-8
        or diagnostics["reciprocity_max_abs"] > 1e-9
        or (diagnostics["unitarity_max_abs"] or 0) > 1e-8
    ):
        raise ValueError("SI network failed integrity checks")
    return f, s


def write_touchstone(report: dict, path: Path | str) -> None:
    """Two ports use 11,21,12,22. Four or more are ordered by row."""
    f, s = accepted_arrays(report)
    target = Path(path)
    n = s.shape[-1]
    if target.suffix.lower() != f".s{n}p":
        raise ValueError("Touchstone extension must match the number of ports")
    header = [
        "! PCBPhys quasi-TEM, numerical model only, no hardware validation",
        "! Ports: " + ", ".join(report["port_order"]),
        "! result_sha256 " + report["result_sha256"],
        f"# Hz S RI R {report['reference_ohm']:.17g}",
    ]
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="ascii", dir=target.parent, delete=False) as out:
        temp = Path(out.name)
        try:
            out.write("\n".join(header) + "\n")
            for hz, a in zip(f, s, strict=True):
                rows = a.T.reshape(1, 4) if n == 2 else a
                for i, row in enumerate(rows):
                    prefix = f"{hz:.17g} " if i == 0 else "  "
                    out.write(prefix + " ".join(f"{z.real:.17g} {z.imag:.17g}" for z in row) + "\n")
        except BaseException:
            out.close()
            temp.unlink(missing_ok=True)
            raise
    try:
        temp.replace(target)
    finally:
        temp.unlink(missing_ok=True)


def result_schema() -> dict:
    """Shape-independent JSON contract. accepted_arrays also checks cross-field invariants."""
    number = {"type": "number"}
    vec = {"type": "array", "items": number, "minItems": 1}
    matrix = {"type": "array", "items": vec, "minItems": 1}
    tensor = {"type": "array", "items": matrix, "minItems": 2}
    hashed = {"type": "string", "pattern": "^[a-f0-9]{64}$"}
    numerical = {"type": ["object", "null"], "additionalProperties": number}
    solved = ["sections", "sweep", "mode_order", "time", "nominal_modal_flight_ps"]
    required = [
        "name",
        "format",
        "status",
        "quality",
        "scope",
        "hardware_validation",
        "specification",
        "provenance",
        "reference_ohm",
        "port_order",
        "geometry",
        "assumptions",
        "metrics",
        "metric_changes",
        "result_sha256",
    ]
    port_orders = [["near1", "far1"], ["near1", "near2", "far1", "far2"]]
    section_properties = {
        "index": {"type": "integer", "minimum": 0},
        "offset_mm": number,
        "width_mm": number,
        "length_mm": number,
        "gap_mm": {"type": ["number", "null"]},
        "z_quasistatic_ohm": vec,
        "effective_er": vec,
        "flight_ps": vec,
        "c_vacuum_f_m": matrix,
        "c_f_m": matrix,
        "c_substrate_f_m": matrix,
        "field_quality": {"type": "object"},
        "rlgc": {
            "type": "array",
            "minItems": 1,
            "items": {
                "type": "object",
                "required": ["frequency_hz", "r_ohm_m", "l_h_m", "g_s_m", "c_f_m"],
                "properties": {
                    "frequency_hz": number,
                    **{k: matrix for k in ("r_ohm_m", "l_h_m", "g_s_m", "c_f_m")},
                },
            },
        },
    }
    waves = {
        "time_ps": vec,
        "incident_v": vec,
        "reflected_v": vec,
        "through_v": vec,
        "tdr_ohm": {"type": "array", "items": {"type": ["number", "null"]}},
    }
    task = SiTask.model_json_schema()
    definitions = task.pop("$defs", {})
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$defs": definitions,
        "type": "object",
        "title": "PCBPhys SI result v1",
        "additionalProperties": False,
        "required": required,
        "properties": {
            "name": {"type": "string"},
            "format": {"const": "pcbphys.si.result/1"},
            "scope": {"const": "quasi_tem_passive_symmetric"},
            "hardware_validation": {"const": "not_established"},
            "status": {"enum": ["ok", "abstain"]},
            "quality": {
                "type": "object",
                "required": ["passed", "reasons"],
                "properties": {
                    "passed": {"type": "boolean"},
                    "reasons": {"type": "array", "items": {"type": "string"}},
                },
            },
            "specification": task,
            "provenance": {
                "type": "object",
                "required": ["code_sha256", "input_sha256", "version", "python", "numpy", "scipy"],
                "properties": {"code_sha256": hashed, "input_sha256": hashed},
            },
            "reference_ohm": number,
            "port_order": {"enum": port_orders},
            "geometry": {"type": "object", "required": ["type"]},
            "assumptions": {"type": "array", "items": {"type": "string"}},
            "metrics": numerical,
            "metric_changes": numerical,
            "result_sha256": hashed,
            "sections": {
                "type": "array",
                "minItems": 1,
                "items": {
                    "type": "object",
                    "required": list(section_properties),
                    "properties": section_properties,
                },
            },
            "sweep": {
                "type": "object",
                "required": ["frequency_hz", "s_real", "s_imag"],
                "properties": {"frequency_hz": vec, "s_real": tensor, "s_imag": tensor},
            },
            "mode_order": {"enum": [["single"], ["even", "odd"]]},
            "nominal_modal_flight_ps": vec,
            "time": {"type": ["object", "null"], "required": list(waves), "properties": waves},
        },
        "if": {"properties": {"status": {"const": "ok"}}},
        "then": {
            "required": solved,
            "properties": {
                "metrics": {
                    "type": "object",
                    "required": ["max_s11_abs", "max_insertion_loss_db", "max_flight_ps"],
                },
                "metric_changes": {"type": "object"},
                "quality": {"properties": {"passed": {"const": True}, "reasons": {"maxItems": 0}}},
            },
        },
        "else": {
            "properties": {
                "quality": {"properties": {"passed": {"const": False}, "reasons": {"minItems": 1}}}
            }
        },
    }
