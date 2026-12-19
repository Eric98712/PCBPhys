"""Radiation risk screen. A budget is an engineering decision, never a compliance test."""

import math

import numpy as np

from ..bounce.schema import BounceTask
from ..core import current
from ..physics import common
from .fields import C, centre, phasors, radiation
from .schema import EmiResult, EmiTask

__all__ = ["EmiTask", "code_hash", "from_return", "schema_for", "solve", "verify"]


def code_hash():
    return common.sources("emi", "bounce")


def schema_for(kind):
    return common.schema(kind, EmiTask, EmiResult)


def verify(report):
    common.verify(EmiResult, report, code_hash())


def from_return(task, port_id):
    """Reuse a prescribed port current. The caller must supply the actual radiating path."""
    job = common.validated(BounceTask, task)
    for port in job.ports:
        if port.id == port_id and port.drive:
            wave = port.drive
            if wave.points[0].current_a != wave.points[-1].current_a:
                raise ValueError("Return drive is not a continuous single period")
            return {"kind": "periodic", "waveform": wave.model_dump()}
    raise ValueError("Expected a driven ground port")


def _geometry(task, paths, f):
    info, reasons = [], []
    min_distance = math.inf
    for e, path in zip(task.emitters, paths, strict=True):
        origin = centre(path)
        p = path - origin
        length = float(np.linalg.norm(np.diff(p, axis=0), axis=1).sum())
        size = float(length * 1e-3 * f[-1] / C)
        area = None
        if e.kind == "uniform_loop":
            area = (np.cross(p[:-1], p[1:]).sum(axis=0) / 2).tolist()
            if np.linalg.norm(area) < 1e-10 * length**2:
                reasons.append(f"{e.id}: degenerate or cancelling loop area")
        if size > 0.1:
            reasons.append(f"{e.id}: path length exceeds one tenth wavelength")
        for o in task.observers:
            distance = float(np.linalg.norm(o.at_mm - origin) * 1e-3 * f[0] / C)
            min_distance = min(min_distance, distance)
            if distance < 2:
                reasons.append(f"{e.id}/{o.id}: far-zone observation requires at least two wavelengths")
        info.append(
            {
                "id": e.id,
                "kind": e.kind,
                "centre_mm": origin.tolist(),
                "length_mm": length,
                "vector_area_mm2": area,
                "max_length_in_wavelengths": size,
            }
        )
    return info, {
        "passed": not reasons,
        "reasons": reasons,
        "min_distance_in_wavelengths": min_distance,
        "max_length_in_wavelengths": max(i["max_length_in_wavelengths"] for i in info),
    }


def _peak(o, task, info, paths, f, amps, kernel):
    total = np.zeros((len(f), 3), complex)
    individual = []
    for path, drive in zip(paths, amps, strict=True):
        part = kernel(path, np.array(o.at_mm), f) * drive[:, None] * 1e6
        total += part
        individual.append(np.linalg.norm(part, axis=1))
    coherent = np.linalg.norm(total, axis=1)
    bound = np.sum(individual, axis=0)
    if not np.isfinite(bound).all() or np.any(coherent > bound * (1 + 1e-12) + 1e-15):
        raise ArithmeticError("Radiation superposition consistency check failed")
    screened = coherent if task.aggregation == "coherent" else bound
    j = int(np.argmax(screened))
    contributions = [
        {
            "emitter": e["id"],
            "centre_mm": e["centre_mm"],
            "rms_a": float(abs(amps[i][j])),
            "rms_uv_m": float(individual[i][j]),
        }
        for i, e in enumerate(info)
    ]
    contributions.sort(key=lambda x: -x["rms_uv_m"])
    spectrum = None
    if task.include_spectrum:
        spectrum = {
            "rms_uv_m": coherent.tolist(),
            "bound_uv_m": bound.tolist(),
            "real_uv_m": total.real.tolist(),
            "imag_uv_m": total.imag.tolist(),
        }
    worst = float(screened[j])
    margin = 20 * (math.log10(o.limit_uv_m) - math.log10(worst)) if worst > 0 else None
    return {
        "observer": o.id,
        "at_mm": o.at_mm,
        "frequency_hz": float(f[j]),
        "rms_uv_m": float(coherent[j]),
        "bound_uv_m": float(bound[j]),
        "screened_uv_m": worst,
        "limit_uv_m": o.limit_uv_m,
        "margin_db": margin,
        "contributions": contributions,
        "spectrum": spectrum,
    }


def solve(task, *, base_dir="."):
    task = common.validated(EmiTask, task)
    f = np.array(task.frequencies_hz)
    paths = [np.array(e.vertices_mm) for e in task.emitters]
    info, quality = _geometry(task, paths, f)
    peaks, markers = [], []
    if quality["passed"]:
        core = current()
        kernel = core.transients.radiation if core else radiation
        amps = [phasors(e.drive, f) for e in task.emitters]
        for o in task.observers:
            peak = _peak(o, task, info, paths, f, amps, kernel)
            peaks.append(peak)
            if peak["screened_uv_m"] > o.limit_uv_m:
                main = peak["contributions"][0]
                markers.append(
                    {
                        "kind": "radiation_risk",
                        "emitter": main["emitter"],
                        "centre_mm": main["centre_mm"],
                        "observer": o.id,
                        "frequency_hz": peak["frequency_hz"],
                        "screened_uv_m": peak["screened_uv_m"],
                        "limit_uv_m": o.limit_uv_m,
                    }
                )
    return common.finish(
        EmiResult,
        task,
        code_hash(),
        format="pcbphys.emi.result/1",
        status="ok" if quality["passed"] else "abstain",
        verdict="abstain" if not quality["passed"] else "risk" if markers else "within_budget",
        compliance="not_assessed",
        aggregation=task.aggregation,
        frequencies_hz=task.frequencies_hz,
        quality=quality,
        emitters=info,
        peaks=peaks,
        markers=markers,
    )
