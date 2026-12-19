"""Summary-only evaluation for many conditions and paired, finite design scenarios."""

from __future__ import annotations

import copy
from pathlib import Path
from typing import Literal, Self

import numpy as np
from pydantic import Field, model_validator

from ..contract import digest
from ..schema import Name, Spec
from .analysis import Geometry, analyze, failure, finalize, geometry, prepare
from .board import UnsupportedBoard
from .schema import Edge, Er, Length, Resistance, SiTask, Victim


class Variant(Spec):
    id: Name
    lengths_mm: list[Length] | None = Field(default=None, min_length=1, max_length=128)
    edge: Edge | None = None
    reference_ohm: Resistance | None = None
    victim: Victim | None = None


class BatchSpec(Spec):
    format: Literal["pcbphys.si.batch/1"]
    variants: list[Variant] = Field(min_length=1, max_length=4096)

    @model_validator(mode="after")
    def unique(self) -> Self:
        if len({v.id for v in self.variants}) != len(self.variants):
            raise ValueError("Duplicate variant id")
        return self


class Scenario(Spec):
    id: Name
    er: Er | None = None
    height_mm: float | None = Field(default=None, ge=0.001, le=10)
    thickness_mm: float | None = Field(default=None, ge=0, le=10)
    edge: Edge | None = None
    victim: Victim | None = None


Metric = Literal[
    "max_s11_abs",
    "max_insertion_loss_db",
    "max_next_abs",
    "max_fext_abs",
    "max_sdd11_abs",
    "max_differential_insertion_loss_db",
    "max_flight_ps",
    "mode_skew_ps",
    "max_z_deviation_ohm",
    "max_reflected_fraction",
    "next_peak_v",
    "fext_peak_v",
    "max_differential_reflected_fraction",
    "loaded_near_peak_v",
    "loaded_far_peak_v",
]


class CompareSpec(Spec):
    format: Literal["pcbphys.si.compare/1"]
    metric: Metric
    margin: float = Field(
        ge=0, le=1e12, description="Practical equivalence margin in the metric's native units"
    )
    scenarios: list[Scenario] = Field(default_factory=list, max_length=64)

    @model_validator(mode="after")
    def unique(self) -> Self:
        if len({v.id for v in self.scenarios} | {"nominal"}) != len(self.scenarios) + 1:
            raise ValueError("Scenario ids must be unique. nominal is reserved")
        return self


def _replace(job: SiTask, row: Variant | Scenario) -> SiTask:
    obj = job.model_dump()
    if row.edge:
        obj["edge"] = row.edge.model_dump()
    if row.victim:
        obj["victim"] = row.victim.model_dump()
    if isinstance(row, Variant):
        if row.reference_ohm is not None:
            obj["reference_ohm"] = row.reference_ohm
        if row.lengths_mm is not None:
            if not job.segments or len(row.lengths_mm) != len(job.segments):
                raise ValueError("Length variants need one entry per explicit segment, never a board")
            for seg, l in zip(obj["segments"], row.lengths_mm, strict=True):
                seg["length_mm"] = l
    else:
        for key in ("height_mm", "thickness_mm", "er"):
            value = getattr(row, key)
            if value is not None:
                if job.stackup == "from_board" or job.stackup.lower_plies or job.stackup.upper_plies:
                    raise ValueError("Use a separate physical stack for a changed layered construction")
                obj["stackup"][key] = value
    return SiTask.model_validate(obj)


def _summary(job: SiTask, geo: Geometry | UnsupportedBoard):
    if isinstance(geo, UnsupportedBoard):
        return failure(geo)
    if job.segments:
        geo = Geometry(job.segments, geo.provenance)
    try:
        return analyze(prepare(job, geo), full=False)
    except (ArithmeticError, np.linalg.LinAlgError) as exc:
        return failure(exc)


def _source(job, folder):
    try:
        geo = geometry(job, folder)
    except UnsupportedBoard as exc:
        return exc, {**getattr(exc, "geometry", {}), "board_sha256": exc.board_sha256}
    return geo, geo.provenance


def _amplitude_key(job: SiTask):
    # The base layout, loss law, sweep and numerical settings cannot vary
    # inside a batch. These are precisely the allowed non-amplitude changes.
    edge = job.edge
    victim = job.victim
    return (
        tuple(s.length_mm for s in job.segments) if job.segments else None,
        job.reference_ohm,
        (edge.rise_ps, edge.window_ps) if edge else None,
        tuple((port.resistance_ohm, port.capacitance_pf) for port in (victim.near, victim.far))
        if victim
        else None,
    )


def _scale(result: dict, ratio: float):
    # Quality checks use normalized waves. Do not scale dimensionless metrics,
    # voltage fractions, or ps and ohm quantities.
    row = copy.deepcopy(result)
    if row["metrics"] is not None:
        observed = row["quality"].get("time", {}).get("peak_sampling_changes", {})
        for fields in (row["metrics"], row["metric_changes"], observed):
            for key in fields:
                if key.endswith("_v"):
                    fields[key] *= ratio
    return row


def batch(task: dict | SiTask, spec: dict | BatchSpec, *, base_dir: Path | str = "."):
    """Keep cross sections hot while changing lengths, incident edges or real port impedances."""
    job = SiTask.model_validate(task)
    spec = BatchSpec.model_validate(spec)
    geo, source = _source(job, base_dir)
    rows = []
    solved = {}
    for v in spec.variants:
        variant = _replace(job, v)
        key = _amplitude_key(variant)
        amplitude = variant.edge.incident_v if variant.edge else 1.0
        if key not in solved:
            result = _summary(variant, geo)
            solved[key] = (amplitude, result)
        else:
            previous, base = solved[key]
            result = _scale(base, amplitude / previous)
        rows.append({"variant": v.model_dump(exclude_none=True), **result})
    count = sum(r["status"] == "ok" for r in rows)
    return finalize(
        {
            "status": "ok" if count == len(rows) else "abstain",
            "spec_sha256": digest(spec.model_dump()),
            "specification": job.model_dump(),
            "geometry": source,
            "accepted": count,
            "total": len(rows),
            "unique_responses": len(solved),
            "rows": rows,
        },
        job,
        "batch-result",
    )


def _judgement(a, b, metric, margin):
    if a["status"] != "ok" or b["status"] != "ok":
        return {"decision": "abstain", "reason": "quality_gate"}
    left = a["metrics"][metric]
    right = b["metrics"][metric]
    shift = a["metric_changes"][metric] + b["metric_changes"][metric]
    diff = left - right
    # This is a sensitivity screen. No claim of interval enclosure.
    if diff + shift < -margin:
        decision = "left_lower"
    elif diff - shift > margin:
        decision = "right_lower"
    elif abs(diff) + shift <= margin:
        decision = "equivalent"
    else:
        decision = "abstain"
    return {"decision": decision, "left_minus_right": diff, "observed_change_sum": shift}


def compare(
    left: dict | SiTask, right: dict | SiTask, spec: dict | CompareSpec, *, base_dirs=(".", ".")
):
    """Same reference, edge, sampling, materials and settings across each pair."""
    a, b = SiTask.model_validate(left), SiTask.model_validate(right)
    config = CompareSpec.model_validate(spec)
    for attr in ("lines", "stackup", "loss", "reference_ohm", "sweep", "edge", "victim", "settings"):
        if getattr(a, attr) != getattr(b, attr):
            raise ValueError(f"Comparison requires matching {attr}")
    if a.kicad and b.kicad:
        for attr in ("nets", "reference_net", "clearance_mm"):
            if getattr(a.kicad, attr) != getattr(b.kicad, attr):
                raise ValueError(f"Comparison requires consistent {attr}")
    key = config.metric
    if key in {"loaded_near_peak_v", "loaded_far_peak_v"} and a.victim is None:
        raise ValueError("This metric requires explicit victim loads in both tasks")
    if a.lines == 1 and key in {
        "next_peak_v",
        "fext_peak_v",
        "max_fext_abs",
        "max_next_abs",
        "mode_skew_ps",
        "max_sdd11_abs",
        "max_differential_reflected_fraction",
        "max_differential_insertion_loss_db",
    }:
        raise ValueError("This metric needs a pair")
    if a.edge is None and key in {
        "max_reflected_fraction",
        "max_differential_reflected_fraction",
        "next_peak_v",
        "fext_peak_v",
    }:
        raise ValueError("This metric needs an incident edge")
    (gl, pl), (gr, pr) = (_source(j, d) for j, d in zip((a, b), base_dirs, strict=True))
    if (
        a.stackup == "from_board"
        and not isinstance(gl, UnsupportedBoard)
        and not isinstance(gr, UnsupportedBoard)
        and any(
            pl[k] != pr[k]
            for k in ("resolved_stackup", "signal_layer", "reference_layers", "port_inset_mm")
        )
    ):
        raise ValueError("Board comparisons require matching resolved layers, materials and port insets")
    rows = []
    for condition in [Scenario(id="nominal"), *config.scenarios]:
        qa = _summary(_replace(a, condition), gl)
        qb = _summary(_replace(b, condition), gr)
        decision = _judgement(qa, qb, key, config.margin)
        rows.append(
            {"scenario": condition.model_dump(exclude_none=True), "left": qa, "right": qb, **decision}
        )
    choices = {r["decision"] for r in rows}
    decision = next(iter(choices)) if len(choices) == 1 else "abstain"
    return finalize(
        {
            "status": "ok" if decision != "abstain" else "abstain",
            "decision": decision,
            "metric": key,
            "margin": config.margin,
            "rows": rows,
            "geometry": {"left": pl, "right": pr},
            "right_name": b.name,
            "left_specification": a.model_dump(),
            "right_specification": b.model_dump(),
            "right_input_sha256": digest(b.model_dump()),
            "spec_sha256": digest(config.model_dump()),
            "scope_note": "Lower is preferred. Nominal and finite paired scenarios only. Observed changes are not error bounds.",
        },
        a,
        "comparison",
    )
