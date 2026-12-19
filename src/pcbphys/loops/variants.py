"""Independent batch status and common-scenario comparisons with explicit abstention."""

from __future__ import annotations

from pydantic import ValidationError

from ..contract import digest
from ..si.board import UnsupportedBoard
from .evaluate import _solve, evaluate, failure, finalize, loop_code_hash, resolve
from .schema import BatchSpec, CompareSpec, LoopJob, Scenario, Slot, Via


def batch(tasks, spec, *, base_dirs=None):
    spec = BatchSpec.model_validate(spec)
    jobs = [LoopJob.model_validate(task) for task in tasks]
    folders = ["."] * len(jobs) if base_dirs is None else list(base_dirs)
    if len(jobs) != len(spec.cases) or len(folders) != len(jobs):
        raise ValueError("One task and one base directory per case")
    code = loop_code_hash()
    rows = []
    for case, job, folder in zip(spec.cases, jobs, folders, strict=True):
        if case.task is not None and case.task != job:
            raise ValueError("Inline specification differs from submitted task")
        r = _solve(job, folder, False, code)
        rows.append(
            {
                "id": case.id,
                "name": job.name,
                "status": r["status"],
                "metrics": r["metrics"],
                "quality": r["quality"],
                "result_sha256": r["result_sha256"],
                "input_sha256": r["provenance"]["input_sha256"],
                "board_sha256": r["geometry"].get("board_sha256"),
            }
        )
    n = sum(row["status"] == "ok" for row in rows)
    request = spec.model_dump()
    for case in request["cases"]:
        case.pop("path" if case["path"] is None else "task")
    inputs = {"spec": request, "tasks": [j.model_dump() for j in jobs]}
    return finalize(
        {
            "status": "ok" if n == len(rows) else "abstain",
            "spec": request,
            "accepted": n,
            "total": len(rows),
            "coverage": n / len(rows),
            "rows": rows,
        },
        inputs,
        "batch-result",
        code,
    )


def _source(job, folder):
    try:
        return resolve(job, folder)
    except UnsupportedBoard as exc:
        return exc, {"type": "kicad", "board_sha256": exc.board_sha256}


def _scaled(geom, scenario, info):
    raw = geom.model_dump()
    raw["height_mm"] *= scenario.height_scale
    if isinstance(geom, Via):
        for t in [raw["signal"], *raw["returns"]]:
            t["radius_mm"] *= scenario.radius_scale
        if info.get("via_records"):
            radii = {r["id"]: r["land_radius_mm"] for r in info["via_records"]}
            if any(t["radius_mm"] >= radii[t["id"]] for t in [raw["signal"], *raw["returns"]]):
                raise UnsupportedBoard("scaled_land", "Scenario consumes a complete annular ring")
            if raw["height_mm"] > info["min_edge_clearance_mm"]:
                raise UnsupportedBoard(
                    "near_plane_edge", "Scaled height exceeds the available plane margin"
                )
    return type(geom).model_validate(raw)


def _entry(job, source, scenario):
    g, info = source
    if isinstance(g, UnsupportedBoard):
        return failure(g)
    try:
        changed = _scaled(g, scenario, info)
    except ValidationError:
        return failure(
            UnsupportedBoard("scaled_geometry", "Geometry is no longer physical under this scenario")
        )
    except UnsupportedBoard as exc:
        return failure(exc)
    row = evaluate(job, changed, info)
    return {**row, "resolved": changed.model_dump()}


def _decision(left, right, change, margin):
    diff = left - right
    if diff - change > margin:
        decision = "right_lower"
    elif diff + change < -margin:
        decision = "left_lower"
    elif abs(diff) + change <= margin:
        decision = "equivalent"
    else:
        decision = "abstain"
    return {"decision": decision, "left_minus_right_nh": diff, "observed_change_sum_nh": change}


def _judge(a, b, margin):
    if a["status"] != "ok" or b["status"] != "ok":
        return {"decision": "abstain", "reason": "quality_gate"}
    x, y = a["metrics"], b["metrics"]
    primary = _decision(
        x["value_nh"],
        y["value_nh"],
        a["quality"]["observed_change_nh"] + b["quality"]["observed_change_nh"],
        margin,
    )
    out = {"decision": primary["decision"], "primary": primary}
    if x.get("alternative_aperture_source"):
        s, t = x["alternative_aperture_source"], y["alternative_aperture_source"]
        alt = _decision(
            s["value_nh"], t["value_nh"], s["observed_change_nh"] + t["observed_change_nh"], margin
        )
        out["alternative_aperture_source"] = alt
        if alt["decision"] != out["decision"]:
            out.update(decision="abstain", reason="source_boundary_sensitivity")
    if out["decision"] == "abstain" and "reason" not in out:
        out["reason"] = "numerical_sensitivity"
    return out


def _compatible(a, b, config, p, q):
    for attr in ("test_frequency_hz", "er", "reference_ohm", "settings"):
        if getattr(a, attr) != getattr(b, attr):
            raise ValueError(f"Paired jobs require matching {attr}")
    if a.geometry.kind.split("_")[0] != b.geometry.kind.split("_")[0]:
        raise ValueError("Cannot rank a slot increment against a via section")
    if a.geometry.kind.startswith("slot") and any(s.radius_scale != 1 for s in config.scenarios):
        raise ValueError("A slot has no via radius to scale")
    if hasattr(a.geometry, "path") and hasattr(b.geometry, "path"):
        for key in ("net", "reference_net", "drill_basis", "plating_um", "reference_layers"):
            if getattr(a.geometry, key, None) != getattr(b.geometry, key, None):
                raise ValueError(f"Different board assumptions for {key}")
    if any(isinstance(g, UnsupportedBoard) for g in (p, q)):
        return
    if isinstance(p, Slot):
        for attr in ("width_mm", "height_mm", "negative_mm", "positive_mm"):
            if getattr(p, attr) != getattr(q, attr):
                raise ValueError(f"Slot increments require the same unbroken line and plane ({attr})")
    elif (
        p.height_mm != q.height_mm
        or p.signal.radius_mm != q.signal.radius_mm
        or p.antipad_radius_mm != q.antipad_radius_mm
    ):
        raise ValueError(
            "Use the same reference separation, signal barrel and source aperture for both transitions"
        )


def compare(left, right, spec, *, base_dirs=(".", ".")):
    a, b = LoopJob.model_validate(left), LoopJob.model_validate(right)
    config = CompareSpec.model_validate(spec)
    folder_a, folder_b = base_dirs
    p, q = _source(a, folder_a), _source(b, folder_b)
    _compatible(a, b, config, p[0], q[0])
    rows = []
    for scenario in [Scenario(id="nominal"), *config.scenarios]:
        x, y = _entry(a, p, scenario), _entry(b, q, scenario)
        rows.append(
            {"scenario": scenario.model_dump(), "left": x, "right": y, **_judge(x, y, config.margin_nh)}
        )
    answers = {r["decision"] for r in rows}
    answer = rows[0]["decision"] if len(answers) == 1 else "abstain"
    inputs = {"left": a.model_dump(), "right": b.model_dump(), "spec": config.model_dump()}
    return finalize(
        {
            "status": "ok" if answer != "abstain" else "abstain",
            "decision": answer,
            "reason": "scenario_sensitivity" if len(answers) > 1 else rows[0].get("reason"),
            "inputs": inputs,
            "left_geometry": p[1],
            "right_geometry": q[1],
            "rows": rows,
            "input_pair_sha256": [digest(a.model_dump()), digest(b.model_dump())],
            "scope_note": "Lower local inductance only. Finite scenarios and numerical changes are not error bounds.",
        },
        inputs,
        "compare-result",
        loop_code_hash(),
    )
