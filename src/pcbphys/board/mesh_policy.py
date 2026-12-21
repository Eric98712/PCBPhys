"""Bounded mesh trials. No change to terminals, loads, tolerance, physics or verification depth."""

from __future__ import annotations

from math import ceil, sqrt

from ..mesh import MeshBudgetExceeded
from ..resolution import _via_checks
from ..schema import Settings
from .schema import BoardTask, SheetRequest

_NUMERICAL = {
    "large_interior_flux_jumps",
    "mesh_change_exceeds_tolerance",
    "load_case_mesh_change_exceeds_tolerance",
}
_TRIALS = 4


def with_auto_mesh(task: BoardTask | dict, max_nodes: int) -> BoardTask:
    """Apply an explicit host ceiling to DC and magnetic requests. Do not lift a saved cap."""
    job = task if isinstance(task, BoardTask) else BoardTask.model_validate(task)
    limit = Settings(max_nodes=max_nodes).max_nodes
    data = job.model_dump()
    for name, r in job.analyses.items():
        if not isinstance(r, SheetRequest):
            continue
        row = data["analyses"][name]
        if (
            r.auto_mesh is False
            or r.settings.adaptive_passes == 0
            or r.settings.levels < 2
            or getattr(r, "via_model", "axial") != "axial"
        ):
            row["settings"]["max_nodes"] = min(limit, r.settings.max_nodes)
            continue
        row["auto_mesh"] = True
        saved = "max_nodes" in r.settings.model_fields_set
        row["settings"]["max_nodes"] = min(limit, r.settings.max_nodes) if saved else limit
    return BoardTask.model_validate(data)


def _settings(spec, **changes):
    return Settings.model_validate({**spec.model_dump(), **changes})


def _diagnostic(run):
    q = run.report["quality"]
    last = q["levels"][-1]
    change = last["changes"].get("link_a_per_a")
    info = {
        "status": run.report["status"],
        "reasons": q["reasons"],
        "flux_indicator": q["flux_indicator"]["max"],
        "nodes": [m["mesh_nodes"] for m in q["levels"]],
    }
    if change and not change["passed"]:
        i, j = change["worst_margin_index"]
        link = run.report["links"][i]
        via = next((v for v in run.board.job.vias if v.id == link["id"] and link["kind"] == "via"), None)
        info["unresolved_branch"] = {
            **({"at_mm": via.at_mm, "layers": link["layers"], "net": via.net} if via else {}),
            "id": run.report["links"][i]["id"],
            "port": run.report["ports"][j]["id"],
            "change_a_per_a": change["change_at_index"],
            "limit_a_per_a": change["limit_at_index"],
        }
    return info


def _edge(value):
    return float(f"{value:.2g}")


def _next(spec, info, cap):
    """Try a different starting triangulation if pilot refinement alone was insufficient."""
    if not info["reasons"] or not set(info["reasons"]) <= _NUMERICAL:
        return None
    edge = spec.max_edge_mm
    passes = spec.adaptive_passes
    if passes is None:
        passes = 6
    elif "unresolved_branch" in info and 8 <= passes < 10:
        # A coarse reserve mesh can still need more local redistribution at a rim.
        passes = 10
    elif "unresolved_branch" in info:
        # More initial resolution around lands but reserve room for the nested pair.
        edge = _edge(0.75 * edge)
        passes = max(3, passes - 1)
    elif info["nodes"][-1] < cap / 4:
        edge = _edge(edge / 2)
    elif passes < 16:
        passes = min(16, passes + 3)
    else:
        return None
    return _settings(spec, max_nodes=cap, max_edge_mm=edge, adaptive_passes=passes)


def _reserve(spec, cap):
    # Increase the initial edge by sqrt(2), roughly halving bulk triangles.
    # Never remove any CAD constraints, barrel nodes, contacts or final checks.
    return _settings(
        spec,
        max_nodes=cap,
        max_edge_mm=_edge(spec.max_edge_mm * sqrt(2)),
        adaptive_passes=spec.adaptive_passes or 8,
    )


def _sides(board):
    """Increase polygon resolution from the measured sag / permissible sag ratio."""
    spec = board.job.settings
    failures = _via_checks(board) if board.job.vias else []
    if not failures:
        return None
    ratio = max(item["size_mm"] / item["limit_mm"] for item in failures)
    count = min(512, 4 * ceil(spec.via_sides * sqrt(ratio) * 1.05 / 4))
    if count > spec.via_sides:
        return count, max(failures, key=lambda f: f["size_mm"] / f["limit_mm"])
    return None


def run_mesh(model, req, mapping, resolve, solve, *, eligible):
    original = model.settings
    auto = req.auto_mesh is True
    enabled = (
        (eligible or auto)
        and req.auto_mesh is not False
        and original.levels >= 2
        and original.adaptive_passes != 0
        and req.via_model == "axial"
        and (auto or original.adaptive_passes is None)
    )
    if not enabled:
        return solve(resolve(model))

    cap = original.max_nodes
    spec = original
    if auto and spec.adaptive_passes is None:
        # Large ceilings need not make every small signal study expensive.
        spec = _settings(spec, max_nodes=min(cap, 250_000))
    history = []
    for i in range(_TRIALS if auto else 3):
        task = model.model_copy(update={"settings": spec})
        physical = resolve(task)
        precheck = _sides(physical) if auto else None
        if precheck and i < _TRIALS - 1:
            n, finding = precheck
            history.append(
                {
                    "status": "abstain",
                    "reasons": ["via_polygon_unresolved"],
                    "settings": spec.model_dump(),
                    "stage": "geometry",
                    "finding": finding,
                }
            )
            spec = _settings(spec, via_sides=n)
            del physical
            continue
        try:
            run = solve(physical)
        except MeshBudgetExceeded as exc:
            if not auto:
                raise
            record = {
                "status": "abstain",
                "reasons": [exc.code],
                "settings": spec.model_dump(),
                "stage": "mesh",
            }
            if exc.sheet_nodes is not None:
                record["required_sheet_nodes"] = sum(exc.sheet_nodes.values())
                record["sheet_nodes_by_layer"] = exc.sheet_nodes
            history.append(record)
            # At most two coarsenings. No automatic relaxation of the hard ceiling.
            if i == _TRIALS - 1 or sum(r["stage"] == "mesh" for r in history) > 2:
                exc.attempts = history
                exc.attempt_settings = spec
                raise
            spec = _reserve(spec, cap)
            del physical
            continue
        info = _diagnostic(run)
        history.append({**info, "settings": spec.model_dump(), "stage": "solve"})
        if i == 0 and info["reasons"] and set(info["reasons"]) <= _NUMERICAL:
            mapping["initial_mesh"] = info
        next_spec = _next(spec, info, cap)
        if (
            next_spec is None
            or i == (_TRIALS - 1 if auto else 2)
            or (not auto and i > 0 and info["nodes"][-1] >= cap / 4)
            or any(r["settings"] == next_spec.model_dump() for r in history)
        ):
            if auto or len(history) > 1:
                mapping["mesh_attempts"] = history
            return run
        del run, physical
        spec = next_spec
    raise AssertionError("Mesh trial budget must end with a checked result or a refusal")
