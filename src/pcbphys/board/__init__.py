"""Read-only, source-bound SI and PI evaluations of one saved PCB."""

from __future__ import annotations

from copy import deepcopy
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

from shapely.errors import GEOSException

from .. import __version__, kicad
from ..contract import digest
from ..core import provenance
from ..jlceda import _code_hash as jlc_hash
from ..jlceda import read_board
from ..jlceda.geometry import Exclusion
from ..mesh import MeshBudgetExceeded
from ..si.export import write_touchstone as write_si
from ..stackup import parse_root
from .analysis import analyze, verdict
from .discovery import discover
from .draft import draft_task
from .kicad_layout import Snapshot
from .magnetic_model import MagneticModel
from .mesh_policy import with_auto_mesh
from .recommendations import recommendations
from .route_contract import compare_pair
from .route_export import write_route_touchstone
from .route_session import RouteSession
from .routes import route, with_routes
from .schema import BoardResult, BoardTask, SheetRequest, load_task, schema_for

__all__ = [
    "BoardTask",
    "MagneticModel",
    "RouteSession",
    "code_hash",
    "compare_pair",
    "draft_task",
    "load_task",
    "schema_for",
    "solve",
    "solve_file",
    "with_auto_mesh",
    "with_routes",
    "write_route_touchstone",
    "write_touchstone",
]


@lru_cache(maxsize=1)
def code_hash() -> str:
    sha = sha256(jlc_hash().encode())
    root = Path(__file__).parent
    for path in sorted(
        [
            *root.glob("*.py"),
            *(root.parent / "loops").glob("*.py"),
            *(root.parent / "si").glob("*.py"),
            root.parent / "kicad.py",
            root.parent / "stackup.py",
            root.parent / "transition.py",
            root.parent / "thermal" / "native.py",
        ]
    ):
        sha.update(path.relative_to(root.parent).as_posix().encode())
        sha.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return sha.hexdigest()


def _unavailable(exc, req):
    reason, markers = getattr(exc, "code", "model_or_input_error"), []
    mapping = {}
    if isinstance(exc, Exclusion):
        reason, markers = exc.reason, [exc.marker]
    elif isinstance(exc, MeshBudgetExceeded) and isinstance(req, SheetRequest):
        settings = getattr(exc, "attempt_settings", req.settings)
        if hasattr(exc, "attempts"):
            mapping["mesh_attempts"] = exc.attempts
        budget = {
            "max_nodes": settings.max_nodes,
            "levels": settings.levels,
            "max_edge_mm": settings.max_edge_mm,
        }
        if exc.sheet_nodes is not None:
            budget["required_sheet_nodes"] = sum(exc.sheet_nodes.values())
            budget["sheet_nodes_by_layer"] = exc.sheet_nodes
        mapping["mesh_budget"] = budget
    elif isinstance(exc, ArithmeticError):
        reason = "numerical_failure"
    return {
        "status": "abstain",
        "verdict": "inconclusive",
        "reasons": [reason],
        "detail": str(exc)[:1024],
        "checks": [],
        "markers": markers,
        "mapping": mapping,
        "result": None,
    }


def _verify_source(result, expected):
    if result is None:
        return
    for found in (
        result.get("board_sha256"),
        result.get("provenance", {}).get("kicad_sha256"),
        result.get("geometry", {}).get("board_sha256"),
    ):
        if found is not None and found != expected:
            raise ValueError("Solver used a different board snapshot")


def _read(job, path):
    if job.kicad:
        raw = path.read_bytes()
        board = Snapshot(parse_root(raw), sha256(raw).hexdigest())
        source = {
            "type": "kicad",
            "title": path.stem,
            "board_sha256": board.board_sha256,
            "y_axis": "down",
            "coordinate_unit": "mm",
            "layer_order": kicad._layer_names(board),
        }
    else:
        board = read_board(path, job.pcb)
        source = {
            "type": "jlceda",
            "title": board.path.stem,
            "uuid": board.uuid,
            "board_sha256": board.board_sha256,
            "project_sha256": board.project_sha256,
            "y_axis": "up",
            "coordinate_unit": "mil",
            "thickness_unit": job.thickness_unit,
            "layer_order": [row["id"] for row in board.stack() if row["copper"]],
        }
    candidates, inventory = discover(board, kicad=job.kicad)
    return board, source, candidates, inventory


def solve(task: BoardTask | dict, *, base_dir: str | Path = ".") -> dict:
    job = BoardTask.model_validate(task.model_dump() if isinstance(task, BoardTask) else task)
    return _solve(job, base_dir)


def _solve(job, base_dir, session=None):
    path = Path(base_dir) / job.project
    board, source, candidates, inventory = (
        _read(job, path) if session is None else session._read(job, path, _read)
    )
    source["source"] = job.source
    fingerprint = source["board_sha256"]
    analyses, markers = {}, []
    routing = None
    for name, req in job.analyses.items():
        try:
            if req.kind == "route":
                from .route_layout import snapshot

                if routing is None:
                    routing = (
                        snapshot(board, job, fingerprint)
                        if session is None
                        else session._snapshot(board, job, fingerprint, snapshot)
                    )
                row = route(routing, req, code_hash(), session, components=inventory["components"])
            else:
                row = analyze(job, req, board, base_dir, name, inventory)
        except (ValueError, ArithmeticError, GEOSException) as exc:
            row = _unavailable(exc, req)
            if req.kind == "power_loop":
                from .power_loop import locate_exclusion

                locate_exclusion(row["markers"], row["reasons"], board, req)
        _verify_source(row["result"], fingerprint)
        if req.kind == "route" and routing is not None and "thickness_check" in routing.stack:
            row["mapping"].update(
                basis=routing.stack["basis"],
                signoff_eligible=False,
                thickness_check=routing.stack["thickness_check"],
            )
        row.update(kind=req.kind, board_sha256=fingerprint)
        analyses[name] = row
        markers.extend({**m, "analysis": name, "root_cause": None} for m in row["markers"])
    if job.kicad:
        try:
            data = board.inspect(include_terminals=not job.analyses)
            inventory["geometry"] = deepcopy(data) if session is not None else data
        except (ValueError, ArithmeticError, GEOSException) as exc:
            inventory["geometry"] = {
                "unavailable": str(exc)[:512],
                "reason": getattr(exc, "reason", "model_or_input_error"),
                "marker": getattr(exc, "marker", None),
            }
        if sha256(path.read_bytes()).hexdigest() != fingerprint:
            raise ValueError("Board changed during evaluation. Retry from a stable snapshot")
    else:
        board.unchanged()
    statuses = {r["status"] for r in analyses.values()}
    if not analyses and "unavailable" in inventory.get("geometry", {}):
        statuses.add("partial")
    body = {
        "format": "pcbphys.board.result/1",
        "name": job.name,
        "status": "partial" if len(statuses) > 1 else next(iter(statuses), "ok"),
        "verdict": verdict(r["verdict"] for r in analyses.values()),
        "scope": "independent_same_board_models",
        "hardware_validation": "not_established",
        "board": source,
        "provenance": {
            **provenance(),
            "version": __version__,
            "code_sha256": code_hash(),
            "input_sha256": digest(job.model_dump()),
        },
        "critical_nets": candidates,
        "discovery": inventory,
        "analyses": analyses,
        "markers": markers,
        "recommendations": recommendations(analyses, job.analyses),
        "limitations": [
            "Independent passive models on one PCB snapshot. No SI/PI feedback or active-device co-simulation.",
            "Review candidates are heuristic, not predicted violations. Stimuli and budgets must be supplied.",
            "Only requested checks contribute to verdict. Numerical changes are screens, not certified bounds.",
            "Observation ports are not inferred physical causes. All marker coordinates are in mm.",
        ],
    }
    for name, row in analyses.items():
        if row["kind"] == "power_loop":
            from .power_loop import scope

            body["provenance"].setdefault("power_loop", {})[name] = scope()
        if row["kind"] != "pdn":
            continue
        evidence = row["mapping"].get("provenance", {})
        if evidence.get("auto_decoupling"):
            body["provenance"].setdefault("auto_decoupling", {})[name] = {
                "estimated_package_default": [p["reference"] for p in evidence["attached"]],
                "excluded_unresolved": [
                    p["reference"] for p in evidence["excluded"] if p["status"] == "unresolved"
                ],
            }
    body["result_sha256"] = digest(body)
    BoardResult.model_validate(body)
    return body


def solve_file(path: str | Path) -> dict:
    return solve(load_task(path), base_dir=Path(path).parent)


def write_touchstone(report: dict, path: str | Path, *, analysis: str | None = None):
    """Select one numerically accepted SI channel, including one within a partial board report."""
    BoardResult.model_validate(report)
    if report["result_sha256"] != digest({k: v for k, v in report.items() if k != "result_sha256"}):
        raise ValueError("Board report digest mismatch")
    choices = [k for k, v in report["analyses"].items() if v["kind"] == "si"]
    if analysis is None and len(choices) == 1:
        analysis = choices[0]
    if analysis not in choices:
        raise ValueError("Select exactly one SI analysis ID for Touchstone export")
    row = report["analyses"][analysis]
    if row["status"] != "ok":
        raise ValueError("Cannot export an unaccepted SI channel")
    fingerprint = report["board"]["board_sha256"]
    if (
        row["board_sha256"] != fingerprint
        or row["result"]["geometry"].get("board_sha256") != fingerprint
    ):
        raise ValueError("SI source differs from the selected board")
    write_si(row["result"], path)
