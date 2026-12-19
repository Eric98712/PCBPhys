"""Read-only, source-bound SI and PI evaluations of one saved PCB."""

from __future__ import annotations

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
from ..si.export import write_touchstone as write_si
from ..stackup import parse_root
from .analysis import analyze, verdict
from .discovery import discover
from .schema import BoardResult, BoardTask, load_task, schema_for

__all__ = [
    "BoardTask",
    "code_hash",
    "load_task",
    "schema_for",
    "solve",
    "solve_file",
    "write_touchstone",
]


@lru_cache(maxsize=1)
def code_hash() -> str:
    sha = sha256(jlc_hash().encode())
    root = Path(__file__).parent
    for path in sorted([*root.glob("*.py"), root.parent / "kicad.py", root.parent / "stackup.py"]):
        sha.update(path.name.encode())
        sha.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return sha.hexdigest()


def _unavailable(exc):
    reason, markers = getattr(exc, "code", "model_or_input_error"), []
    if isinstance(exc, Exclusion):
        reason, markers = exc.reason, [exc.marker]
    elif isinstance(exc, ArithmeticError):
        reason = "numerical_failure"
    return {
        "status": "abstain",
        "verdict": "inconclusive",
        "reasons": [reason],
        "detail": str(exc)[:1024],
        "checks": [],
        "markers": markers,
        "mapping": {},
        "result": None,
    }


def _verify_source(result, expected):
    if result is None:
        return
    for found in (
        result.get("provenance", {}).get("kicad_sha256"),
        result.get("geometry", {}).get("board_sha256"),
    ):
        if found is not None and found != expected:
            raise ValueError("Solver used a different board snapshot")


def solve(task: BoardTask | dict, *, base_dir: str | Path = ".") -> dict:
    job = BoardTask.model_validate(task.model_dump() if isinstance(task, BoardTask) else task)
    path = Path(base_dir) / job.project
    if job.kicad:
        raw = path.read_bytes()
        board = parse_root(raw)
        source = {
            "type": "kicad",
            "title": path.stem,
            "board_sha256": sha256(raw).hexdigest(),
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
    source["source"] = job.source
    fingerprint = source["board_sha256"]
    candidates, inventory = discover(board, kicad=job.kicad)
    analyses, markers = {}, []
    for name, req in job.analyses.items():
        try:
            row = analyze(job, req, board, base_dir, name)
        except (ValueError, ArithmeticError, GEOSException) as exc:
            row = _unavailable(exc)
        _verify_source(row["result"], fingerprint)
        row.update(kind=req.kind, board_sha256=fingerprint)
        analyses[name] = row
        markers.extend({**m, "analysis": name, "root_cause": None} for m in row["markers"])
    if job.kicad:
        if sha256(path.read_bytes()).hexdigest() != fingerprint:
            raise ValueError("Board changed during evaluation. Retry from a stable snapshot")
    else:
        board.unchanged()
    statuses = {r["status"] for r in analyses.values()}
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
        "limitations": [
            "Independent passive models on one PCB snapshot. No SI/PI feedback or active-device co-simulation.",
            "Review candidates are heuristic, not predicted violations. Stimuli and budgets must be supplied.",
            "Only requested checks contribute to verdict. Numerical changes are screens, not certified bounds.",
            "Observation ports are not inferred physical causes. All marker coordinates are in mm.",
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
