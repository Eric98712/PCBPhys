"""Read-only adapter for indexed EasyEDA Pro PCB source documents."""

from __future__ import annotations

import hashlib
from functools import lru_cache
from pathlib import Path

from ..contract import digest
from .extract import channel, plane_pair
from .geometry import Exclusion
from .reader import Board, read_board
from .schema import JlcTask, load_task

__all__ = ["Board", "JlcTask", "load_task", "read_board", "solve", "solve_file"]


@lru_cache(maxsize=1)
def _code_hash():
    sha = hashlib.sha256()
    for path in sorted(Path(__file__).parent.glob("*.py")):
        sha.update(path.name.encode())
        sha.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return sha.hexdigest()


def solve(
    task: JlcTask | dict,
    *,
    base_dir: str | Path = ".",
    summary: bool = False,
    check_with: str | None = None,
    solver=None,
):
    """Return a normal eye or PDN result with source provenance, or a geometry exclusion."""
    job = JlcTask.model_validate(task)
    board = read_board(Path(base_dir) / job.project, job.pcb)
    check = board.validate(check_with) if check_with is not None else None
    source = {
        "type": "jlceda",
        "title": board.path.stem,
        "uuid": board.uuid,
        "y_axis": "up",
        "board_sha256": board.board_sha256,
        "project_sha256": board.project_sha256,
        "adapter_sha256": _code_hash(),
        "request_sha256": digest(job.model_dump()),
        "coordinate_unit": "mil",
        "layer_order": [row["id"] for row in board.stack() if row["copper"]],
        "thickness_unit": job.thickness_unit,
        "stackup_source": job.source,
        "format_check": check,
    }
    try:
        if job.analysis.kind == "eye":
            from ..eye import solve as eye

            model, route, provenance = channel(board, job)
            result = eye(model, route=route, include_waveform=not summary, solver=solver)
        else:
            from ..pdn import solve as pdn

            model, provenance = plane_pair(board, job)
            options = {"solver": solver} if solver is not None else {}
            result = pdn(model, include_curves=not summary, **options)
            for marker in result["markers"]:
                marker["pad_id"] = provenance["pad_ids"][marker["port"]]
                marker["drive_pad_id"] = provenance["pad_ids"][marker["drive"]]
        source.update(provenance)
    except Exclusion as exc:
        result = {
            "format": "pcbphys.jlceda.exclusion/1",
            "name": job.name,
            "analysis": job.analysis.kind,
            "status": "abstain",
            "verdict": "inconclusive",
            "reason": exc.reason,
            "detail": str(exc),
            "markers": [exc.marker]
            if exc.marker["at_mm"] is not None or exc.marker["object_id"]
            else [],
        }
    board.unchanged()
    result["board"] = source
    result.pop("result_sha256", None)
    result["result_sha256"] = digest(result)
    return result


def solve_file(path: str | Path, **options):
    return solve(load_task(path), base_dir=Path(path).parent, **options)
