"""Continuous far-end shunt capacitance search for a linear passive SI task."""

from __future__ import annotations

from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import numpy as np
from pydantic import TypeAdapter

from .. import __version__
from ..contract import decode, digest
from ..si.analysis import analyze, geometry, prepare
from ..si.board import UnsupportedBoard
from ..stream import stream_code_hash
from ..stream.sampling import read_window, traces
from .schema import Abstained, Accepted, Request
from .search import Search

RESULT = TypeAdapter(Accepted | Abstained)


def code_hash():
    h = sha256(stream_code_hash().encode())
    for path in sorted(Path(__file__).parent.glob("*.py")):
        h.update(path.name.encode())
        h.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def _at(model, pf):
    job = model.job.model_copy(deep=True)
    job.victim.far.capacitance_pf = pf
    return replace(model, job=job)


def _screen(model):
    data = analyze(model, full=False)
    if data["status"] != "ok":
        raise UnsupportedBoard("upstream_si", ", ".join(data["quality"]["reasons"]))
    return data["quality"]


def _run(req, model):
    # All unloaded SI checks are invariant in C. The RC time scale is
    # increasing, so screen the largest capacitance before subdivision.
    baseline = _screen(_at(model, req.max_pf))
    search = Search(req, model, baseline)
    leaves = search.run()
    result = search.results(leaves)
    # Independently re-evaluate the witness using the standard loaded solver.
    candidate = _at(model, result["peak_witness_pf"])
    t, signals, period = traces(candidate, _screen(candidate))
    check = read_window(
        t,
        *(v[search.port] for v in signals),
        max(period, search.wrap_floor * search.amp),
        req.window,
    )
    peak = max(result["points"], key=lambda p: p["peak_v"])
    diff = max(
        abs(check["worst_abs_v"] - peak["peak_v"]),
        abs(check["observed_change_v"] - peak["observed_change_v"]),
    )
    if diff > 5e-12 * search.amp:
        raise ArithmeticError("Witness disagrees with the ordinary SI solver")
    quality = {
        "passed": True,
        "reasons": [],
        "si_at_max_pf": baseline,
        "determinant_floor": min(c.determinant_floor for c in search.curves),
        "peak_replay_change_v": diff,
        "time_screen_max": max(c.screen for c in leaves),
        "screen_limit": req.task.settings.step_atol,
        "dt_ps": float(search.grid.dt_s * 1e12),
        "intervals": len(leaves),
    }
    return quality, result


def evaluate(request: Request | dict, *, base_dir: str | Path = ".") -> dict:
    """Range of C at the far terminal. A resolved exceedance means at least one witness."""
    req = Request.model_validate(request.model_dump() if isinstance(request, Request) else request)
    board = None
    try:
        with np.errstate(divide="raise", invalid="raise", over="raise", under="ignore"):
            geo = geometry(req.task, base_dir)
            board = geo.provenance.get("board_sha256")
            quality, result = _run(req, prepare(req.task, geo))
    except (UnsupportedBoard, ArithmeticError, np.linalg.LinAlgError) as exc:
        result = None
        board = getattr(exc, "board_sha256", board)
        quality = {
            "passed": False,
            "reasons": [getattr(exc, "code", "numerical_failure")],
            "detail": str(exc),
            "coordinates_mm": getattr(exc, "coordinates_mm", None),
        }
    body = {
        "format": "pcbphys.caprange.result/1",
        "status": "ok" if quality["passed"] else "abstain",
        "scope": "finite_fourier_grid_piecewise_linear_far_shunt_capacitance",
        "hardware_validation": "not_established",
        "provenance": {
            "version": __version__,
            "code_sha256": code_hash(),
            "input_sha256": digest(req.model_dump()),
            "board_sha256": board,
        },
        "specification": req.model_dump(),
        "quality": quality,
        "metrics": result,
    }
    report = {**body, "result_sha256": digest(body)}
    RESULT.validate_python(report)
    return report


def solve_file(path: str | Path):
    p = Path(path)
    return evaluate(decode(p.read_bytes()), base_dir=p.parent)
