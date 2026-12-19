"""Text interchange for prepared C++ channels. No board paths or executable instructions."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from ..si.analysis import Geometry, prepare
from ..si.board import UnsupportedBoard
from ..si.schema import Broadband
from .analysis import _screen, geometry
from .schema import EyeTask, Route, load_task
from .signal import UnresolvedEye, make_drive


def _row(*values) -> str:
    return " ".join(format(value, ".17g") for value in values)


def _serialize(job, model) -> str:
    channel = model.job
    loss = channel.loss
    lossy = isinstance(loss, Broadband)
    rows = [
        "pcbphys.si.sections/1",
        _row(len(model.lines), channel.lines, channel.reference_ohm, loss.faces if lossy else 0),
        _row(
            loss.rho_ohm_m,
            loss.return_factor,
            loss.tan_delta,
            loss.reference_hz,
            loss.low_hz,
            loss.high_hz,
        )
        if lossy
        else "0 0 0 0 0 0",
        _row(job.bitrate_bps, channel.edge.rise_ps, channel.edge.incident_v, job.samples_per_ui),
    ]
    for lines in (model.lines, model.coarse, model.small_domain):
        for line in lines:
            values = [line.length_mm, line.width_mm, line.thickness_mm]
            for mode in range(channel.lines):
                values.extend((line.lm[mode], line.cm[mode], line.sub[mode]))
            rows.append(_row(*values))
    return "\n".join(rows) + "\n"


def export_sections(path: str | Path) -> str:
    """Check geometry and sampling before exporting. No eye verdict is implied."""
    path = Path(path)
    route = None
    if path.suffix.lower() == ".jlc":
        from ..jlceda import channel, read_board
        from ..jlceda import load_task as load_jlc
        from ..jlceda.geometry import Exclusion

        source = load_jlc(path)
        if source.analysis.kind != "eye":
            raise ValueError("Expected a signal channel task")
        board = read_board(path.parent / source.project, source.pcb)
        try:
            raw, location, _ = channel(board, source)
        except Exclusion as exc:
            raise UnresolvedEye(exc.reason, str(exc)) from exc
        board.unchanged()
        job = EyeTask.model_validate(raw)
        route = Route.model_validate(location)
        route.check(job.channel)
    else:
        job = load_task(path)
    try:
        geo = geometry(job.channel, path.parent)
        if job.reverse:
            geo = Geometry(geo.segments[::-1], geo.provenance)
        model = prepare(job.channel, geo)
    except UnsupportedBoard as exc:
        raise UnresolvedEye(exc.code, str(exc)) from exc
    except (ArithmeticError, np.linalg.LinAlgError) as exc:
        raise UnresolvedEye("numerical_failure", str(exc)) from exc
    info = route.model_dump(exclude_none=True) if route else geo.provenance
    _, issues = _screen(model, make_drive(job), info)
    if issues:
        raise UnresolvedEye(issues[0], ", ".join(issues))
    return _serialize(job, model)
