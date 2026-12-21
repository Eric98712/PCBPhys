"""A bounded cache of CAD geometry for repeated single-board route experiments."""

from __future__ import annotations

from collections import OrderedDict
from copy import deepcopy
from hashlib import sha256
from pathlib import Path
from threading import RLock

from ..contract import digest
from .schema import BoardTask


class RouteSession:
    """Reuse a single unchanged PCB and up to 32 geometry plans, never solved responses.

    The first route-only task reads the project normally. A changed board or index
    causes a fresh read, even for a same-size edit with a restored timestamp.
    Mixed or unrelated board tasks always use the regular single-call path.
    """

    def __init__(self):
        self._lock = RLock()
        self.clear()

    def clear(self):
        with self._lock:
            self._key = None
            self._source = None
            self._routing = None
            self._plans = OrderedDict()

    def solve(self, task: BoardTask | dict, *, base_dir: str | Path = ".") -> dict:
        from . import _solve

        job = BoardTask.model_validate(task.model_dump() if isinstance(task, BoardTask) else task)
        if not job.analyses or any(a.kind != "route" for a in job.analyses.values()):
            return _solve(job, base_dir)
        with self._lock:
            try:
                return _solve(job, base_dir, self)
            except Exception:
                self.clear()
                raise

    def _read(self, job, path, read):
        key = (path.resolve(strict=True), path.name, job.pcb, job.thickness_unit)
        if self._key == key:
            board, source, _, _ = self._source
            if job.kicad:
                valid = sha256(path.read_bytes()).hexdigest() == source["board_sha256"]
            else:
                try:
                    board.unchanged()
                    valid = board.path.resolve(strict=True) == board.path and (
                        board.project is None
                        or (board.project.parent / "pcb" / board.path.name).resolve(strict=True)
                        == board.path
                    )
                except (OSError, ValueError):
                    valid = False
            if not valid:
                self.clear()
        if self._key != key:
            self.clear()
            self._source = read(job, path)
            self._key = key
        board, source, candidates, inventory = self._source
        return board, deepcopy(source), deepcopy(candidates), deepcopy(inventory)

    def _snapshot(self, board, job, fingerprint, make):
        if self._routing is None:
            self._routing = make(board, job, fingerprint)
        return self._routing

    def _geometry(self, s, req, make, series=None):
        # Every input used by topology, transitions, _projection, _clip and
        # minimum-length selection is included. Numerical parameters, ports,
        # loads and via cards are re-evaluated on every call.
        key = digest(
            [
                series,
                req.model_dump(
                    include={
                        "net",
                        "reference_net",
                        "clearance_mm",
                        "min_window_mm",
                        "probe_offset_mm",
                        "side_er_by_layer",
                        "loss",
                    }
                ),
            ]
        )
        if key not in self._plans:
            plan = make(s, req, series)
            if len(self._plans) >= 32:
                self._plans.popitem(last=False)
            self._plans[key] = plan
        self._plans.move_to_end(key)
        # The result contains editable lists of coordinates. No report can
        # mutate the stored plans or the original layout for the next request.
        return deepcopy(self._plans[key])
