"""Keep one baseline and the physical question fixed while layouts change.

Only a section list or the basename of a prepared KiCad snapshot may change.
The envelope contains a decision on one physical observable. It never collapses
different metrics, loads or unknown materials into a design score.
"""

from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path

from pydantic import TypeAdapter

from ...contract import decode, digest
from ...core import backend, current, provenance
from ...coupling.schema import Coating, CouplingTask
from ...loads import LoadCase, LoadStudy
from ...loads import code_hash as loads_hash
from ...schema import Name
from .. import CouplingStudy
from .schema import REQUEST, RESPONSE, Board

__all__ = ["REQUEST", "RESPONSE", "CandidateStudy", "code_hash", "run"]

MAX_LINE = 65536
ID = TypeAdapter(Name)


def code_hash():
    h = sha256(loads_hash().encode())
    for path in sorted(Path(__file__).parent.glob("*.py")):
        h.update(path.name.encode())
        h.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def _invalid(identifier, error):
    return {"id": identifier, "status": "invalid", "result": None, "error": error}


def _decision(rows):
    reasons = [reason for row in rows for reason in row["reasons"]]
    changes = [row["change"] for row in rows if row["change"] is not None]
    directions = {change["direction"] for change in changes}
    if "indeterminate" in directions:
        reasons.append("within_numerical_sensitivity")
        directions.remove("indeterminate")
    if len(directions) > 1:
        reasons.append("scenario_reversal")
    if reasons:
        return None, list(dict.fromkeys(reasons))
    if not rows or len(changes) != len(rows) or len(directions) != 1:
        raise ArithmeticError("Incomplete comparison")
    direction = directions.pop()
    if "delta" in changes[0]:
        values = [c["delta"] for c in changes]
        return {"direction": direction, "delta_min": min(values), "delta_max": max(values)}, []
    if "delta_window_v_per_v" in changes[0]:
        intervals = [c["delta_window_v_per_v"] for c in changes]
        return {
            "direction": direction,
            "delta_window_v_per_v": [min(p[0] for p in intervals), max(p[1] for p in intervals)],
        }, []
    return {
        "direction": direction,
        "smaller_over_larger_max": max(c["smaller_over_larger_max"] for c in changes),
    }, []


def _layout(design, result=None):
    reasons = list(design["reasons"])
    if result:
        reasons += result["quality"]["reasons"]
    return {
        **{
            k: design[k]
            for k in ("coordinates_mm", "affected_reference", "input_sha256", "board_sha256")
        },
        "reasons": list(dict.fromkeys(reasons)),
        "readout": design.get("readout"),
        "load_sensitivity_v_per_v": result["quality"]["diagnostics"].get("sensitivity_v_per_v")
        if result
        else None,
    }


def _scenario(record, *, loaded):
    if loaded:
        ends = {k: _layout(record[k + "_design"], record[k]) for k in ("baseline", "candidate")}
        coating = record["candidate_design"]["context"]["coating"]
        reasons = record["quality"]["reasons"]
        change = record["metrics"]
        witnesses = record["quality"]["diagnostics"].get("witnesses", [])
    else:
        ends = {k: _layout(record[k]) for k in ("baseline", "candidate")}
        coating = record["coating"]
        reasons, change, witnesses = record["reasons"], record["change"], []
    return {
        "coating": coating,
        **ends,
        "reasons": reasons,
        "change": change,
        "witnesses": witnesses,
    }


def _same_board(rows, key):
    if len({row[key]["board_sha256"] for row in rows}) != 1:
        raise ArithmeticError("Geometry snapshot changed between material scenarios")


class CandidateStudy:
    """One evaluator per baseline, ordered path pair, metric and operating condition.

    The caller supplies a stable read-only snapshot directory for KiCad candidates.
    Explicit models accept complete ordered section lists, with no path access.
    """

    def __init__(
        self,
        baseline,
        *,
        metric=None,
        load=None,
        base_dir=".",
        boards=None,
        additional_coatings=(),
        resolution=None,
    ):
        self._core = current()
        if (metric is None) == (load is None):
            raise ValueError("Provide either a metric or a fixed load")
        job = CouplingTask.model_validate(
            baseline.model_dump() if isinstance(baseline, CouplingTask) else baseline
        )
        if resolution is not None:
            raw = job.model_dump()
            raw["settings"]["resolution"] = resolution
            job = CouplingTask.model_validate(raw)
        if bool(job.kicad) != (boards is not None):
            raise ValueError("Only KiCad baselines require a candidate board folder")
        self._boards = None if boards is None else Path(boards).resolve(strict=True)
        if self._boards is not None and not self._boards.is_dir():
            raise ValueError("Expected a board folder")
        self._job = job.model_dump()
        if not isinstance(additional_coatings, (list, tuple)):
            raise TypeError("Expected a list of coating scenarios")
        extra = [
            Coating.model_validate(v.model_dump() if isinstance(v, Coating) else v).model_dump()
            for v in additional_coatings
        ]
        if extra and (job.coating or len({(e["thickness_mm"], e["er"]) for e in extra}) != len(extra)):
            raise ValueError("Specify distinct additional films on an uncoated task")
        self._films = [self._job["coating"], *extra]
        self._load = None
        if load is None:
            self._study = CouplingStudy(job, base_dir=base_dir, metric=metric, additional_coatings=extra)
            self._metric = metric
            self._units = {"integrated_cm_pf": "pF", "integrated_lm_nh": "nH"}.get(metric, "1")
            # Reuse the already solved snapshot, including any refusal coordinates.
            fixed = [_layout(r) for r in self._study._baseline]
        else:
            case = LoadCase.model_validate(load.model_dump() if isinstance(load, LoadCase) else load)
            self._load = case.model_dump()
            rc = case.unknown.kind == "parallel_rc"
            self._metric = "loaded_peak" if rc else "passive_transfer"
            self._units = "V/V" if rc else "1"
            self._studies = [
                LoadStudy(dict(self._job, coating=film), base_dir=base_dir) for film in self._films
            ]
            reports = [study.evaluate(self._load) for study in self._studies]
            fixed = [_layout(r["design"], r) for r in reports]
        if len({v["board_sha256"] for v in fixed}) != 1:
            raise ValueError("Baseline changed between material scenarios")
        self._code = code_hash()
        self._session = digest(
            {
                "code": self._code,
                **provenance(),
                "metric": self._metric,
                "load": self._load,
                "baseline": [(v["input_sha256"], v["board_sha256"]) for v in fixed],
            }
        )
        self._blocked = None
        if any(v["reasons"] for v in fixed):
            self._blocked = []
            for film, v in zip(self._films, fixed, strict=True):
                board_fault = not self._load or "board_abstained" in v["reasons"]
                code = "baseline_abstained" if board_fault else "baseline_load_abstained"
                self._blocked.append(
                    {
                        "coating": film,
                        "baseline": v,
                        "candidate": None,
                        "witnesses": [],
                        "change": None,
                        "reasons": [code] if v["reasons"] else [],
                    }
                )

    def _candidate(self, request):
        raw = self._job.copy()
        if isinstance(request, Board):
            if self._boards is None:
                raise ValueError("An explicit baseline requires sections")
            path = self._boards / request.board
            # No absolute paths, subdirectories, path aliases or redirected files.
            if (
                request.board != request.board.strip()
                or path.name != request.board
                or path.suffix != ".kicad_pcb"
                or path.is_symlink()
                or path.resolve(strict=True).parent != self._boards
                or not path.is_file()
            ):
                raise ValueError("Expected a board snapshot under the selected folder")
            raw["kicad"] = dict(raw["kicad"], path=request.board)
        else:
            if self._boards is not None:
                raise ValueError("A KiCad baseline requires a board")
            raw["sections"] = [p.model_dump() for p in request.sections]
        return CouplingTask.model_validate(raw).model_dump()

    def _assess(self, candidate):
        folder = self._boards or "."
        if self._blocked is not None:
            records, rows = [], self._blocked
        elif self._load is None:
            report = self._study.evaluate(candidate, base_dir=folder)
            records = [report]
            rows = [_scenario(r, loaded=False) for r in report["scenarios"]]
        else:
            records = [
                study.compare(LoadStudy(dict(candidate, coating=film), base_dir=folder), self._load)
                for study, film in zip(self._studies, self._films, strict=True)
            ]
            rows = [_scenario(r, loaded=True) for r in records]
        if len(rows) != len(self._films):
            raise ArithmeticError("Missing material scenario")
        if records:
            for end in ("baseline", "candidate"):
                _same_board(rows, end)
        metrics, reasons = _decision(rows)
        if records and self._load is None and metrics != records[0]["metrics"]:
            raise ArithmeticError("Contradictory comparison")
        body = {
            "format": "pcbphys.feedback.stream/1",
            "hardware_validation": "not_established",
            "session_sha256": self._session,
            **provenance(),
            "code_sha256": self._code,
            "candidate_evaluated": bool(records),
            "candidate_input_sha256": digest(candidate),
            "resolution": self._job["settings"]["resolution"],
            "comparisons_sha256": [r["result_sha256"] for r in records],
            "reference_ohm": self._job["reference_ohm"],
            "sweep": self._job["sweep"],
            "load": self._load,
            "metric": self._metric,
            "units": self._units,
            "scenarios": rows,
            "reasons": reasons,
            "metrics": metrics,
        }
        return body | {"result_sha256": digest(body)}

    def evaluate(self, value):
        with backend(self._core):
            return self._evaluate(value)

    def _evaluate(self, value):
        identifier = None
        try:
            if isinstance(value, bytes):
                if len(value) > MAX_LINE:
                    return _invalid(None, "line_too_long")
                value = value.decode("utf8")
            if isinstance(value, str):
                if len(value.encode("utf8")) > MAX_LINE:
                    return _invalid(None, "line_too_long")
                value = decode(value)
            if isinstance(value, dict) and "id" in value:
                name = ID.validate_python(value["id"], strict=True)
                name.encode("utf8")
                identifier = name
            request = REQUEST.validate_python(value)
        except (ValueError, TypeError, RecursionError, OverflowError):
            return _invalid(identifier, "invalid_request")
        try:
            candidate = self._candidate(request)
        except (ValueError, TypeError, OSError, RuntimeError, OverflowError):
            return _invalid(identifier, "invalid_geometry")
        try:
            result = self._assess(candidate)
            status = "ok" if result["metrics"] is not None else "abstain"
            response = {"id": request.id, "status": status, "result": result, "error": None}
            # Detach session configuration from every mutable response.
            return RESPONSE.validate_python(response).model_dump()
        except (ArithmeticError, ValueError, TypeError, RuntimeError, OSError, KeyError, IndexError):
            return _invalid(identifier, "processing_error")


def run(source, output, study):
    """Read bounded UTF-8 rows and immediately flush each response."""
    counts = {"ok": 0, "abstain": 0, "invalid": 0}
    while line := source.readline(MAX_LINE + 1):
        if len(line) > MAX_LINE:
            while line and not line.endswith(b"\n"):
                line = source.readline(MAX_LINE + 1)
            row = _invalid(None, "line_too_long")
        else:
            row = study.evaluate(line)
        output.write(
            json.dumps(row, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode("utf8")
            + b"\n"
        )
        output.flush()
        counts[row["status"]] += 1
    return {**counts, "total": sum(counts.values())}
