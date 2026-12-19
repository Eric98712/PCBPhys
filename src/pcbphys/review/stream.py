"""Small, read-only JSONL contract for fast eye and PDN reviews."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Annotated, Self

from pydantic import Field, ValidationError, model_validator

from ..contract import decode, digest
from ..core import current
from ..eye import EyeTask
from ..jlceda import JlcTask
from ..pdn import PdnTask
from ..schema import Name, Spec
from . import code_hash

Task = Annotated[EyeTask | JlcTask | PdnTask, Field(discriminator="format")]


class Request(Spec):
    id: Name
    path: Name | None = None
    task: Task | None = None

    @model_validator(mode="after")
    def unique_source(self) -> Self:
        if (self.task is None) == (self.path is None):
            raise ValueError("Choose one of path or task")
        return self


def schema_for(kind="request"):
    if kind == "request":
        raw = Request.model_json_schema()
        raw["oneOf"] = [
            {"required": [field], "properties": {field: {"type": typ}, other: {"type": "null"}}}
            for field, typ, other in (("path", "string", "task"), ("task", "object", "path"))
        ]
        return raw
    if kind != "result":
        raise ValueError("Choose request or result")
    fields = {
        "format": {"const": "pcbphys.review/1"},
        "id": {"type": ["string", "null"]},
        "status": {"enum": ["ok", "abstain", "invalid"]},
        "verdict": {"enum": ["pass", "fail", "inconclusive", "not_evaluated"]},
        "family": {"enum": ["pdn", "eye", None]},
        "source": {"type": ["object", "null"]},
        "metrics": {"type": ["object", "null"]},
        "markers": {"type": "array", "items": {"type": "object"}},
        "quality": {"type": ["object", "null"]},
        "reasons": {"type": "array", "items": {"type": "string"}},
        "result_sha256": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
    }
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "title": "PCBPhys compact design review",
        "type": "object",
        "properties": fields,
        "required": list(fields),
        "additionalProperties": False,
        "if": {"properties": {"status": {"const": "ok"}}},
        "then": {"properties": {"metrics": {"type": "object"}, "id": {"type": "string"}}},
        "else": {"properties": {"metrics": {"type": "null"}, "verdict": {"const": "inconclusive"}}},
    }


def _short(report: dict):
    """Only a resolved numerical result can carry measurements for the caller."""
    fmt = report["format"]
    status = report["status"]
    verdict = report["verdict"]
    quality = report.get("quality", {})
    family = report.get("analysis") or ("pdn" if fmt == "pcbphys.pdn.result/1" else "eye")
    source = {
        "summary_sha256": report["result_sha256"],
        "review_code_sha256": code_hash(),
        "hardware_validation": "not_established",
    }
    if "board" in report:
        source.update(report["board"])
    metrics = None
    reasons = list(quality.get("reasons", []))
    if report.get("reason"):
        reasons.append(report["reason"])
    if fmt == "pcbphys.pdn.result/1":
        source.update(
            task_sha256=report["task_sha256"],
            code_sha256=report["code_sha256"],
            backend=report["backend"],
            scope=report["scope"],
        )
        if status == "ok":
            metrics = {"probes": report["probes"]}
    elif fmt == "pcbphys.eye.result/1":
        source.update(report["provenance"])
        geo = report["geometry"]
        source.update({k: geo[k] for k in ("type", "board_sha256", "y_axis") if k in geo})
        if status == "ok":
            metrics = {
                "height_v": report["metrics"]["height_v"],
                "width_ui": report["metrics"]["width_ui"],
                "width_ps": report["metrics"]["width_ps"],
                "sample_margin_v": report["metrics"]["sample_margin_v"],
                "checks": report["checks"],
                "mode": report["mode"],
                "observation": report["observation"],
            }
    if verdict == "inconclusive" and status == "ok":
        status, metrics = "abstain", None
        reasons.append("unresolved_threshold")
    return {
        "status": status,
        "family": family,
        "verdict": verdict,
        "metrics": metrics,
        "reasons": reasons,
        "source": source,
        "quality": quality,
        "markers": [
            {("kind" if key == "type" else key): value for key, value in m.items()}
            for m in report["markers"]
        ],
    }


class Reviewer:
    """The caller fixes a trusted project root and optional native libraries once."""

    def __init__(self, root: str | Path = ".", *, solver=None, eye_solver=None):
        self.root = Path(root).resolve(strict=True)
        if not self.root.is_dir():
            raise ValueError("Expected a project directory")
        self.solver = solver
        self.eye_solver = eye_solver
        self._core = current()

    def _file(self, base: Path, name: str, allowed: set[str]) -> Path:
        arg = Path(name)
        if arg.is_absolute() or arg.drive or arg.anchor or ":" in name:
            raise ValueError("Use a relative path under the review root")
        path = (base / name).resolve()
        if (
            not path.is_relative_to(self.root)
            or path.suffix.lower() not in allowed
            or not path.is_file()
        ):
            raise ValueError("Missing or unsupported file under the review root")
        return path

    def _execute(self, req: Request):
        task = req.task
        folder = self.root
        if req.path is not None:
            path = self._file(folder, req.path, {".eye", ".pdn", ".jlc"})
            folder = path.parent
            spec = {".eye": EyeTask, ".pdn": PdnTask, ".jlc": JlcTask}[path.suffix.lower()]
            task = spec.model_validate(decode(path.read_bytes()))
        if isinstance(task, EyeTask):
            from ..eye import solve

            if task.channel.kicad:
                self._file(folder, task.channel.kicad.path, {".kicad_pcb"})
            return solve(task, base_dir=folder, include_waveform=False, solver=self.eye_solver)
        if isinstance(task, JlcTask):
            from ..jlceda import solve

            self._file(folder, task.project, {".epcb2", ".eprj3"})
            backend = self.eye_solver if task.analysis.kind == "eye" else self.solver
            return solve(task, base_dir=folder, summary=True, solver=backend)
        from ..pdn import solve

        options = {} if self.solver is None else {"solver": self.solver}
        return solve(task, include_curves=False, **options)

    def review(self, request) -> dict:
        """Invalid requests are isolated. Never run a command provided inside a request."""
        if self._core is not None and current() is not self._core:
            with self._core.activate():
                return self._evaluate(request)
        return self._evaluate(request)

    def _evaluate(self, request):
        identity = None
        try:
            row = decode(request) if isinstance(request, (bytes, str)) else request
            if isinstance(row, dict) and isinstance(row.get("id"), str) and len(row["id"]) <= 256:
                row["id"].encode("utf-8")
                identity = row["id"]
            req = Request.model_validate(row)
            identity = req.id
            result = _short(self._execute(req))
        except (
            ValidationError,
            OSError,
            ValueError,
            RecursionError,
            ArithmeticError,
            RuntimeError,
            TypeError,
            LookupError,
        ) as exc:
            if isinstance(exc, ValidationError):
                e = exc.errors(include_url=False, include_input=False)[0]
                message = ".".join(map(str, e["loc"])) + " " + e["msg"]
            elif isinstance(exc, OSError):
                message = "Unable to read a required file"
            else:
                message = str(exc)
            result = {
                "status": "invalid",
                "family": None,
                "verdict": "inconclusive",
                "metrics": None,
                "reasons": [message[:500].encode("utf-8", "replace").decode("utf-8")],
                "source": None,
                "quality": None,
                "markers": [],
            }
        answer = {"format": "pcbphys.review/1", "id": identity, **result}
        answer["result_sha256"] = digest(answer)
        return answer


def run(src, out, reviewer):
    counts = dict.fromkeys(["total", "ok", "abstain", "invalid", "fail"], 0)
    for raw in src:
        reply = reviewer.review(raw)
        counts["total"] += 1
        counts[reply["status"]] += 1
        counts["fail"] += int(reply["verdict"] == "fail")
        text = json.dumps(reply, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
        out.write((text + "\n").encode("utf-8"))
        out.flush()
    return counts
