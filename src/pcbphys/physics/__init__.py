"""Batch dispatch for explicitly scoped PCB physics tasks."""

from __future__ import annotations

from functools import lru_cache
from importlib import import_module
from pathlib import Path, PureWindowsPath

from pydantic import Field

from ..contract import decode, digest
from ..schema import Name, Spec

FAMILIES = ("board", "planes", "thermal", "bounce", "emi", "devices", "calibration")
FORMATS = {f"pcbphys.{name}/1": name for name in FAMILIES}
MAX_BYTES = 8 * 1024 * 1024


class Request(Spec):
    id: Name
    task: Name | dict = Field(description="An inline task or a file under the host-selected root")
    summary: bool = True


@lru_cache(maxsize=1)
def code_hash():
    from .common import sources

    return sources(*FAMILIES, "jlceda", "si", "pdn", "eye", "s4p", "review", "loops")


def _inside(root, base, name, suffixes):
    if (
        not isinstance(name, str)
        or not name
        or PureWindowsPath(name).anchor
        or ":" in name
        or "\x00" in name
        or Path(name).is_absolute()
    ):
        raise ValueError("Choose a relative task or board inside the host root")
    path = (base / name).resolve()
    if not path.is_relative_to(root) or path.suffix.lower() not in suffixes or not path.is_file():
        raise ValueError("Missing or disallowed file under the host root")
    return path


def _sheet_summary(item):
    mapping = item["mapping"]
    out = {k: mapping[k] for k in ("mesh_attempts", "mesh_budget") if k in mapping}
    if item["kind"] == "dc" and item["status"] == "ok":
        raw = item["result"]
        out["dc"] = {
            "ports": raw["ports"],
            "z_ohm": raw["z_ohm"],
            "mesh_change_ohm": raw["mesh_delta"]["z_ohm"],
            "terminals": mapping["terminals"],
        }
    return out


def _summary(kind, report):
    out = {
        k: report[k]
        for k in (
            "name",
            "verdict",
            "hardware_validation",
            "markers",
            "reason",
            "reasons",
            "detail",
            "scope",
        )
        if k in report
    }
    if quality := report.get("quality"):
        out["quality"] = {k: quality[k] for k in ("passed", "reasons") if k in quality}
    if kind == "board":
        out.update(
            board_sha256=report["board"]["board_sha256"],
            critical_nets=report["critical_nets"],
            **(
                {"geometry": report["discovery"]["geometry"]}
                if report["discovery"].get("geometry")
                else {}
            ),
            analyses={
                k: {
                    **{name: v[name] for name in ("status", "verdict", "reasons", "checks")},
                    **_sheet_summary(v),
                    **(
                        {"route": v["mapping"]["route_summary"]}
                        if "route_summary" in v["mapping"]
                        else {}
                    ),
                    **(
                        {"magnetic": v["mapping"]["magnetic_summary"]}
                        if "magnetic_summary" in v["mapping"]
                        else {}
                    ),
                    **(
                        {"magnetic_diagnostics": v["result"]["quality"]["worst"]}
                        if v["kind"] == "magnetic"
                        and v["status"] == "abstain"
                        and (v["result"] or {}).get("quality", {}).get("worst")
                        else {}
                    ),
                }
                for k, v in report["analyses"].items()
            },
        )
    elif kind == "thermal":
        out.update(peak=report.get("peak"), rth_k_per_w=report.get("rth_k_per_w"))
    elif kind == "planes":
        out.update(
            probes=[
                {k: p[k] for k in ("id", "verdict", "peak_hz", "peak_mohm") if k in p}
                for p in report.get("probes") or []
            ],
            sensitivity=report.get("sensitivity"),
        )
    elif kind == "bounce":
        out.update(reference=report["reference"], probes=report["probes"])
    elif kind == "emi":
        out.update(
            compliance=report["compliance"],
            aggregation=report["aggregation"],
            peaks=[{k: v for k, v in p.items() if k != "spectrum"} for p in report["peaks"]],
        )
    elif kind == "calibration":
        out.update(estimate=report["estimate"], holdout=report["holdout"], protocol=report["protocol"])
    elif kind == "devices":
        out.update(
            model=report["model"],
            variants=[
                {k: v for k, v in p.items() if not k.startswith("z_")} for p in report["variants"]
            ],
        )
    return out


def evaluate(request, *, root=".", route_session=None):
    """Each row is independent. The host alone controls the root and numerical backend."""
    req = Request.model_validate(request.model_dump() if isinstance(request, Request) else request)
    root = Path(root).resolve(strict=True)
    if not root.is_dir():
        raise ValueError("Select a directory as the host root")
    task, base = req.task, root
    if isinstance(task, str):
        source = _inside(root, base, task, {".json", ".thermal"})
        with source.open("rb") as stream:
            raw = stream.read(MAX_BYTES + 1)
        if len(raw) > MAX_BYTES:
            raise ValueError("Task exceeds 8 MiB")
        task, base = decode(raw), source.parent
    if (
        not isinstance(task, dict)
        or not isinstance(task.get("format"), str)
        or task["format"] not in FORMATS
    ):
        raise ValueError("Unsupported physics task format")
    kind = FORMATS[task["format"]]
    module = import_module(f"pcbphys.{kind}")
    if kind == "board":
        _inside(root, base, task.get("project"), {".kicad_pcb", ".epcb2", ".eprj3"})
    elif kind == "thermal":
        job = module.ThermalTask.model_validate(task)
        if job.electrical and job.electrical.job.kicad:
            _inside(root, base, job.electrical.job.kicad.path, {".kicad_pcb"})
    if route_session is not None and kind == "board":
        report = route_session.solve(task, base_dir=base)
    else:
        report = module.solve(task, base_dir=base)
    response = {
        "format": "pcbphys.physics.response/1",
        "id": req.id,
        "status": report["status"],
        "kind": kind,
        "task_sha256": digest(task),
        "report_sha256": report["result_sha256"],
        "physics_sha256": code_hash(),
        "backend": report.get("backend", report.get("provenance", {}).get("backend", "python")),
        "solver_sha256": module.code_hash(),
        "summary": req.summary,
        "result": _summary(kind, report) if req.summary else report,
    }
    response["result_sha256"] = digest(response)
    return response
