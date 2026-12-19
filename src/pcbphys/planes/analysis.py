"""Read-only impedance and sensitivity assessment with explicit numerical refusals."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..contract import digest
from ..core import current
from ..pdn.analysis import _code_hash as pdn_hash
from ..pdn.analysis import _probe
from ..pdn.cavity import Unsupported, prepare
from ..pdn.network import _terminate, evaluate
from ..pdn.network import impedance as rectangular_impedance
from ..pdn.sweep import sweep
from .fem import PolygonSweep, reference_model
from .schema import PlanesTask, PolygonTask
from .sensitivity import reference_change, sensitivity


@lru_cache(maxsize=1)
def code_hash():
    root = Path(__file__).parent
    result = sha256(pdn_hash().encode())
    for path in [root.parent / "mesh.py", *sorted(root.glob("*.py"))]:
        result.update(path.name.encode())
        result.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return result.hexdigest()


def scan(job):
    core = current()
    if isinstance(job, PolygonTask):
        model = core.planes.model if core else reference_model
        return PolygonSweep(job, model).run(job)
    if core:
        return core.pdn.sweep(job)
    samples, quality, change = sweep(job, prepare(job), _terminate)
    return samples, quality, change, [None] * len(change)


def _validated(task):
    # Pydantic models remain mutable in user code. Validate any edits, including
    # branch values, before dispatching either implementation.
    return PlanesTask.model_validate(task.model_dump() if isinstance(task, PlanesTask) else task)


@dataclass(frozen=True)
class Impedance:
    frequency_hz: np.ndarray
    z_ohm: np.ndarray
    spatial_indicator_ohm: np.ndarray
    spatial_check: str
    residual: float
    reciprocity_error_ohm: float
    minimum_resistance_ohm: float
    backend: str


def impedance(task: PlanesTask | dict, frequency_hz) -> Impedance:
    """Nominal Z[frequency, observation, drive]. Unsupported numerical checks raise."""
    job = _validated(task).pdn
    core = current()
    if isinstance(job, PolygonTask):
        f = np.asarray(frequency_hz)
        if (
            f.ndim != 1
            or not 1 <= len(f) <= 4096
            or f.dtype.kind not in "iuf"
            or not np.isfinite(f).all()
            or f.min() < job.sweep.start_hz
            or f.max() > job.sweep.stop_hz
        ):
            raise ValueError("Supply 1–4096 finite frequencies within the declared sweep")
        solver = PolygonSweep(job, core.planes.model if core else reference_model, all_pairs=True)
        response = evaluate(job, solver, f.astype(float), solver)
        solver.refinement(job, np.abs(response.z_ohm).max(axis=0).ravel())
        check = "empirical_complex_difference"
    else:
        response = rectangular_impedance(job, frequency_hz)
        check = "rectangular_truncation_bound"
    if not response.accepted or not np.isfinite(response.truncation_ohm).all():
        raise Unsupported("unresolved_matrix", "Residual, passivity or spatial checks failed")
    return Impedance(
        response.frequency_hz,
        response.z_ohm,
        response.truncation_ohm,
        check,
        response.residual,
        response.reciprocity_error_ohm,
        response.minimum_resistance_ohm,
        core.identity if core else "numpy_scipy",
    )


def _rename_indicator(part):
    # The FEM refinement difference is empirical. Reserve "bound" for
    # the analytic rectangular model's proven truncation estimate.
    if part is not None:
        for key in list(part):
            if key.endswith("spatial_bound_mohm"):
                part[key.replace("spatial_bound", "spatial_indicator")] = part.pop(key)


def _assessment(request, numerical, polygon):
    job = request.pdn
    samples, quality, changes, decisions = numerical
    if not np.all(np.asarray(changes) <= job.settings.peak_rtol):
        raise Unsupported("peak_convergence", "Unresolved frequency refinement")
    probes, markers = [], []
    for i, (change, decision) in enumerate(zip(changes, decisions, strict=True)):
        probe, marker = _probe(job, samples, i, change, request.include_curves, decision)
        if polygon:
            _rename_indicator(probe)
            _rename_indicator(probe.get("curve"))
            _rename_indicator(marker)
        probes.append(probe)
        if marker:
            markers.append(marker)
    verdicts = {p["verdict"] for p in probes}
    if "fail" not in verdicts and verdicts != {"pass"}:
        raise Unsupported("unresolved_threshold", "A sampled value is too close to its target")
    output = {
        "status": "ok",
        "verdict": "fail" if "fail" in verdicts else "pass",
        "quality": quality,
        "probes": probes,
        "markers": markers,
    }
    if request.include_curves:
        output["frequency_hz"] = samples.f.tolist()
    return output


def solve(task: PlanesTask | dict, *, base_dir: str | Path = ".") -> dict:
    """Accept only embedded jobs. The common host base directory is never opened."""
    request = _validated(task)
    data = request.model_dump(mode="json")
    core = current()
    job = request.pdn
    polygon = isinstance(job, PolygonTask)
    report = {
        "format": "pcbphys.planes.result/1",
        "name": job.name,
        "status": "abstain",
        "verdict": "inconclusive",
        "model": "polygon_fem_block_krylov" if polygon else "rectangular_cavity",
        "scope": "sampled_passive_plane_pair",
        "hardware_validation": "not_established",
        "backend": core.identity if core else "numpy_scipy",
        "code_sha256": code_hash(),
        "task_sha256": digest(data),
        "task": data,
        "markers": [],
        "probes": [],
    }
    try:
        numerical = scan(job)
        output = _assessment(request, numerical, polygon)
        if request.sensitivity:
            change = core.planes.sensitivity if core else reference_change
            output["sensitivity"] = sensitivity(job, request.sensitivity, numerical, scan, change)
        report.update(output)
    except Unsupported as exc:
        report.update(reason=exc.reason, detail=str(exc))
    report["result_sha256"] = digest(report)
    return report
