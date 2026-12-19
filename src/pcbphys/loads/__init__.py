"""Fast repeated load hypotheses on accepted two-line geometries."""

from __future__ import annotations

from copy import deepcopy
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..contract import digest
from ..core import current
from ..coupling import solve
from ..coupling.export import accepted_arrays
from ..coupling.field import field
from ..coupling.network import modes, scattering
from ..coupling.schema import Pair, Separate
from ..coupling.solve import _load_snapshot
from ..feedback import _conditions, _issues, _snapshot, _task
from ..feedback import code_hash as feedback_hash
from ..si.schema import Stackup
from .dominance import compare_disk
from .network import parallel_rc, passive_disk, reduce_ports
from .paired import compare_range
from .schema import CapRange, LoadCase

__all__ = ["LoadCase", "LoadStudy", "code_hash"]


def code_hash():
    core = current()
    return _source_hash() if core is None else core.snapshot("loads", _source_hash)


def _source_hash():
    h = sha256(feedback_hash().encode())
    core = current()
    if core is not None:
        h.update(core.identity.encode())
    for file in sorted(Path(__file__).parent.glob("*.py")):
        h.update(file.name.encode())
        h.update(file.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def _case(raw):
    return LoadCase.model_validate(raw.model_dump() if isinstance(raw, LoadCase) else raw)


def _prepare(job, report):
    """Rebuild the accepted network and its two checks on the interleaved grid."""
    f, s = accepted_arrays(report)
    stack = Stackup.model_validate(report["resolved_stackup"])
    pieces = []
    for item in report["sections"]:
        spec = item["geometry"]
        cls = Pair if spec["kind"] == "pair" else Separate
        pieces.append(cls.model_validate(spec))
    grid = np.empty(2 * len(f) - 1)
    grid[::2] = f
    grid[1::2] = (f[:-1] + f[1:]) / 2
    n, extent = job.settings.resolution, job.settings.extent_h
    maximum = max(stack.max_er, job.coating.er if job.coating else 1.0)
    matrices = []
    for grade, span, lane in (
        (n, extent, "load"),
        (n // 2, extent, "load_mesh"),
        (n, extent / 2, "load_extent"),
    ):
        chain = [
            modes(piece, field(stack, piece, grade, span, job.coating), job.reference_ohm, maximum)
            for piece in pieces
        ]
        matrices.append(scattering(chain, grid, lane=lane))
    if not np.allclose(matrices[0][::2], s, rtol=0.0, atol=1e-12):
        raise ArithmeticError("Stored network and recomputed sample grid disagree")
    spectra = np.stack(matrices)
    grid.flags.writeable = spectra.flags.writeable = False
    return grid, spectra


def _result(body, reasons, metrics, diagnostics):
    good = not reasons
    data = {
        **body,
        "status": "ok" if good else "abstain",
        "hardware_validation": "not_established",
        "quality": {"passed": good, "reasons": list(dict.fromkeys(reasons)), "diagnostics": diagnostics},
        "metrics": metrics if good else None,
    }
    return {**data, "result_sha256": digest(data)}


class LoadStudy:
    """Freeze a solved geometry. Change loads without another field or line solve.

    Use one instance per revision. Port 1 is driven by a 1 V open-circuit source.
    The returned gain is a sampled sinusoidal voltage ratio, not a time-domain peak.
    """

    def __init__(self, task, *, base_dir="."):
        job = _task(task)
        if job.sweep is None:
            raise ValueError("Loads require explicit four-port reference and sweep")
        # A frozen network and its load solver have one backend for the
        # entire session, including later requests on a different thread.
        core = current()
        self._kernel = None if core is None else core.loads
        if core is None:
            report = solve(job, base_dir=base_dir)
            snapshot = None
        else:
            report, snapshot = _load_snapshot(job, base_dir)
        self._engine = code_hash()
        self._fixed = _conditions(job)
        self._meta = _snapshot(report, "fext")
        self._design = {k: v for k, v in self._meta.items() if k != "readout"}
        self._reference = job.reference_ohm
        self._cache = None
        self._error = None
        if report["status"] == "ok":
            try:
                self._f, self._s = _prepare(job, report) if snapshot is None else snapshot
            except (ArithmeticError, np.linalg.LinAlgError) as exc:
                self._error = str(exc)

    def _network(self, case):
        key = (
            case.source_ohm,
            case.receiver,
            case.other_victim.r_ohm,
            case.other_victim.c_pf,
            case.far1.r_ohm,
            case.far1.c_pf,
        )
        cached = self._cache
        if cached and cached[0] == key:
            return cached[1]
        reduce = reduce_ports if self._kernel is None else self._kernel.reduce_ports
        net = reduce(self._f, self._s, self._reference, case)
        self._cache = (key, net)
        return net

    def _assess(self, case):
        m = self._meta
        body = {
            "format": "pcbphys.loads.result/1",
            **({"backend": self._kernel.identity} if self._kernel is not None else {}),
            "code_sha256": self._engine,
            "design": deepcopy(self._design),
            "conditions": case.model_dump(),
            "reference_ohm": self._reference,
            "sweep": deepcopy(self._fixed["sweep"]),
            "scope": "Sampled |Vreceiver/Vopen|, sinusoidal small signal. Linear lossless board with stated shunts. One uncertain termination at a time. No continuous-frequency bound, device dynamics or hardware accuracy claim.",
        }
        metrics, curve, checks = None, None, {}
        reasons = []
        if m["status"] != "ok":
            reasons = ["board_abstained", *m["reasons"]]
        elif self._error:
            reasons = ["network_reconstruction_failed"]
            checks = {"detail": self._error}
        else:
            try:
                with np.errstate(divide="raise", invalid="raise", over="raise", under="ignore"):
                    net = self._network(case)
                    if self._kernel is None:
                        fun = parallel_rc if isinstance(case.unknown, CapRange) else passive_disk
                    else:
                        fun = (
                            self._kernel.parallel_rc
                            if isinstance(case.unknown, CapRange)
                            else self._kernel.passive_disk
                        )
                    metrics, checks, curve = fun(net, case.unknown)
                    if checks["sensitivity_v_per_v"] > case.max_change_v_per_v:
                        reasons = ["load_numerical_sensitivity"]
                    elif metrics["worst"]["peak_v_per_v"] <= max(1e-12, checks["sensitivity_v_per_v"]):
                        reasons = ["loaded_signal_unresolved"]
            except (ArithmeticError, np.linalg.LinAlgError) as exc:
                reasons = ["load_numerical_failure"]
                checks = {"detail": str(exc)}
        return _result(body, reasons, metrics, checks), curve if not reasons else None

    def evaluate(self, conditions):
        """Maximize over the stated load set at the requested discrete frequencies."""
        return self._assess(_case(conditions))[0]

    def compare(self, candidate, conditions, *, budget=255):
        """Compare one shared receiver on both boards. Disk results are pointwise."""
        case = _case(conditions)
        if not isinstance(candidate, LoadStudy):
            raise TypeError("Provide the candidate as a LoadStudy")
        rc = isinstance(case.unknown, CapRange)
        if type(budget) is not int or not 1 <= budget <= 4095:
            raise ValueError("Expected a budget of 1 to 4095 interval checks")
        reasons = [k + "_mismatch" for k in self._fixed if self._fixed[k] != candidate._fixed[k]]
        reasons += _issues(self._meta, candidate._meta, False)
        if self._engine != candidate._engine:
            reasons.append("load_code_mismatch")
        a, b = None, None
        if not reasons:
            a, left = self._assess(case)
            b, right = candidate._assess(case)
            for name, out in (("baseline", a), ("candidate", b)):
                if out["status"] != "ok":
                    reasons.append(name + "_load_abstained")
        body = {
            "format": "pcbphys.loads.comparison/1",
            **({"backend": self._kernel.identity} if self._kernel is not None else {}),
            "code_sha256": self._engine,
            "baseline": a,
            "candidate": b,
            "fixed_conditions": deepcopy(self._fixed),
            "candidate_conditions": deepcopy(candidate._fixed),
            "baseline_design": deepcopy(self._design),
            "candidate_design": deepcopy(candidate._design),
            "conditions": case.model_dump(),
            "scope": "Candidate minus baseline sampled peak |Vreceiver/Vopen|, same C on both boards. Per-design worst loads may differ. Direction requires separation over the complete common interval including numerical checks. No bound between frequency samples or across unstated physical parameters.",
        }
        if not rc:
            body["scope"] = (
                "Same receiver reflection at each sampled frequency on both boards. "
                "Pointwise magnitude dominance including frequency midpoints and coefficient perturbations. "
                "The factor multiplies the larger voltage magnitude. DC, a short or zero response may tie. "
                "No continuous-frequency, time-domain or hardware claim."
            )
        metrics, checks = None, {}
        if not reasons:
            try:
                if rc:
                    compare = compare_range if self._kernel is None else self._kernel.compare_range
                    metrics, reasons, checks = compare(left, right, case.unknown, budget=budget)
                else:
                    compare = compare_disk if self._kernel is None else self._kernel.compare_disk
                    metrics, reasons, checks = compare(
                        self._network(case), candidate._network(case), case.unknown.max_reflection
                    )
            except ArithmeticError as exc:
                reasons = ["load_comparison_numerical_failure"]
                checks = {"detail": str(exc)}
        return _result(body, reasons, metrics, checks)
