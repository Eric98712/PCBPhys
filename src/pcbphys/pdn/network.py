"""Passive termination and public matrix API for rectangular PDNs."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from .cavity import Expansion, Unsupported, prepare, sheet, terminations
from .schema import PdnTask


@dataclass(frozen=True)
class Response:
    frequency_hz: np.ndarray
    z_ohm: np.ndarray
    truncation_ohm: np.ndarray
    residual: float
    reciprocity_error_ohm: float
    minimum_resistance_ohm: float
    tolerance_ohm: float
    pointwise_checks_passed: bool

    @property
    def accepted(self):
        return self.residual <= 1e-9 and self.pointwise_checks_passed


def _terminate(spread, shunt, common):
    """Augment by the spatially constant voltage instead of subtracting huge Z00 terms."""
    count, n = shunt.shape
    lhs = np.empty((count, n + 1, n + 1), complex)
    lhs[:, :-1, :-1] = np.eye(n) + spread * shunt[:, None, :]
    lhs[:, :-1, -1] = -1
    lhs[:, -1, :-1] = shunt
    lhs[:, -1, -1] = common
    rhs = np.ones((count, n + 1, n), complex)
    rhs[:, :-1, :] = spread
    solution = np.linalg.solve(lhs, rhs)
    scale = np.abs(lhs) @ np.abs(solution) + np.abs(rhs)
    residual = np.max(np.abs(lhs @ solution - rhs) / np.maximum(scale, 1e-30))
    return solution[:, :-1, :], float(residual)


def _bounds(loaded, shunt, u):
    # If E is the unloaded spatial error, D the loaded error and
    # R = I-Z_loaded*Y, D = R E (R^T - Y D). Use |E| <= u u^T.
    n = shunt.shape[1]
    r = np.eye(n) - loaded * shunt[:, None, :]
    v = np.einsum("fij,fj->fi", np.abs(r), u)
    denominator = 1 - np.sum(v * np.abs(shunt) * u, axis=1)
    result = v[:, :, None] * v[:, None, :]
    np.divide(result, denominator[:, None, None], out=result, where=denominator[:, None, None] > 0)
    result[denominator <= 0] = np.inf
    return result


def evaluate(
    job: PdnTask, expansion: Expansion, f: np.ndarray, solver: Callable = _terminate
) -> Response:
    """Evaluate a validated frequency block. Z[frequency, observation, drive] in ohms."""
    z, y = sheet(job.plane, f)
    shunt = terminations(job, f)
    try:
        if hasattr(solver, "block"):
            loaded, error, residual = solver.block(expansion, z, y, shunt)
        else:
            spread, u = expansion.spread(z, y)
            loaded, residual = solver(spread, shunt, y * expansion.area)
            error = _bounds(loaded, shunt, u)
        if not np.all(np.isfinite(loaded)) or not np.isfinite(residual):
            raise ArithmeticError("Non-finite network solution")
        if np.isnan(error).any() or np.min(error) < 0:
            raise ArithmeticError("Invalid spatial truncation estimate")
        reverse = loaded.transpose(0, 2, 1)
        symmetry = np.max(np.abs(loaded - reverse), axis=(1, 2))
        minimum = np.linalg.eigvalsh(0.5 * (loaded + reverse.conj()))[:, 0]
        tolerance = 1e-11 + 1e-9 * np.max(np.abs(loaded), axis=(1, 2))
    except (np.linalg.LinAlgError, ArithmeticError) as exc:
        raise Unsupported(
            "network_failure", "Ill-conditioned termination or resonant singularity"
        ) from exc
    return Response(
        f,
        loaded,
        error,
        residual,
        float(symmetry.max()),
        float(minimum.min()),
        float(tolerance.max()),
        bool(np.all((symmetry <= tolerance) & (minimum >= -tolerance))),
    )


def impedance(task: PdnTask | dict, frequency_hz, *, solver: Callable = _terminate) -> Response:
    """Return the full complex port matrix on a user-supplied in-band frequency grid."""
    from ..core import current

    if solver is _terminate and (core := current()) is not None:
        solver = core.pdn
    job = task if isinstance(task, PdnTask) else PdnTask.model_validate(task)
    f = np.asarray(frequency_hz)
    if (
        f.ndim != 1
        or not 1 <= len(f) <= 4096
        or f.dtype.kind not in "iuf"
        or not np.all(np.isfinite(f))
        or f.min() < job.sweep.start_hz
        or f.max() > job.sweep.stop_hz
    ):
        raise ValueError("Supply 1–4096 finite frequencies within the declared sweep")
    return evaluate(job, prepare(job), f.astype(float), solver)
