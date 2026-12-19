"""Variational power brackets for planar ideal and uniformly fed edges.

The potential approximation gives a lower bound. A continuous stream function
with prescribed total boundary currents supplies an admissible solenoidal current
and an upper bound. These are continuum inequalities in exact arithmetic, not
interval-arithmetic certificates for the floating point computation.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import pairwise

import numpy as np
from scipy.sparse.linalg import splu

from .schema import Job
from .system import Solution, _block


@dataclass
class _StreamMap:
    dof: np.ndarray
    fixed: np.ndarray
    values: np.ndarray


def _boundary_loops(tri: np.ndarray, n: int):
    # Triangles are counterclockwise. Directed exposed edges have material on
    # their left, including clockwise hole loops.
    ends = tri[:, [1, 2, 0]]
    code = np.minimum(tri, ends) * np.int64(n) + np.maximum(tri, ends)
    _, first, counts = np.unique(code, return_index=True, return_counts=True)
    idx = first[counts == 1]
    a, b = tri.ravel()[idx], ends.ravel()[idx]
    successor = dict(zip(a.tolist(), b.tolist()))
    if len(successor) != len(a) or set(successor) != set(b.tolist()):
        raise ValueError("Nonmanifold boundary in stream-function check")
    while successor:
        head = next(iter(successor))
        loop = [head]
        while (nxt := successor.pop(loop[-1])) != head:
            loop.append(nxt)
        yield np.array(loop, dtype=np.intp)


def _stream_map(job: Job, sol: Solution) -> _StreamMap | None:
    d = sol.domain
    injection = {p.id: np.zeros(len(job.ports)) for p in job.contacts}
    for k, p in enumerate(job.ports):
        injection[p.positive][k] += 1
        injection[p.negative][k] -= 1
    # Use actual constrained edge pairs. Membership of both vertices alone
    # cannot distinguish an insulated gap along a nearly closed electrode.
    n = len(d.xy)
    electrode = {}
    for index, p in enumerate(job.contacts):
        segments = d.boundary_segments[p.id]
        keys = np.minimum(*segments.T) * np.int64(n) + np.maximum(*segments.T)
        electrode.update(dict.fromkeys(keys.tolist(), index))
    representative = np.arange(n)
    fixed_values = {}
    found = set()
    for nodes in _boundary_loops(d.triangles, n):
        nxt = np.roll(nodes, -1)
        keys = np.minimum(nodes, nxt) * np.int64(n) + np.maximum(nodes, nxt)
        which = np.array([electrode.get(k, -1) for k in keys.tolist()])
        if (which < 0).all():
            # Each insulating hole carries its own unknown constant.
            representative[nodes] = nodes[0]
            continue
        if (which >= 0).all():
            return None
        # Start at the beginning of an insulated arc, then process whole
        # electrodes including any that cross the original boundary seam.
        start = int(np.flatnonzero((which < 0) & (np.roll(which, 1) >= 0))[0])
        which = np.roll(which, -start)
        path = np.roll(nodes, -start)
        path = np.r_[path, path[0]]
        cuts = np.r_[0, np.flatnonzero(np.diff(which)) + 1, len(nodes)]
        stream = np.zeros(len(job.ports))
        for a, b in pairwise(cuts):
            group = path[a : b + 1]
            label = which[a]
            if label < 0:
                for node in group:
                    fixed_values[int(node)] = stream
                continue
            contact = job.contacts[label]
            if contact.id in found:
                return None
            found.add(contact.id)
            current = injection[contact.id]
            # At an ideal electrode the interior stream values are free.
            # Prescribed uniform normal current instead fixes the entire arc
            # to a linear function of arclength, with drop equal to I_in.
            if contact.mode == "uniform":
                lengths = np.linalg.norm(np.diff(d.xy[group], axis=0), axis=1)
                fractions = np.cumsum(lengths)[:-1] / lengths.sum()
                for node, fraction in zip(group[1:-1], fractions):
                    fixed_values[int(node)] = stream - fraction * current
            stream = stream - current
        if stream.any():
            # A single-valued stream cannot carry net current into a hole.
            return None
    if found != set(injection):
        return None
    _, dof = np.unique(representative, return_inverse=True)
    fixed = dof[np.array(list(fixed_values), dtype=int)]
    return _StreamMap(dof, fixed, np.array(list(fixed_values.values())))


def _upper(sol: Solution, mapping: _StreamMap) -> np.ndarray:
    if sol.native is not None:
        return sol.native.upper(sol, mapping)
    d = sol.domain
    ids = mapping.dof[d.triangles]
    n = int(mapping.dof.max() + 1)
    # The stream energy has the reciprocal coefficient of the potential energy.
    k = np.einsum("tij,tkj->tik", d.grad, d.grad)
    k *= (d.area / d.sheet_s)[:, None, None]
    matrix = _block(ids, k, n)
    del k
    free = np.ones(n, dtype=bool)
    free[mapping.fixed] = False
    psi = np.zeros((n, sol.z.shape[0]))
    psi[mapping.fixed] = mapping.values
    if free.any():
        rhs = -(matrix @ psi)[free]
        try:
            psi[free] = splu(matrix[free][:, free].tocsc()).solve(rhs)
        except RuntimeError as exc:
            raise ArithmeticError("Stream-function cross-check failed") from exc
    if not np.isfinite(psi).all():
        raise ArithmeticError("Invalid stream-function values")
    result = np.zeros_like(sol.z)
    step = 500_000 // len(sol.z)
    for start in range(0, len(ids), step):
        group = slice(start, start + step)
        local = psi[ids[group]]
        grad = np.einsum("tij,tip->tjp", d.grad[group], local - local[:, :1])
        weighted = grad * np.sqrt(d.area[group] / d.sheet_s[group])[:, None, None]
        flat = weighted.reshape(-1, len(sol.z))
        result += flat.T @ flat
    return result


def variational_bounds(job: Job, sol: Solution) -> dict:
    """Bracket current-driven power and the corresponding terminal Z entries."""
    if (
        sol.links
        or sol.stats["physical_components"] != 1
        or not all(c.mode in {"ideal", "uniform"} and c.edge_mm for c in job.contacts)
    ):
        return {"available": False, "reason": "requires_one_sheet_with_edge_electrodes"}
    mapping = _stream_map(job, sol)
    if mapping is None:
        return {"available": False, "reason": "requires_balanced_current_on_each_boundary_loop"}
    # This lower functional remains valid for arbitrary feasible potentials,
    # even before the discrete stationary point has been solved exactly.
    lower = sol.z + sol.z.T - sum(sol.layer_loss.values())
    upper = _upper(sol, mapping)
    diagonal = np.diag(sol.z)
    scale = np.sqrt(diagonal)
    gap = upper - lower
    lowest = float(np.linalg.eigvalsh(gap / np.outer(scale, scale))[0])
    if lowest < -1e-7:
        raise ArithmeticError("Current/potential variational bounds inconsistent")
    # Allow for tiny roundoff reversals. This margin is not verified rounding.
    pad = (1e-10 + max(0.0, -lowest)) * diagonal
    upper += np.diag(pad)
    lower -= np.diag(pad)
    half_gap = 0.5 * np.maximum(np.diag(upper - lower), 0.0)
    center = (upper + lower) / 2
    radius = np.outer(np.sqrt(half_gap), np.sqrt(half_gap))
    # For L <= Z <= U in Loewner order, each entry of Z-(L+U)/2
    # is bounded by sqrt((U-L)_ii (U-L)_jj)/2.
    limit = job.settings.absolute_tolerance_ohm + job.settings.relative_tolerance * diagonal
    return {
        "available": True,
        "method": "potential_stream_p1",
        "scope": "terminal_power_and_z_only",
        "lower_power_matrix_ohm": lower.tolist(),
        "upper_power_matrix_ohm": upper.tolist(),
        "z_entry_lower_ohm": (center - radius).tolist(),
        "z_entry_upper_ohm": (center + radius).tolist(),
        "diagonal_gap_ohm": (2 * half_gap).tolist(),
        "diagonal_gap_relative": (2 * half_gap / diagonal).tolist(),
        "roundoff_padding_ohm": pad.tolist(),
        "passed": bool(np.all(2 * half_gap <= limit)),
    }
