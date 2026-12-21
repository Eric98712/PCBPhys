"""Sparse Galerkin system for sheet conduction, plated barrels and contact interfaces."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from itertools import pairwise
from typing import TYPE_CHECKING

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from .core import current
from .discretize import Domain
from .geometry import Board
from .wall import Wall

if TYPE_CHECKING:
    from .dc_native import DcKernel

# Integral over a P1 element of [N1,N2,N3,-1]^T [N1,N2,N3,-1], divided by area.
_MASS = np.array([[2, 1, 1, -4], [1, 2, 1, -4], [1, 1, 2, -4], [-4, -4, -4, 12]], dtype=float) / 12


@dataclass
class Link:
    id: str
    kind: str
    a: int
    b: int
    ohm: float
    layers: list[str] | None = None
    wall: Wall | None = None
    wall_loss: np.ndarray | None = None


@dataclass
class Solution:
    domain: Domain
    links: list[Link]
    x: np.ndarray
    z: np.ndarray
    h: np.ndarray
    branch: np.ndarray
    kelvin: dict[str, np.ndarray]
    layer_loss: dict[str, np.ndarray]
    interface_loss: dict[str, np.ndarray]
    component: np.ndarray
    checks: dict
    stats: dict
    warnings: list[str]
    native: DcKernel | None = field(default=None, repr=False, compare=False)

    def fields(self, currents_a: np.ndarray) -> dict[str, np.ndarray]:
        """Return potentials (one arbitrary datum per island) and element fields."""
        if self.native is not None:
            return self.native.fields(self, currents_a)
        d = self.domain
        voltage = (self.x @ currents_a)[d.dof]
        local = voltage[d.triangles]
        grad_v = np.einsum("ti,tij->tj", local - local[:, :1], d.grad)
        # V/mm -> V/m -> A/m² -> A/mm².
        current = -grad_v * 1e-3 / d.rho[:, None]
        power = np.sum(grad_v**2, axis=1) * d.sheet_s * d.area
        result = {
            "xy_mm": d.xy,
            "triangles": d.triangles,
            "layer_index": d.tri_layers,
            "net": d.tri_nets,
            "potential_v": voltage,
            "component": self.component[d.dof],
            "j_a_per_mm2": current,
            "loss_w": power,
        }
        for index, link in enumerate(self.links):
            if link.wall is None:
                continue
            wall = link.wall
            v = (self.x @ currents_a)[wall.dof]
            local = v[wall.mesh.triangles]
            gradient = np.einsum("ti,tij->tj", local - local[:, :1], wall.grad)
            prefix = f"wall_{index}_"
            result[prefix + "sz_mm"] = wall.mesh.xy_mm
            result[prefix + "triangles"] = wall.mesh.triangles
            result[prefix + "potential_v"] = v
            result[prefix + "j_a_per_mm2"] = -gradient * 1e-3 / wall.rho
            result[prefix + "loss_w"] = np.sum(gradient**2, axis=1) * wall.area * wall.sheet_s
        return result


def _links(board: Board, d: Domain) -> list[Link]:
    job = board.job
    z = {layer.id: layer.z_mm for layer in job.layers}
    result = []
    for via in job.vias:
        rho = (via.material or job.material).rho(job.temperature_c)
        t_mm = via.plating_um / 1000
        area_mm2 = math.pi * t_mm * (via.drill_mm + t_mm)
        if via.slot_vector_mm is not None:
            area_mm2 += 2 * t_mm * math.hypot(*via.slot_vector_mm)
        span = board.spans[via.id]
        for a, b in pairwise(span):
            r = rho * abs(z[a] - z[b]) * 1000 / area_mm2
            result.append(
                Link(
                    via.id,
                    "via",
                    d.rims[via.id, a],
                    d.rims[via.id, b],
                    r,
                    [a, b],
                    d.walls.get((via.id, a, b)),
                )
            )
    for res in job.resistors:
        a = int(d.taps[res.positive][0][0])
        b = int(d.taps[res.negative][0][0])
        if a == b:
            raise ValueError(f"{res.id}: resistor endpoints shorted by ideal contacts")
        result.append(Link(res.id, "resistor", a, b, res.resistance_ohm))
    return result


def _block(nodes: np.ndarray, matrices: np.ndarray, n: int) -> sparse.csr_matrix:
    m = nodes.shape[1]
    row = np.repeat(nodes, m, axis=1).ravel()
    col = np.tile(nodes, (1, m)).ravel()
    return sparse.coo_matrix((matrices.ravel(), (row, col)), shape=(n, n)).tocsr()


def _assemble(board: Board, d: Domain, links: list[Link]):
    elem = d.dof[d.triangles]
    local_k = np.einsum("tik,tjk->tij", d.grad, d.grad)
    local_k *= (d.area * d.sheet_s)[:, None, None]
    g = _block(elem, local_k, d.n)
    # Preserve topology separately: a right triangle has a zero off-diagonal
    # coefficient across its hypotenuse. Numerical cancellation is not an open.
    rows, cols = [elem[:, 0], elem[:, 0]], [elem[:, 1], elem[:, 2]]
    for p in board.job.contacts:
        if p.mode == "interface":
            group = d.regions[p.id]
            terminal = int(d.taps[p.id][0][0])
            nodes = np.column_stack((elem[group], np.full(len(group), terminal)))
            mass = (d.area[group] / p.contact_ohm_mm2)[:, None, None] * _MASS
            g += _block(nodes, mass, d.n)
            rows.append(nodes[:, 0])
            cols.append(nodes[:, -1])
    if d.walls:
        wall_elements, wall_k = [], []
        for wall in d.walls.values():
            wall_elements.append(wall.elements)
            k = np.einsum("tik,tjk->tij", wall.grad, wall.grad)
            k *= (wall.sheet_s * wall.area)[:, None, None]
            wall_k.append(k)
        elements = np.vstack(wall_elements)
        g += _block(elements, np.vstack(wall_k), d.n)
        rows.extend([elements[:, 0], elements[:, 0]])
        cols.extend([elements[:, 1], elements[:, 2]])
    lumped = [link for link in links if link.wall is None]
    if lumped:
        ends = np.array([(link.a, link.b) for link in lumped])
        y = 1.0 / np.array([link.ohm for link in lumped])
        g += _block(ends, y[:, None, None] * np.array([[1, -1], [-1, 1]]), d.n)
        rows.append(ends[:, 0])
        cols.append(ends[:, 1])
    # Restore the zero row sums after coalescing tied-node contributions.
    g.setdiag(0)
    g.eliminate_zeros()
    g.setdiag(-np.asarray(g.sum(axis=1)).ravel())
    if not np.isfinite(g.data).all():
        raise ArithmeticError("Non-finite conductance. Check dimensions and materials")
    row, col = np.concatenate(rows), np.concatenate(cols)
    graph = sparse.csr_matrix((np.ones_like(row, dtype=bool), (row, col)), shape=g.shape)
    count, comp = connected_components(graph, directed=False)
    return g, count, comp


def _functionals(pairs, d: Domain, comp: np.ndarray, kind: str):
    rows, cols, data, components = [], [], [], []
    for k, pair in enumerate(pairs):
        labels = set()
        for name, sign in ((pair.positive, 1), (pair.negative, -1)):
            ids, w = d.taps[name]
            rows.extend(ids)
            cols.extend([k] * len(ids))
            data.extend(sign * w)
            labels.update(comp[ids])
        if len(labels) != 1:
            raise ValueError(f"{kind} {pair.id!r} spans disconnected physical islands")
        components.append(int(next(iter(labels))))
    op = sparse.csc_matrix((data, (rows, cols)), shape=(d.n, len(pairs)))
    op.eliminate_zeros()
    if kind == "port" and np.any(np.diff(op.indptr) == 0):
        raise ValueError("A drive port is shorted by terminal constraints")
    return op, components


def _loss_grams(board: Board, d: Domain, x: np.ndarray):
    # Integrate Joule loss from field gradients, independently of X^T G X.
    # Chunking bounds memory for large numbers of simultaneous excitations.
    sheets, contacts = {}, {}
    step = max(512, 500_000 // x.shape[1])
    elem = d.dof[d.triangles]
    for index, layer in enumerate(board.job.layers):
        ids = np.flatnonzero(d.tri_layers == index)
        gram = np.zeros((x.shape[1], x.shape[1]))
        for offset in range(0, len(ids), step):
            group = ids[offset : offset + step]
            v = x[elem[group]]
            grad = np.einsum("tij,tip->tjp", d.grad[group], v - v[:, :1])
            field = grad * np.sqrt(d.area[group] * d.sheet_s[group])[:, None, None]
            field = field.reshape(-1, x.shape[1])
            gram += field.T @ field
        sheets[layer.id] = gram
    for contact in board.job.contacts:
        if contact.mode != "interface":
            continue
        ids = d.regions[contact.id]
        terminal = d.taps[contact.id][0][0]
        gram = np.zeros((x.shape[1], x.shape[1]))
        for offset in range(0, len(ids), step):
            group = ids[offset : offset + step]
            dv = x[elem[group]] - x[terminal]
            gram += np.einsum(
                "tip,ij,tjq,t->pq",
                dv,
                _MASS[:3, :3],
                dv,
                d.area[group] / contact.contact_ohm_mm2,
                optimize=True,
            )
        contacts[contact.id] = gram
    return sheets, contacts


def _balance(g, x, rhs, stable=False):
    """Compute the terminal-inclusive residual, retaining small edge drops.

    In a long, low-resistance winding, G @ x subtracts terms much larger
    than the current. Use g_ij * (V_j - V_i) for difficult systems. The
    diagonal is exactly the negative off-diagonal sum in the weak model.
    """
    if stable:
        a = g.tocoo(copy=False)
        residual = np.empty_like(x)
        for k in range(x.shape[1]):
            dv = x[a.col, k] - x[a.row, k]
            residual[:, k] = np.bincount(a.row, a.data * dv, minlength=len(x))
    else:
        residual = g @ x
    residual[rhs.row, rhs.col] -= rhs.data
    return residual


def solve_system(board: Board, d: Domain, *, links: list[Link] | None = None) -> Solution:
    job = board.job
    warnings = []
    if links is None:
        links = _links(board, d)
    backend = current()
    if backend is not None:
        return backend.dc.solve(board, d, links)
    g, count, comp = _assemble(board, d, links)
    b, active = _functionals(job.ports, d, comp, "port")
    c, observed = _functionals(job.observations, d, comp, "observation")
    for o, label in zip(job.observations, observed):
        if label not in active:
            raise ValueError(f"{o.id}: floating observation on an undriven island")
    if count > len(set(active)):
        warnings.append(f"{count - len(set(active))} unexcited physical island(s) present")
    # Ground one node in each independent component. Potentials in idle
    # components are defined as zero and never compared across components.
    _, refs = np.unique(comp, return_index=True)
    free = np.isin(comp, active)
    free[refs] = False
    if d.n * len(job.ports) > 32_000_000:
        raise ValueError("Too many simultaneous voltage unknowns; reduce ports or mesh nodes")
    try:
        lu = splu(g[free][:, free].tocsc())
        x = np.zeros((d.n, len(job.ports)))
        x[free] = lu.solve(b[free].toarray())
        rhs = b.tocoo()
        residual = _balance(g, x, rhs)
        direct = float(np.max(np.abs(residual)))
        refinements = 0
        if direct > 1e-9:
            residual = _balance(g, x, rhs, stable=True)
            for _ in range(3):
                if np.max(np.abs(residual)) <= 1e-10:
                    break
                trial = x.copy()
                trial[free] -= lu.solve(residual[free])
                updated = _balance(g, trial, rhs, stable=True)
                if np.max(np.abs(updated)) >= np.max(np.abs(residual)):
                    break
                x, residual = trial, updated
                refinements += 1
    except RuntimeError as exc:
        raise ArithmeticError(f"Singular or ill-conditioned DC system: {exc}") from exc
    if not np.isfinite(x).all():
        raise ArithmeticError("Non-finite voltages")
    del lu
    z, h = b.T @ x, c.T @ x
    branch = np.empty((len(links), x.shape[1]))
    resistor_rows = {}
    for i, link in enumerate(links):
        if link.wall:
            branch[i] = link.wall.mean_drop(x) / link.ohm
            link.wall_loss = link.wall.losses(x)
        else:
            branch[i] = (x[link.a] - x[link.b]) / link.ohm
        if link.kind == "resistor":
            resistor_rows[link.id] = i
    kelvin = {}
    for k, o in enumerate(job.observations):
        if o.kelvin:
            row = resistor_rows[o.kelvin.resistor]
            if comp[links[row].a] != observed[k]:
                raise ValueError(f"{o.id}: Kelvin reference on a different island")
            r_ref = o.kelvin.reference_ohm or links[row].ohm
            kelvin[o.id] = h[k] - r_ref * branch[row]

    layer_loss, interface_loss = _loss_grams(board, d, x)
    gram = sum(layer_loss.values()) + sum(interface_loss.values())
    for row, link in zip(branch, links):
        gram += link.wall_loss if link.wall is not None else np.outer(row, row) * link.ohm
    scale = np.sqrt(np.maximum(np.diag(z), 1e-30))
    weights = np.outer(scale, scale)
    checks = {
        "initial_matrix_residual_a": direct,
        "iterative_refinements": refinements,
        "max_kcl_a_per_unit_a": float(np.max(np.abs(residual))),
        "max_power_mismatch_normalized": float(np.max(np.abs(gram - z) / weights)),
        "max_reciprocity_mismatch_normalized": float(np.max(np.abs(z - z.T) / weights)),
        "min_symmetric_eigenvalue_ohm": float(np.linalg.eigvalsh((z + z.T) / 2)[0]),
        "min_driving_resistance_ohm": float(np.min(np.diag(z))),
    }
    if not all(math.isfinite(v) for v in checks.values()):
        raise ArithmeticError("Non-finite consistency check")
    checks["passed"] = bool(
        checks["max_kcl_a_per_unit_a"] <= 1e-7
        and checks["max_power_mismatch_normalized"] <= 1e-7
        and checks["max_reciprocity_mismatch_normalized"] <= 1e-7
        and checks["min_symmetric_eigenvalue_ohm"] >= -1e-10 * np.max(np.diag(z))
        and checks["min_driving_resistance_ohm"] > 0
    )
    stats = {
        "mesh_nodes": len(d.xy),
        "triangles": len(d.area),
        "wall_triangles": sum(len(wall.area) for wall in d.walls.values()),
        "wall_internal_nodes": d.n - len(np.unique(d.dof)) - len(interface_loss),
        "unknowns": int(free.sum()),
        "physical_components": count,
        "driven_components": len(set(active)),
        "matrix_nnz": g.nnz,
        "copper_area_mm2": float(d.area.sum()),
        "unit_drives": x.shape[1],
    }
    return Solution(
        d, links, x, z, h, branch, kelvin, layer_loss, interface_loss, comp, checks, stats, warnings
    )
