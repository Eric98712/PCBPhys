"""Complementary DC energy via hybridized RT0 on piecewise flat copper.

Each free CR degree of freedom is a face mean potential. Reconstruct a
piecewise affine vector field with exactly the prescribed cell divergence.
The continuum bound assumes feasible fluxes and exact arithmetic. Validate
the floating-point solves separately by balance and the hypercircle identity.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse.linalg import splu

from .discretize import Domain
from .geometry import Board
from .system import Link, _assemble, _block, _links


@dataclass
class _Faces:
    index: np.ndarray
    electrode: np.ndarray
    terminal: np.ndarray
    edge_contact: dict[str, np.ndarray]
    components: np.ndarray
    area: np.ndarray
    g: np.ndarray
    grad: np.ndarray
    p1: np.ndarray
    correction: np.ndarray


def _moment(points, g_area):
    """RT0 radial term per unit squared total cell source, in ohms."""
    centered = points - points[:, :1]
    centered -= centered.mean(axis=1, keepdims=True)
    return np.einsum("tij,tij->t", centered, centered) / (48 * g_area)


def _face_map(board: Board, d: Domain, comp: np.ndarray) -> _Faces:
    vertices = [d.triangles]
    voltage = [d.dof[d.triangles]]
    grads = [d.grad]
    areas = [d.area]
    sheet = [d.sheet_s]
    moments = [_moment(d.xy[d.triangles], d.sheet_s * d.area)]
    for wall in d.walls.values():
        vertices.append(wall.geometric_nodes[wall.mesh.triangles])
        voltage.append(wall.elements)
        grads.append(wall.grad)
        areas.append(wall.area)
        sheet.append(np.full(len(wall.area), wall.sheet_s))
        moments.append(np.zeros(len(wall.area)))
    vertices = np.vstack(vertices)
    n = int(vertices.max()) + 1

    def codes(a, b):
        return np.minimum(a, b) * np.int64(n) + np.maximum(a, b)

    # Local edge i is opposite node i. A through-hole with an inner tap
    # has three incident triangles at the junction, one per connected sheet.
    raw = codes(vertices[:, [1, 2, 0]], vertices[:, [2, 0, 1]])
    keys, inverse, counts = np.unique(raw.ravel(), return_inverse=True, return_counts=True)
    index = inverse.reshape(raw.shape)
    label = np.arange(len(keys)) + d.n
    electrode = np.zeros(len(vertices), dtype=bool)

    def lookup(segment):
        values = codes(*segment.T)
        ids = np.searchsorted(keys, values)
        if np.any(ids >= len(keys)) or not np.array_equal(keys[ids], values):
            raise ValueError("Unknown boundary segment in dual mesh")
        return ids

    def identify(ids, term):
        if np.any((label[ids] < d.n) & (label[ids] != term)):
            raise ValueError("Dual face belongs to two different electrodes")
        label[ids] = term

    if (counts > 3).any():
        raise ValueError("Too many sheets at a dual face")
    extra = []
    contact_edges = {}
    for contact in board.job.contacts:
        name = contact.id
        if contact.mode == "interface":
            extra.append(d.taps[name][0][0])
        if contact.edge_mm:
            ids = lookup(d.boundary_segments[name])
            contact_edges[name] = ids
            if contact.mode == "ideal":
                identify(ids, d.taps[name][0][0])
        elif contact.mode == "ideal":
            group = d.regions[name]
            electrode[group] = True
            identify(index[group], d.taps[name][0][0])
    for via in board.job.vias:
        for layer in board.spans[via.id]:
            key = (via.id, layer)
            faces = lookup(d.rim_segments[key])
            if via.model == "axial":
                identify(faces, d.rims[key])
            else:
                expected = 2 if layer in via.layers else 3
                if not np.all(counts[faces] == expected):
                    raise ValueError("Nonconforming shell in dual mesh")
    terminals = np.full(d.n, -1, dtype=np.intp)
    labels = np.unique(np.concatenate([label, np.array(extra, dtype=np.intp)]))
    physical = labels[labels < d.n]
    terminals[physical] = np.arange(len(physical))
    mapped = np.searchsorted(labels, label)
    tri = mapped[index]
    p1 = np.vstack(voltage)
    components = np.full(len(labels), -1, dtype=np.intp)
    components[tri] = comp[p1]
    components[terminals[physical]] = comp[physical]
    if (components < 0).any() or not np.array_equal(components[tri], comp[p1]):
        raise ValueError("Dual face map changed physical components")
    corr = np.concatenate(moments)
    corr[electrode] = 0
    return _Faces(
        tri,
        electrode,
        terminals,
        {k: mapped[v] for k, v in contact_edges.items()},
        components,
        np.concatenate(areas),
        np.concatenate(sheet),
        np.vstack(grads),
        p1,
        corr,
    )


def _source(board, d, f, drives):
    m = len(drives)
    rhs = np.zeros((d.n, m))
    external = np.zeros((len(f.components), m))
    given = np.zeros((len(f.index), m))
    modes = {p.id: p.mode for p in board.job.contacts}
    for col, coefficients in enumerate(drives):
        for label, current in coefficients.items():
            if not current:
                continue
            nodes, weights = d.taps[label]
            rhs[nodes, col] += current * weights
            if modes.get(label) in {"ideal", "interface"}:
                terminal = f.terminal[nodes[0]]
                if terminal < 0 or len(nodes) != 1:
                    raise ValueError("Missing terminal in dual load")
                external[terminal, col] += current
            elif label in f.edge_contact:
                pairs = d.boundary_segments[label]
                lengths = np.linalg.norm(d.xy[pairs[:, 1]] - d.xy[pairs[:, 0]], axis=1)
                np.add.at(external[:, col], f.edge_contact[label], current * lengths / lengths.sum())
            else:
                group = d.regions[label]
                given[group, col] += current * d.area[group] / d.area[group].sum()
    return rhs, external, given


def _solve(matrix, rhs, comp):
    _, anchors = np.unique(comp, return_index=True)
    free = np.ones(len(comp), dtype=bool)
    free[anchors] = False
    result = np.zeros_like(rhs)
    if free.any():
        try:
            lu = splu(matrix[free][:, free].tocsc())
            result[free] = lu.solve(rhs[free])
        except RuntimeError as exc:
            raise ArithmeticError(f"Cannot solve complementary energy system: {exc}") from exc
    if not np.isfinite(result).all():
        raise ArithmeticError("Non-finite energy solution")
    return result


def _gram(value):
    data = value.reshape(-1, value.shape[-1])
    return data.T @ data


def _graph_terms(d: Domain, faces: _Faces, links: list[Link]):
    for link in links:
        if link.wall is not None:
            continue
        a, b = faces.terminal[[link.a, link.b]]
        if a < 0 or b < 0 or a == b:
            raise ValueError("Unresolved lumped branch in dual mesh")
        yield link, int(a), int(b)


def _interfaces(board, d, f):
    for c in board.job.contacts:
        if c.mode != "interface":
            continue
        group = d.regions[c.id]
        if f.electrode[group].any():
            raise ValueError("An interface overlaps an ideal contact")
        terminal = d.taps[c.id][0][0]
        r = f.terminal[terminal]
        if r < 0:
            raise ValueError("Interface not found in dual mesh")
        ids = np.column_stack([f.index[group], np.full(len(group), r, dtype=np.intp)])
        yield group, terminal, r, ids, c.contact_ohm_mm2 / f.area[group]


_V = np.array([-1 / 3, -1 / 3, -1 / 3, 1.0])


def _upper_system(board, d, faces, links, external, given):
    f = faces
    n = len(f.components)
    stiffness = np.einsum("tij,tkj->tik", f.grad, f.grad)
    stiffness *= (4 * f.area * f.g)[:, None, None]
    g = _block(f.index, stiffness, n)
    del stiffness
    rhs = external.copy()
    for nodes in f.index.T:
        np.add.at(rhs, nodes, given / 3)
    endpoints = []
    resistances = []
    for link, a, b in _graph_terms(d, f, links):
        endpoints.append((a, b))
        resistances.append(link.ohm)
    if endpoints:
        g += _block(
            np.array(endpoints),
            np.array([[1, -1], [-1, 1]])[None] / np.array(resistances)[:, None, None],
            n,
        )
    for group, _, _, ids, resistance in _interfaces(board, d, f):
        k = f.correction[group]
        conductance = 1 / (resistance + k)
        g += _block(ids, conductance[:, None, None] * np.outer(_V, _V), n)
        forcing = (conductance * k)[:, None] * given[group]
        for nodes, v in zip(ids.T, _V):
            np.add.at(rhs, nodes, forcing * v)
    g.setdiag(0)
    g.eliminate_zeros()
    g.setdiag(-np.asarray(g.sum(axis=1)).ravel())
    return g, rhs


def _values(x, ids):
    v = x[ids]
    return v - v[:, :1]


def _energies(board, d, f, links, x, y, external, given):
    # Integrate primal, flux and error energies independently. The squared
    # difference is positive semidefinite even when scalar energies are close.
    m = x.shape[1]
    primal = np.zeros((m, m))
    upper = np.zeros_like(primal)
    hypercircle = np.zeros_like(primal)
    balance = external.copy()
    total = given.copy()
    for link, a, b in _graph_terms(d, f, links):
        dp = x[link.a] - x[link.b]
        dd = y[a] - y[b]
        primal += np.outer(dp, dp) / link.ohm
        upper += np.outer(dd, dd) / link.ohm
        hypercircle += np.outer(dp - dd, dp - dd) / link.ohm
        balance[a] -= dd / link.ohm
        balance[b] += dd / link.ohm
    for group, terminal, r, ids, resistance in _interfaces(board, d, f):
        k = f.correction[group]
        dv = (y[r] - y[ids[:, :3]]).mean(axis=1)
        injection = (dv - k[:, None] * given[group]) / (resistance + k)[:, None]
        total[group] += injection
        balance[r] -= injection.sum(axis=0)
        upper += _gram(injection * np.sqrt(resistance[:, None]))
        scale = np.sqrt(12 * resistance)[:, None, None]
        p = (x[terminal] - x[f.p1[group]]) / scale
        residual = p - (injection * resistance[:, None])[:, None, :] / scale
        primal += _gram(p) + _gram(p.sum(axis=1))
        hypercircle += _gram(residual) + _gram(residual.sum(axis=1))
    step = max(256, 200_000 // m)
    for offset in range(0, len(total), step):
        sl = slice(offset, offset + step)
        grad = f.grad[sl]
        p = np.einsum("tij,tik->tjk", grad, _values(x, f.p1[sl]))
        q = np.einsum("tij,tik->tjk", grad, _values(y, f.index[sl])) * (-2)
        ga = f.area[sl] * f.g[sl]
        # Outward integrated current on each face, before combining adjoining
        # sheets. Ideals collect one net current for all their tied faces.
        out = np.einsum("tij,tjk->tik", grad, q) * (2 * ga)[:, None, None] + total[sl, None, :] / 3
        np.add.at(balance, f.index[sl].ravel(), out.reshape(-1, m))
        scale = np.sqrt(ga)[:, None, None]
        radial = _gram(total[sl] * np.sqrt(f.correction[sl])[:, None])
        primal += _gram(p * scale)
        upper += _gram(q * scale) + radial
        hypercircle += _gram((p - q) * scale) + radial
    return primal, upper, hypercircle, float(np.abs(balance).max())


def brackets(board: Board, d: Domain, drives: list[dict[str, float]]):
    ntri = len(d.area) + sum(len(w.area) for w in d.walls.values())
    if ntri > 650_000 or ntri * len(drives) > 5_000_000 or len(drives) > 256:
        raise ValueError("Dual solve budget exceeded. Select fewer observations or a smaller mesh")
    links = _links(board, d)
    primary, _, comp = _assemble(board, d, links)
    f = _face_map(board, d, comp)
    rhs, external, given = _source(board, d, f, drives)
    x = _solve(primary, rhs, comp)
    residual = float(np.abs(primary @ x - rhs).max())
    del primary
    matrix, b = _upper_system(board, d, f, links, external, given)
    y = _solve(matrix, b, f.components)
    del matrix, b
    q, upper, gap, flux_error = _energies(board, d, f, links, x, y, external, given)
    z = rhs.T @ x
    lower = z + z.T - q
    lower = (lower + lower.T) / 2
    upper = (upper + upper.T) / 2
    gap = (gap + gap.T) / 2
    scale = max(float(np.diag(upper).max()), float(np.diag(lower).max()))
    if scale <= 0 or not np.isfinite(scale):
        raise ArithmeticError("Undefined complementary energy scale")
    diag = np.maximum.reduce(
        [np.abs(np.diag(upper)), np.abs(np.diag(lower)), np.full(len(z), scale * 1e-10)]
    )
    unit = np.sqrt(np.outer(diag, diag))
    identity = float(np.max(np.abs((upper - lower - gap) / unit)))
    if (
        not all(np.isfinite(v) for v in (identity, flux_error, residual))
        or max(identity, flux_error, residual) > 1e-7
    ):
        raise ArithmeticError(
            f"Energy verification failed: identity={identity:g}, flux={flux_error:g}, "
            f"potential={residual:g}"
        )
    # Use a conservative spectral allowance for the observed identity defect.
    # This is a floating-point diagnostic, not validated interval arithmetic.
    defect = float(np.linalg.norm((upper - lower - gap) / unit, ord=2))
    # A PSD loss Gram preserves exact zero/linearly dependent drive
    # combinations in the lower functional. The upper diagonal covers the
    # observed gap residual, including any error in the null space.
    padding = (1e-10 + defect) * diag
    lower -= 1e-10 * q
    upper += np.diag(padding)
    support = []
    for coefficients in drives:
        # A nonzero distributed virtual load can annihilate the entire P1
        # space. Determine its island before any cancellation in the RHS.
        found = {int(i) for name in coefficients for i in np.unique(comp[d.taps[name][0]])}
        if len(found) != 1:
            raise ArithmeticError("An augmented drive crosses physical islands")
        support.append(found.pop())
    return (
        lower,
        upper,
        {
            "p1_unknowns_including_gauges": d.n,
            "face_unknowns_including_gauges": len(y),
            "triangles_including_walls": ntri,
            "max_primal_residual_a": residual,
            "max_integrated_flux_residual_a": flux_error,
            "hypercircle_mismatch_normalized": identity,
            "upper_roundoff_padding_ohm": padding.tolist(),
            "lower_roundoff_fraction_of_p1_loss": 1e-10,
            "column_component": support,
            "direct_gap_diagonal_ohm": np.diag(gap).tolist(),
        },
    )
