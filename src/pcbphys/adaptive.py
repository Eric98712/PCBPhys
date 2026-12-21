"""Local DC refinement before, and independent of, the final nested-mesh checks.

The excitation-dependent meshes stay within one solve. No backend state or cached
triangulation is mutated. Sheets can have several nets, islands and contacts.
"""

from __future__ import annotations

import numpy as np

from .discretize import discretize
from .flux import _interior_edges, _normal_flux
from .mesh import LayerMesh, _Budget, _split_edges, nested_budget
from .schema import LINK_ABS_A_PER_A
from .system import solve_system


def _scores(sol, settings, previous):
    """Rank triangles by interior flux jump, taking the worst normalized port."""
    d = sol.domain
    n = len(d.xy)
    codes, first, second = _interior_edges(d.triangles, n)
    weights = np.zeros(len(d.triangles))
    power = np.diag(sol.z)
    if not np.all(np.isfinite(power) & (power > 0)):
        raise ValueError("Adaptive meshing requires positive driving-point resistance")
    step = min(100_000, 500_000 // len(power))
    for start in range(0, len(codes), step):
        group = slice(start, start + step)
        a, b = codes[group] // n, codes[group] % n
        keep = d.dof[a] != d.dof[b]
        i, j = first[group][keep], second[group][keep]
        if not len(i):
            continue
        normal = (d.xy[b[keep]] - d.xy[a[keep]])[:, ::-1]
        normal[:, 1] *= -1
        jump = _normal_flux(d, sol.x, i, normal) - _normal_flux(d, sol.x, j, normal)
        contribution = np.max(jump**2 / power, axis=1)
        np.add.at(weights, i, contribution)
        np.add.at(weights, j, contribution)
    if not np.isfinite(weights).all():
        raise ValueError("Nonfinite residual in adaptive meshing")
    # Low power paths still need stable branch currents. Track changes in the
    # pilot drives and give more weight to the region surrounding those rims.
    if d.rims and previous is not None:
        _prioritize_vias(sol, previous, weights, settings.relative_tolerance)
    return weights


def _prioritize_vias(sol, previous, weights, rtol):
    """Heuristic only. All link currents are independently checked on the final mesh pair."""
    d = sol.domain
    delta = abs(sol.branch - previous)
    scale = delta / (LINK_ABS_A_PER_A + rtol * abs(sol.branch))
    severity = scale.max(axis=1)
    # Start at a quarter of a link tolerance. The capped gain decays over
    # neighboring triangles on each sheet, never across a slot or onto a
    # different net. It changes priority, not the error test.
    threshold = 0.25
    factor = np.ones(len(d.xy))
    for link, load in zip(sol.links, severity, strict=True):
        if load < threshold or link.kind != "via":
            continue
        boost = 80 * min(5, load) ** 2
        for layer in link.layers:
            nodes = d.rim_segments[link.id, layer]
            factor[nodes] = np.maximum(factor[nodes], boost)
    if factor.max() == 1:
        return
    x = factor[d.triangles].max(axis=1)
    for _ in range(7):
        np.maximum.at(factor, d.triangles, x[:, None] * 0.75)
        x = factor[d.triangles].max(axis=1)
    weights *= x


def _mark(mesh, marked):
    """Split the selected cells. Propagate longest-edge splits to avoid thin slivers."""
    tri, xy = mesh.triangles, mesh.xy_mm
    n = len(xy)
    ends = tri[:, [1, 2, 0]]
    codes = np.minimum(tri, ends) * np.int64(n) + np.maximum(tri, ends)
    keys, idx = np.unique(codes.ravel(), return_inverse=True)
    idx = idx.reshape(tri.shape)
    edges = np.zeros(len(keys), bool)
    edges[idx[marked]] = True
    longest = (np.sum((xy[ends] - xy[tri]) ** 2, axis=2)).argmax(axis=1)
    major = idx[np.arange(len(tri)), longest]
    for _ in range(128):
        split = edges[idx]
        need = split.any(axis=1) & ~edges[major]
        if not np.any(need):
            return split, int(edges.sum())
        edges[major[need]] = True
    raise ValueError("Longest-edge refinement did not terminate")


def _split(mesh, split, extra):
    xy = mesh.xy_mm
    tri = mesh.triangles
    vertices, cells, owners = _split_edges(xy, tri, np.arange(len(tri)), split, _Budget(len(xy) + extra))
    if len(vertices) != len(xy) + extra:
        raise ValueError("Inconsistent shared edge split")
    groups = {key: np.flatnonzero(np.isin(owners, ids)) for key, ids in mesh.region_triangles.items()}
    return LayerMesh(
        vertices, cells, mesh.triangle_nets[owners], groups, max(mesh.required_nodes, len(vertices))
    )


def _adapt(meshes, score, capacity, remaining):
    # Reserve space for every requested uniform refinement. Each split edge
    # adds at most 4**(levels-1) vertices including descendants.
    limit = min(
        int(np.count_nonzero(score > 0)),
        max(1, len(score) // 14),
        max(1, int(capacity / (3.6 * remaining))),
    )
    if not limit:
        return None
    order = np.argsort(-score, kind="stable")[:limit]
    while limit:
        flags = np.zeros(len(score), bool)
        flags[order[:limit]] = True
        offset = 0
        plan = {}
        for key, m in meshes.items():
            local = flags[offset : offset + len(m.triangles)]
            offset += len(m.triangles)
            if local.any():
                plan[key] = _mark(m, local)
        if offset != len(score):
            raise ValueError("Mismatched adaptive mesh and sheet triangles")
        total = sum(extra for _, extra in plan.values())
        if 0 < total <= capacity:
            return {k: _split(m, *plan[k]) if k in plan else m for k, m in meshes.items()}
        limit //= 2
    return None


def _cosine(xy, a, b, k):
    u = xy[a] - xy[k]
    v = xy[b] - xy[k]
    return np.sum(u * v, axis=1) / np.sqrt(np.sum(u * u, axis=1) * np.sum(v * v, axis=1))


def _cross(d, v):
    return d[:, 0] * v[:, 1] - d[:, 1] * v[:, 0]


def _quality_mesh(mesh, edge, rounds=4):
    """Lawson flips inside the same material, preserving all constraints and region boundaries."""
    xy = mesh.xy_mm
    t = mesh.triangles.copy()
    locked = np.zeros(len(t), bool)
    for ids in mesh.region_triangles.values():
        locked[ids] = True
    n = len(xy)
    for _ in range(rounds):
        codes, i, j = _interior_edges(t, n)
        keep = ~(locked[i] | locked[j]) & (mesh.triangle_nets[i] == mesh.triangle_nets[j])
        i, j, codes = i[keep], j[keep], codes[keep]
        a, b = codes // n, codes % n
        p = t[i].sum(axis=1) - a - b
        q = t[j].sum(axis=1) - a - b

        # Opposite angles sum to more than pi. Leave nearly cocircular pairs unchanged.
        bad = (_cosine(xy, a, b, p) + _cosine(xy, a, b, q) < -1e-9) & (
            np.sum((xy[p] - xy[q]) ** 2, axis=1) <= edge**2
        )
        if not bad.any():
            break
        a, b, p, q, i, j = (x[bad] for x in (a, b, p, q, i, j))
        # A face can take part in at most one flip per round.
        first = np.full(len(t), len(i))
        order = np.arange(len(i))
        np.minimum.at(first, i, order)
        np.minimum.at(first, j, order)
        take = (first[i] == order) & (first[j] == order)
        a, b, p, q, i, j = (x[take] for x in (a, b, p, q, i, j))
        d = xy[q] - xy[p]

        ca, cb = _cross(d, xy[a] - xy[p]), _cross(d, xy[b] - xy[p])
        good = (ca * cb < 0) & (np.minimum(abs(ca), abs(cb)) > 1e-8 * np.sum(d * d, axis=1))
        left, right = np.where(ca < 0, a, b), np.where(ca < 0, b, a)
        t[i[good]] = np.column_stack([p, q, right])[good]
        t[j[good]] = np.column_stack([q, p, left])[good]
    return LayerMesh(xy, t, mesh.triangle_nets, mesh.region_triangles, mesh.required_nodes)


def adaptive_basis(board):
    """Assemble and solve pilot meshes. Never use their answers for acceptance."""
    settings = board.job.settings
    if any(v.model != "axial" for v in board.job.vias):
        raise ValueError("Adaptive sheet refinement currently requires axial via models")
    iters = settings.adaptive_passes
    meshes = {}
    discretize(board, settings.max_edge_mm, meshes=meshes)
    meshes = {key: _quality_mesh(m, settings.max_edge_mm, 8) for key, m in meshes.items()}
    history = [sum(len(m.xy_mm) for m in meshes.values())]
    previous = None
    for step in range(iters):
        budget = nested_budget(meshes, settings)
        capacity = budget // (4 ** (settings.levels - 1))
        if capacity < 3:
            break
        sol = solve_system(board, discretize(board, settings.max_edge_mm, initial=meshes))
        if not sol.checks["passed"]:
            raise ValueError("Adaptive pilot mesh failed algebraic consistency checks")
        score = _scores(sol, settings, previous)
        previous = sol.branch.copy()
        del sol
        if not np.any(score > 1e-22):
            # A constant field can have nonzero jumps solely from roundoff.
            break
        candidate = _adapt(meshes, score, capacity, iters - step)
        if candidate is None:
            break
        # Quality flips are confined to the pilot phase, never between verification levels.
        meshes = (
            candidate
            if step % 2 == 0
            else {k: _quality_mesh(m, settings.max_edge_mm, 2) for k, m in candidate.items()}
        )
        history.append(sum(len(m.xy_mm) for m in meshes.values()))
    return {key: _quality_mesh(m, settings.max_edge_mm, 3) for key, m in meshes.items()}, history
