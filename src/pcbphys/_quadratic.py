"""Adaptive quadratic voltage and BDM1 flux enclosures on one conducting sheet.

Hybridization uses two endpoint-weighted normal flux integrals per face.
All vector and scalar fields used in the energy check are evaluated at
side midpoints, an exact rule for the quadratic products on flat triangles.
"""

from dataclasses import dataclass

import numpy as np
from scipy.sparse.csgraph import connected_components

from ._dual import _solve
from .elements import _gradient
from .system import _block

# The three edges are always BC, CA, AB. Two moments per edge, one per endpoint.
J = np.array([1, 2, 0])
K = np.array([2, 0, 1])
EDGE = np.column_stack([J, K])
MID = (1.0 - np.eye(3)) / 2
WEIGHT = np.repeat(MID / 3, 2, axis=0)
WEIGHT[np.arange(6), EDGE.ravel()] += 1 / 6
MIX = WEIGHT @ WEIGHT.T - 1 / 16


@dataclass
class Grid:
    x: np.ndarray
    t: np.ndarray
    sheet: float
    ideal: np.ndarray
    amps: np.ndarray
    density: np.ndarray
    # Prescribed exterior line contacts. -1 means uniform injection.
    lines: np.ndarray
    fixed: np.ndarray
    line_density: np.ndarray


def _budget(n, m):
    if n > 100_000 or n * m > 900_000 or m > 64:
        raise ValueError("Adaptive solve budget exceeded. Select fewer columns or fewer refinements")


def initial(board, d, drives):
    if (
        board.job.vias
        or board.job.resistors
        or any(p.mode not in ("ideal", "uniform") for p in board.job.contacts)
        or len(np.unique(d.tri_layers)) != 1
    ):
        raise ValueError(
            "Adaptive solve requires one conducting layer, ideal or uniform contacts, no vias or lumped elements"
        )
    m = len(drives)
    _budget(len(d.area), m)
    density = np.zeros((len(d.area), m))
    ideal = np.full(len(d.area), -1, dtype=np.intp)
    pads = [p.id for p in board.job.contacts if p.mode == "ideal"]
    amps = np.zeros((len(pads), m))
    for i, key in enumerate(pads):
        if key in d.regions:
            ideal[d.regions[key]] = i
    lines, fixed, line_density = [], [], []
    for key, pairs in d.boundary_segments.items():
        tag = pads.index(key) if key in pads else -1
        length = np.linalg.norm(d.xy[pairs[:, 1]] - d.xy[pairs[:, 0]], axis=1).sum()
        current = np.array([0.0 if tag >= 0 else drive.get(key, 0.0) for drive in drives])
        lines.append(pairs)
        fixed.extend([tag] * len(pairs))
        line_density.append(np.broadcast_to(current / length, (len(pairs), m)))
    for col, drive in enumerate(drives):
        for name, amount in drive.items():
            if name in pads:
                amps[pads.index(name), col] += amount
            elif name not in d.boundary_segments:
                group = d.regions[name]
                tied = ideal[group[0]]
                if tied >= 0 and np.all(ideal[group] == tied):
                    # A whole probe in a single equipotential area samples
                    # exactly its voltage. Preserve an exact cancellation.
                    amps[tied, col] += amount
                else:
                    density[group, col] += amount / d.area[group].sum()
    for index in range(len(pads)):
        group = ideal == index
        # A virtual probe can overlap an ideal area. The overlapping
        # fraction then contributes to the same constrained terminal.
        amps[index] += d.area[group] @ density[group]
        density[group] = 0
    if not np.all(d.sheet_s == d.sheet_s[0]):
        raise ValueError("Expected uniform sheet conductance")
    return Grid(
        d.xy,
        d.triangles,
        float(d.sheet_s[0]),
        ideal,
        amps,
        density,
        np.vstack(lines) if lines else np.empty((0, 2), dtype=np.intp),
        np.asarray(fixed, dtype=np.intp),
        np.vstack(line_density) if line_density else np.empty((0, m)),
    )


def edges(t, n):
    start, end = t[:, J], t[:, K]
    code = np.minimum(start, end) * np.int64(n) + np.maximum(start, end)
    values, idx = np.unique(code.ravel(), return_inverse=True)
    return np.column_stack((values // n, values % n)), idx.reshape(code.shape)


def _line_ids(grid, pairs):
    n = np.int64(len(grid.x))
    tags = pairs[:, 0] * n + pairs[:, 1]
    a, b = grid.lines.T
    targets = np.minimum(a, b) * n + np.maximum(a, b)
    ids = np.searchsorted(tags, targets)
    if np.any(ids >= len(tags)) or not np.array_equal(tags[ids], targets):
        raise ValueError("Exterior line contact lost during refinement")
    return ids


def dofs(grid, pairs, ix, limit):
    """Tie all six trial DOFs in each ideal region. Flux DOFs are linear face potentials."""
    n = len(grid.x)
    p = np.column_stack((grid.t, n + ix))
    reverse = grid.t[:, J] > grid.t[:, K]
    f = (2 * ix[:, :, None] + (reverse[:, :, None] != np.array([0, 1]))).reshape(len(grid.t), 6)
    active = grid.ideal < 0
    ids = _line_ids(grid, pairs)
    outer_p = np.column_stack((grid.lines, n + ids))
    outer_f = 2 * ids[:, None] + np.arange(2)
    tied = grid.fixed >= 0
    a, b = grid.lines.T
    load = grid.line_density * np.linalg.norm(grid.x[b] - grid.x[a], axis=1)[:, None]

    def identify(topology, size, exterior, fractions):
        keys = np.arange(size)
        keys[topology[~active]] = size + grid.ideal[~active, None]
        keys[exterior[tied]] = size + grid.fixed[tied, None]
        labels, inv = np.unique(keys[topology[active]], return_inverse=True)
        nd = len(labels)
        if nd > limit:
            raise ValueError("Adaptive solve exceeds the per-system node budget")
        if not np.array_equal(labels[labels >= size] - size, np.arange(len(grid.amps))):
            raise ValueError("Electrode not connected by faces to active sheet")
        rhs = np.zeros((nd, grid.density.shape[1]))
        rhs[nd - len(grid.amps) :] = grid.amps
        load_keys = keys[exterior[~tied]]
        indices = np.searchsorted(labels, load_keys)
        if np.any(indices >= nd) or not np.array_equal(labels[indices], load_keys):
            raise ValueError("Unrepresented uniform boundary loading")
        for row, weight in zip(indices.T, fractions, strict=True):
            np.add.at(rhs, row, weight * load[~tied])
        return inv.reshape(-1, 6), rhs

    return *identify(p, n + len(pairs), outer_p, (1 / 6, 1 / 6, 2 / 3)), *identify(
        f, 2 * len(pairs), outer_f, (0.5, 0.5)
    )


def solve_system(nodes, local, rhs):
    if len(rhs) == 0:
        raise ValueError("No active copper for the adaptive solve")
    mat = _block(nodes, local, len(rhs))
    mat.setdiag(0.0)
    mat.eliminate_zeros()
    mat.setdiag(-np.asarray(mat.sum(axis=1)).ravel())
    if connected_components(mat, directed=False, return_labels=False) != 1:
        raise ValueError("Requires a single connected sheet")
    x = _solve(mat, rhs, np.zeros(len(rhs), dtype=np.intp))
    return x, float(np.max(np.abs(mat @ x - rhs)))


def gradients(grad):
    # Values at the three edge midpoints integrate every quadratic exactly.
    nodal = grad[:, None, :, :] * (4 * MID - 1)[None, :, :, None]
    bubble = 4 * (
        grad[:, None, J, :] * MID[None, :, K, None] + grad[:, None, K, :] * MID[None, :, J, None]
    )
    return np.concatenate([nodal, bubble], axis=2)


def distribution(area, grad, g):
    # T v: two moments of each normal trace of the affine flux v.
    # The nodal vector mass inverse is 12g/A (I - 11^T/4) tensor I_2.
    # "base" is T M^{-1} T^T. Each row of WEIGHT sums to 1/2.
    normal = -2 * area[:, None, None] * grad
    dots = normal @ normal.transpose(0, 2, 1)
    base = dots.repeat(2, axis=1).repeat(2, axis=2) * MIX * (12 * g / area[:, None, None])
    # Constrain the sum of all moments to equal the cell source.
    b = base.sum(axis=2)
    total = b.sum(axis=1)
    weights = b / total[:, None]
    local = base - b[:, :, None] * weights[:, None, :]
    return normal, local, weights, total


def advance(grid, limit):
    _budget(len(grid.t), grid.density.shape[1])
    pairs, ix = edges(grid.t, len(grid.x))
    p, rhs, face, external = dofs(grid, pairs, ix, limit)
    active = grid.ideal < 0
    area, grad = _gradient(grid.x[grid.t[active]])
    s = grid.density[active] * area[:, None]
    m = len(rhs[0])
    g = grid.sheet
    r = gradients(grad)
    p2 = np.einsum("tqij,tqkj->tik", r, r) * (area * g / 3)[:, None, None]
    for ids in p[:, 3:].T:
        np.add.at(rhs, ids, s / 3)
    x, rp = solve_system(p, p2, rhs)
    del p2
    normal, local, weights, total = distribution(area, grad, g)
    b = external.copy()
    for j, ids in enumerate(face.T):
        np.add.at(b, ids, weights[:, j, None] * s)
    y, rf = solve_system(face, local, b)
    del local, b
    z = rhs.T @ x
    # Independent integration of the potential loss, flux loss and hypercircle.
    primal = np.zeros_like(z)
    upper = np.zeros_like(z)
    gap = np.zeros_like(z)
    cell = np.zeros((len(area), m))
    divergence = 0.0
    step = min(4096, 40000 // m)
    for a in range(0, len(area), step):
        sl = slice(a, a + step)
        u = x[p[sl]]
        du = np.einsum("tqij,tik->tqjk", r[sl], u - u[:, :1])
        lam = y[face[sl]]
        lam -= lam[:, :1].copy()
        press = s[sl] / total[sl, None] + np.einsum("ti,tik->tk", weights[sl], lam)
        # v = M^{-1} T^T (p 1 - lambda); check the recovered moments
        # instead of using the residual of the condensed system as a proxy.
        tr = np.einsum("ij,tid,tik->tjdk", WEIGHT, normal[sl].repeat(2, axis=1), press[:, None, :] - lam)
        vel = (tr - 0.75 * tr.mean(axis=1, keepdims=True)) * (12 * g / area[sl])[:, None, None, None]
        moments = np.einsum("ij,tid,tjdk->tik", WEIGHT, normal[sl].repeat(2, axis=1), vel)
        divergence = max(divergence, float(np.max(np.abs(moments.sum(axis=1) - s[sl]))))
        np.add.at(external, face[sl].ravel(), moments.reshape(-1, m))
        mid = (vel[:, J] + vel[:, K]) * 0.5
        scale = np.sqrt(area[sl, None, None, None] / (3 * g))
        integrands = (du * (g * scale), mid * scale, (mid + g * du) * scale)
        for target, arr in zip((primal, upper, gap), integrands, strict=True):
            v = arr.reshape(-1, m)
            target += v.T @ v
        cell[sl] = (integrands[-1] ** 2).sum(axis=(1, 2))
    lower = z + z.T - primal
    lower, upper, gap = ((v + v.T) / 2 for v in (lower, upper, gap))
    peak = max(np.max(np.diag(upper)), np.max(np.diag(lower)))
    if peak <= 0 or not np.isfinite(peak):
        raise ArithmeticError("No positive quadratic energy scale")
    diag = np.maximum.reduce([np.abs(np.diag(upper)), np.abs(np.diag(lower)), np.full(m, peak * 1e-10)])
    scale = np.sqrt(np.outer(diag, diag))
    delta = (upper - lower - gap) / scale
    if not np.isfinite(delta).all():
        raise ArithmeticError("Non-finite quadratic energy identity")
    defect = float(np.linalg.norm(delta, ord=2))
    flux = float(abs(external).max())
    residuals = [rp, rf, flux, divergence, defect]
    if not np.isfinite(residuals).all() or max(residuals) > 1e-7:
        raise ArithmeticError(f"Quadratic energy verification failed: {residuals}")
    padding = (defect + 1e-10) * diag
    lower -= 1e-10 * primal
    upper += np.diag(padding)
    info = {
        "max_primal_residual_a": rp,
        "max_hybrid_residual_a": rf,
        "max_integrated_flux_residual_a": flux,
        "max_cell_divergence_error_a": divergence,
        "hypercircle_mismatch_normalized": defect,
        "p2_unknowns_including_gauges": len(rhs),
        "face_unknowns_including_gauges": len(y),
        "active_triangles": len(area),
        "triangles_including_walls": len(grid.t),
        "direct_gap_diagonal_ohm": np.diag(gap).tolist(),
        "upper_roundoff_padding_ohm": padding.tolist(),
        "lower_roundoff_fraction_of_p2_loss": 1e-10,
    }
    score = np.zeros(len(grid.t))
    score[active] = (cell / (cell.sum(axis=0) + diag * 1e-12)).sum(axis=1)
    return lower, upper, info, score, pairs, ix


def refine(grid, score, pairs, ix, theta=0.6):
    # Bulk marking of the local squared defects. Close on longest edges.
    order = np.argsort(-score, kind="stable")
    cutoff = np.searchsorted(np.cumsum(score[order]), theta * score.sum()) + 1
    cuts = np.zeros(len(pairs), dtype=bool)
    cuts[ix[order[:cutoff]]] = True
    dist = np.linalg.norm(grid.x[pairs[:, 1]] - grid.x[pairs[:, 0]], axis=1)
    longest = np.argmax(dist[ix], axis=1)
    li = ix[np.arange(len(ix)), longest]
    while True:
        need = np.any(cuts[ix], axis=1) & ~cuts[li]
        if not need.any():
            break
        cuts[li[need]] = True
    _budget(len(grid.t) + int(cuts[ix].sum()), grid.density.shape[1])
    mid = np.full(len(pairs), -1, dtype=np.intp)
    mid[cuts] = len(grid.x) + np.arange(cuts.sum())
    x = np.vstack((grid.x, grid.x[pairs[cuts]].mean(axis=1)))
    # Rotate around the longest selected edge AB. Split any other shared edges too.
    shift = (longest[:, None] + np.arange(1, 4)) % 3
    a, b, c = np.take_along_axis(grid.t, shift, axis=1).T
    bc, ca, ab = np.take_along_axis(mid[ix], shift, axis=1).T
    key = (ab >= 0) + 2 * (bc >= 0) + 4 * (ca >= 0)
    children = []
    parent = []
    for kind, split in [
        (0, [(a, b, c)]),
        (1, [(a, ab, c), (ab, b, c)]),
        (3, [(a, ab, c), (ab, b, bc), (ab, bc, c)]),
        (5, [(a, ab, ca), (ca, ab, c), (ab, b, c)]),
        (7, [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]),
    ]:
        idx = np.flatnonzero(key == kind)
        for i, j, k in split:
            children.append(np.stack((i[idx], j[idx], k[idx]), axis=1))
            parent.append(idx)
    sel = np.concatenate(parent)
    centers = mid[_line_ids(grid, pairs)]
    split_lines = centers >= 0
    take = np.concatenate([np.arange(len(centers)), np.flatnonzero(split_lines)])
    segments = grid.lines[take].copy()
    segments[np.flatnonzero(split_lines), 1] = centers[split_lines]
    segments[len(centers) :, 0] = centers[split_lines]
    return Grid(
        x,
        np.vstack(children),
        grid.sheet,
        grid.ideal[sel],
        grid.amps,
        grid.density[sel],
        segments,
        grid.fixed[take],
        grid.line_density[take],
    )


def brackets(board, d, drives, steps):
    grid = initial(board, d, drives)
    limit = min(board.job.settings.max_nodes, 350_000)
    history = []
    previous = None
    for k in range(steps + 1):
        lower, upper, info, score, pairs, ix = advance(grid, limit)
        if previous is not None:
            # Nested P2 and BDM1 spaces can only tighten the two bounds,
            # up to rounding and the independently chosen padding.
            delta_lo = lower - previous[0]
            delta_hi = previous[1] - upper
            drift = min(np.linalg.eigvalsh(delta_lo)[0], np.linalg.eigvalsh(delta_hi)[0])
            if drift < -1e-7 * np.max(np.diag(upper)):
                raise ArithmeticError("Adaptive mesh violated energy nesting")
            info["min_nested_energy_gain_ohm"] = float(drift)
        history.append(info)
        if k == steps or score.sum() < 1e-8:
            break
        previous = lower, upper
        grid = refine(grid, score, pairs, ix)
    return (
        lower,
        upper,
        {
            **info,
            "column_component": [0] * len(drives),
            "refinement": history,
            "completed_steps": len(history) - 1,
            "marked_fraction": 0.6,
        },
    )
