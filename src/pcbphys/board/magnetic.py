"""Low-frequency, free-space partial inductance of specified PCB current paths."""

from __future__ import annotations

import numpy as np

from ..discretize import discretize
from ..mesh import LayerMesh
from ..system import solve_system
from .dc import dc_run
from .magnetic_grid import project_sheets
from .magnetic_kernel import barrels
from .magnetic_model import MAX_NORM_LOSS, SCOPE, MagneticModel, _loss
from .magnetic_sparse import MagneticBudget, coarser, interactions

_LIMITS = [
    "Frozen isothermal DC current fields in nonmagnetic free space. No skin, proximity, eddy-current or propagation effects.",
    "Only PCB copper between declared contacts. No external closure, component, solder, fixture or unexcited plane currents.",
    "Uniform copper depth and axial mid-wall barrels. Ideal terminals and barrel rims omit internal lateral redistribution.",
    "Signed partial terms depend on drive directions. A weighted path is a board contribution, not a complete loop or switching waveform.",
    "Refinement changes are screening metrics, not error bounds or hardware validation.",
]


def _parents(board, d):
    """Reverse only the final 1:4 subdivision, never an adaptive pilot split.

    Both elements._midpoints and pcbphys_dc_refine preserve each parent's
    [a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca] in this order.
    Verify that convention before using it to avoid replaying adaptive passes.
    """
    meshes = {}
    for i, layer in enumerate(board.job.layers):
        lo, hi = np.searchsorted(d.tri_layers, [i, i + 1])
        if lo == hi:
            continue
        group = d.triangles[lo:hi].reshape(-1, 12)
        parent = group[:, [0, 4, 8]]
        start, end = parent.min(), parent.max() + 1
        if (
            group[:, 9:].min() < end
            or not np.array_equal(group[:, [1, 5, 2]], group[:, 9:])
            or not np.array_equal(group[:, [3, 7, 6]], group[:, 9:])
        ):
            raise ArithmeticError("Inconsistent nested DC children")
        for k in range(3):
            a, b = parent[:, k], parent[:, (k + 1) % 3]
            if not np.array_equal(d.xy[group[:, k + 9]], (d.xy[a] + d.xy[b]) / 2):
                raise ArithmeticError("Inconsistent nested DC midpoints")
        regions = {}
        for key in board.sheets[layer.id].areas:
            ids = d.regions[key].reshape(-1, 4) - lo
            indices = ids[:, 0] // 4
            if not np.array_equal(ids, 4 * indices[:, None] + np.arange(4)):
                raise ArithmeticError("Inconsistent nested DC contact regions")
            regions[key] = indices
        meshes[layer.id] = LayerMesh(
            d.xy[start:end].copy(), parent - start, d.tri_nets[lo:hi:4].copy(), regions, int(end - start)
        )
    return meshes


def _previous(board, meshes, expected):
    """Solve the reconstructed penultimate field and verify the original resistance delta."""
    settings = board.job.settings
    edge = settings.max_edge_mm / 2 ** (settings.levels - 2)
    domain = discretize(board, edge, initial=meshes)
    sol = solve_system(board, domain)
    if not sol.checks["passed"] or not np.allclose(sol.z, expected, rtol=1e-8, atol=1e-12):
        raise ArithmeticError("Could not reproduce the preceding DC mesh")
    return sol


def _vertical(job, sol, *, refine):
    vias = {v.id: v for v in job.vias}
    heights = {layer.id: layer.z_mm for layer in job.layers}
    records, xy, z, radii, drives = [], [], [], [], []
    for link, row in zip(sol.links, sol.branch, strict=True):
        if link.kind != "via" or link.wall is not None:
            raise ValueError("Only axial via branches are supported")
        if not row.any():
            continue
        v = vias[link.id]
        a, b = (heights[x] for x in link.layers)
        radius = (v.drill_mm + v.plating_um * 0.001) / 2
        xy.append(v.at_mm)
        z.append(sorted((a, b)))
        radii.append(radius)
        drives.append(row if a < b else -row)
        records.append(
            {
                "id": v.id,
                "net": v.net,
                "at_mm": v.at_mm,
                "layers": link.layers,
                "a_per_a": row.tolist(),
                "midwall_radius_mm": radius,
            }
        )
    if len(records) > 2048:
        raise MagneticBudget("More than 2048 current-carrying axial spans")
    mat = np.zeros_like(sol.z)
    if not records:
        return mat, mat, records
    args = tuple(map(np.asarray, (xy, z, radii, drives)))
    fine = barrels(*args, 32)
    delta = fine - barrels(*args, 16) if refine else None
    return fine, delta, records


def _field(job, sol, pitch, *, refine):
    vertical, delta, records = _vertical(job, sol, refine=refine)
    values, layers, grid = project_sheets(job, sol, pitch)
    pitch = grid["cell_mm"]
    pairs, depth, interpolation = interactions(values, layers, pitch, compare=refine)
    grid["interpolation_levels"] = depth
    planar = sum(m for _, m in pairs)
    total = planar + vertical
    if not refine:
        return total
    # Nested coarse cells are exact sums of four fine-cell current integrals.
    coarse, coarse_depth, _ = interactions(coarser(values), layers, pitch * 2)
    grid["coarse_interpolation_levels"] = coarse_depth
    coarse_planar = sum(m for _, m in coarse)
    components = {
        "layer_pairs": [{"layers": ids, "partial_nh": m.tolist()} for ids, m in pairs],
        "axial_nh": vertical.tolist(),
        "axial_spans": records,
    }
    return (
        total,
        {"barrel": delta, "cell": planar - coarse_planar, "interpolation": interpolation},
        grid,
        components,
    )


def _weights(req):
    return np.array([[a.get(port.id, 0.0) for port in req.ports] for a in req.drives.values()])


def _fine_field(req, spec, sol):
    result = _field(spec, sol, req.cell_mm, refine=True)
    m, changes, grid, _ = result
    pitch = grid["cell_mm"]
    grid["automatic"] = req.cell_mm is None
    if not grid["automatic"]:
        return result
    refine = False
    for w in (np.eye(len(req.ports)), _weights(req)):
        loss = _loss(
            np.diag(w @ np.array(grid["sheet_norm"]) @ w.T),
            np.diag(w @ np.array(grid["projected_norm"]) @ w.T),
        )
        limit = req.absolute_tolerance_nh + req.relative_tolerance * np.abs(w @ m @ w.T)
        # Leave some of the change budget for the independent DC mesh.
        if np.max(loss) > MAX_NORM_LOSS or np.any(np.abs(w @ changes["cell"] @ w.T) > 0.8 * limit):
            refine = True
    if not refine or pitch / 2 < max(0.005, max(x.thickness_um for x in spec.layers) / 8000):
        return result
    try:
        finer = _field(spec, sol, pitch / 2, refine=True)
    except MagneticBudget as exc:
        # The coarse result still has to pass every check.
        grid["retry_unavailable"] = str(exc)
        return result
    finer[2].update(
        automatic=True, initial_cell_mm=pitch, initial_cell_change_nh=changes["cell"].tolist()
    )
    return finer


def _worst(req, model, identity, modes):
    worst = []
    for basis, names, row, w in (
        ("port", model.ports, identity, np.eye(len(model.ports))),
        ("mode", list(req.drives), modes, _weights(req)),
    ):
        limit = req.absolute_tolerance_nh + req.relative_tolerance * np.abs(row["partial_nh"])
        change = np.array(row["change_nh"])
        i, j = np.unravel_index(np.argmax(change - limit), change.shape)
        loss = row["projection_loss"]
        worst.append(
            {
                "basis": basis,
                "pair": [names[i], names[j]],
                "change_nh": float(change[i, j]),
                "limit_nh": float(limit[i, j]),
                "by_source_nh": {k: float(abs((w @ d @ w.T)[i, j])) for k, d in model.deltas_nh.items()},
                "worst_projection": names[int(np.argmax(loss))],
                "max_projection_loss": max(loss),
            }
        )
    return worst


def _assess(req, model, grid):
    identity = model.combine(np.eye(len(req.ports)))
    modes = model.combine(_weights(req)) if req.modes else identity
    reasons = []
    if max(identity["projection_loss"] + modes["projection_loss"]) > MAX_NORM_LOSS:
        reasons.append("magnetic_current_underresolved")
    if not all(m["passed"] for m in (identity, modes)) and not reasons:
        reasons.append("magnetic_refinement_failed")
    quality = {
        "passed": not reasons,
        "reasons": reasons,
        "relative_tolerance": req.relative_tolerance,
        "absolute_tolerance_nh": req.absolute_tolerance_nh,
        "grid": grid,
        "deltas_nh": {k: v.tolist() for k, v in model.deltas_nh.items()},
        "worst": _worst(req, model, identity, modes),
        "port_change_nh": identity["change_nh"],
        "mode_change_nh": modes["change_nh"],
        "port_projection_loss": identity["projection_loss"],
        "mode_projection_loss": modes["projection_loss"],
        "max_allowed_projection_loss": MAX_NORM_LOSS,
        "min_eigenvalue_nh": float(np.linalg.eigvalsh(model.partial_nh)[0]),
    }
    if reasons:
        quality["detail"] = (
            "Review port and mode changes. Refine cell_mm for cell or current projection errors, "
            "and DC settings for dc_mesh errors. No magnetic matrix accepted."
        )
    return quality, identity, modes


def _checks(req, mapping, modes, limit_fn):
    checks, markers = [], []
    names = list(req.drives)
    budgets = [(a, a, x) for a, x in req.max_partial_nh.items()]
    budgets += [(x.modes[0], x.modes[1], x.max_abs_nh) for x in req.mutual_limits]
    for a, b, limit in budgets:
        i, j = names.index(a), names.index(b)
        m = modes["partial_nh"][i][j]
        delta = modes["change_nh"][i][j]
        check = limit_fn(
            "partial_nh" if a == b else "abs_mutual_nh",
            abs(m),
            limit,
            max(delta, req.absolute_tolerance_nh),
            pair=a if a == b else f"{a} / {b}",
            signed_nh=m,
            sign_resolved=modes["sign_resolved"][i][j],
        )
        checks.append(check)
        if check["verdict"] == "fail":
            locations = []
            for port in req.ports:
                if not (req.drives[a].get(port.id) or req.drives[b].get(port.id)):
                    continue
                for sign in ("positive", "negative"):
                    loc = mapping["terminals"][getattr(port, sign)]
                    locations.append({"port": port.id, "polarity": sign, **loc})
            markers.append({"kind": "magnetic_observation", "locations": locations, **check})
    return checks, markers


def magnetic(job, req, board, base_dir, name):
    from .analysis import _dc_mesh_markers, _limit, verdict

    run, mapping = dc_run(job, req.dc_request(), board, base_dir, name, magnetic=True)
    dc = run.report
    resolved = run.board
    spec = resolved.job
    report = {
        "format": "pcbphys.magnetic.result/1",
        "board_sha256": dc["provenance"]["kicad_sha256"] if job.kicad else board.board_sha256,
        "scope": SCOPE,
        "hardware_validation": "not_established",
        "closure": "external_paths_excluded",
        "status": "abstain",
        "verdict": "inconclusive",
        "port_order": [p.id for p in spec.ports],
        "ports": dc["ports"],
        "mode_order": list(req.drives),
        "modes_a_per_a": req.drives,
        "layers": [layer.model_dump() for layer in spec.layers],
        "temperature_c": spec.temperature_c,
        "material": spec.material.model_dump(),
        "contacts": [t.model_dump() for t in req.contacts],
        "provenance": dc["provenance"],
        "dc_result_sha256": dc["result_sha256"],
        "dc_quality": dc["quality"],
        "dc_settings": spec.settings.model_dump(),
        "warnings": dc["warnings"],
        "limitations": _LIMITS.copy(),
    }
    if dc["status"] != "ok":
        report["quality"] = {
            "passed": False,
            "reasons": ["dc_basis_unresolved", *dc["quality"]["reasons"]],
            "detail": "Magnetic extraction requires a converged current distribution.",
        }
        report["markers"] = list(_dc_mesh_markers(dc))
        return report, mapping

    with np.errstate(invalid="raise", over="raise", divide="raise"):
        r = run.solution.z.copy()
        m, deltas, grid, parts = _fine_field(req, spec, run.solution)
        meshes = _parents(resolved, run.solution.domain)
        del run
        sol = _previous(resolved, meshes, r - np.array(dc["mesh_delta"]["z_ohm"]))
        del meshes
        deltas["dc_mesh"] = m - _field(spec, sol, grid["cell_mm"], refine=False)
        del sol
        model = MagneticModel(
            tuple(report["port_order"]),
            m,
            r,
            deltas,
            np.array(grid["sheet_norm"]),
            np.array(grid["projected_norm"]),
            req.relative_tolerance,
            req.absolute_tolerance_nh,
        )
        quality, identity, modes = _assess(req, model, grid)
    report["quality"] = quality
    if not quality["passed"]:
        return report, mapping

    checks, markers = _checks(req, mapping, modes, _limit)
    weights = _weights(req)
    parts["mode_axial_nh"] = (weights @ np.array(parts["axial_nh"]) @ weights.T).tolist()
    report.update(
        status="ok",
        verdict=verdict(c["verdict"] for c in checks),
        partial_nh=m.tolist(),
        dc_resistance_ohm=r.tolist(),
        sign_resolved=identity["sign_resolved"],
        mode_matrix=modes,
        contributions=parts,
        checks=checks,
        markers=markers,
    )
    mapping["magnetic_summary"] = {
        "scope": SCOPE,
        "closure": report["closure"],
        "port_order": report["port_order"],
        "ports": dc["ports"],
        "terminals": mapping["terminals"],
        "mode_order": report["mode_order"],
        "modes_a_per_a": req.drives,
        **{
            key: modes[key]
            for key in (
                "partial_nh",
                "change_nh",
                "sign_resolved",
                "dc_resistance_ohm",
                "self_sum_nh",
                "mutual_sum_nh",
            )
        },
    }
    return report, mapping
