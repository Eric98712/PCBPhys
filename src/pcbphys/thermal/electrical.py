"""Conservative, dual transfer between the unstructured DC and thermal meshes."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import shapely as sh
from scipy import sparse

from ..core import current
from ..discretize import discretize
from ..evaluate import _case_result, _check_case, _interfaces, _metrics, _surface_gaps
from ..flux import flux_indicator
from ..resolution import resolution_screen
from ..schema import LoadCase
from ..system import _links, solve_system
from .grid import Unsupported
from .native import project


def check_stack(grid, board):
    layers = board.job.layers
    if board.job.settings.levels < 2:
        raise Unsupported("dc_refinement_missing", "At least two DC mesh levels are required")
    if any(layer.id not in grid.order for layer in layers):
        raise ValueError("Each electrical layer must identify a thermal sheet")
    if any(layer.copper_k_w_mk and layer.id not in {x.id for x in layers} for layer in grid.task.layers):
        raise ValueError("Copper mask requested on a layer outside the electrical stack")
    ids = np.array([grid.order.index(layer.id) for layer in layers])
    z = np.array([layer.z_mm for layer in layers])
    t = np.array([layer.thickness_um for layer in layers]) * 0.001
    if not np.allclose(grid.z[ids] - grid.z[ids[0]], z - z[0], rtol=1e-7, atol=1e-6) or not np.allclose(
        grid.thickness[ids], t, rtol=1e-7, atol=1e-6
    ):
        raise ValueError("Electrical and thermal copper thicknesses and midplane spacings must agree")
    xmin, ymin, xmax, ymax = grid.task.board_mm
    for sheet in board.sheets.values():
        for copper in sheet.copper.values():
            x0, y0, x1, y1 = copper.bounds
            if x0 < xmin or y0 < ymin or x1 > xmax or y1 > ymax:
                raise ValueError("Electrical copper extends beyond the thermal rectangle")


def _transfer(grid, domain, layers):
    """Each column partitions one constant Joule density by true intersection area."""
    points = domain.xy[domain.triangles]
    n = len(points)
    low, high = points.min(axis=1), points.max(axis=1)
    i0, j0 = (np.searchsorted(a, x, side="right") - 1 for a, x in zip((grid.x, grid.y), low.T))
    i1, j1 = (np.searchsorted(a, x, side="left") - 1 for a, x in zip((grid.x, grid.y), high.T))
    simple = (i0 == i1) & (j0 == j1)
    split = np.flatnonzero(~simple)
    count = (1 + i1 - i0) * (1 + j1 - j0)
    if n > 500000 or count.sum() > 3000000:
        raise Unsupported("projection_budget", "Reduce electrical or thermal mesh density")
    triangles = [np.flatnonzero(simple)]
    nodes = [j0[simple] * grid.nx + i0[simple]]
    weights = [np.ones(simple.sum())]
    start = 0
    if len(split) and (core := current()) is not None:
        a, b, areas = project(core, points[split], grid, int(count[split].sum()))
        idx = split[a]
        triangles.append(idx)
        nodes.append(b)
        weights.append(areas / domain.area[idx])
        start = len(split)
    while start < len(split):
        end = min(start + 4096, len(split))
        while end - start > 1 and count[split[start:end]].sum() > 100000:
            end = (start + end) // 2
        chunk = split[start:end]
        polys = sh.polygons(points[chunk])
        a, b = grid.tree.query(polys)
        areas = sh.area(sh.intersection(polys[a], grid.cells[b]))
        keep = areas > 0
        idx = chunk[a[keep]]
        triangles.append(idx)
        nodes.append(b[keep])
        weights.append(areas[keep] / domain.area[idx])
        start = end
    col = np.concatenate(triangles)
    row = np.concatenate(nodes) + grid.plane * layers[domain.tri_layers[col]]
    values = np.concatenate(weights)
    partition = np.bincount(col, weights=values, minlength=n)
    if not np.allclose(partition, 1, atol=1e-8, rtol=0):
        raise ArithmeticError("Joule projection does not conserve triangle areas")
    matrix = sparse.csr_matrix((values / partition[col], (row, col)), shape=(grid.n, n))
    coverage = (matrix @ domain.area).reshape(-1, grid.plane) / grid.area
    if coverage.max() > 1 + 1e-8:
        raise ValueError("Overlapping copper in thermal cells")
    return matrix, np.clip(coverage, 0, 1)


class Feedback:
    def __init__(self, grid, board, meshes, fine):
        self.grid, self.board = grid, board
        job, cfg = board.job, grid.task.electrical
        self.case = LoadCase(id="operating", currents_a=cfg.currents_a)
        self.currents = np.array([cfg.currents_a[p.id] for p in job.ports])
        # Only the final two nested electrical meshes participate in the comparison.
        stop = job.settings.levels - (0 if fine else 1)
        for level in range(stop - 1 if fine else 0, stop):
            edge = job.settings.max_edge_mm / 2**level
            self.domain = discretize(board, edge, meshes=meshes)
        d = self.domain
        layers = np.array([grid.order.index(layer.id) for layer in job.layers])
        self.transfer, self.coverage = _transfer(grid, d, layers)
        mats = [layer.material or job.material for layer in job.layers]
        self.rho20 = np.array([m.rho20_ohm_m for m in mats])[d.tri_layers]
        self.alpha = np.array([m.alpha_per_k for m in mats])[d.tri_layers]
        self.thickness = np.array([layer.thickness_um * 1e-6 for layer in job.layers])[d.tri_layers]
        self.links = _links(board, d)

    def bind_links(self):
        """Use the same resolved annular contacts as the thermal conductance network."""
        grid, job, cfg = self.grid, self.board.job, self.grid.task.electrical
        via_material = {v.id: v.material or job.material for v in job.vias}
        sites = [s.id for s in grid.task.sources]
        self.link_data = []
        for link in self.links:
            if link.kind == "via":
                mat = via_material[link.id]
                shape = link.ohm / mat.rho(job.temperature_c)
                ids, weights = grid.via_weights(link.id, link.layers)
                self.link_data.append((mat, shape, ids, weights))
            else:
                site = sites.index(cfg.resistor_sites[link.id])
                ids = np.flatnonzero(grid.weights[:, site])
                self.link_data.append((None, None, ids, grid.weights[ids, site]))

    def evaluate(self, temperature):
        job, d = self.board.job, self.domain
        rho = self.rho20 * (1 + self.alpha * (self.transfer.T @ temperature - 20))
        if np.any(rho <= 0) or not np.isfinite(rho).all():
            raise Unsupported("material_range", "Nonpositive or nonfinite electrical resistivity")
        domain = replace(d, rho=rho, sheet_s=self.thickness / rho)
        links = []
        for link, (mat, shape, ids, weights) in zip(self.links, self.link_data, strict=True):
            ohm = link.ohm if mat is None else shape * mat.rho(float(temperature[ids] @ weights))
            if not np.isfinite(ohm) or ohm <= 0:
                raise Unsupported("material_range", "Nonpositive or nonfinite via resistance")
            links.append(replace(link, ohm=ohm))
        sol = solve_system(self.board, domain, links=links)
        if not sol.checks["passed"]:
            raise Unsupported("dc_algebraic_checks", "DC current, reciprocity or power checks failed")
        currents = self.currents
        fields = sol.fields(currents)
        heat = fields["loss_w"].copy()
        if sol.interface_loss:
            potentials = sol.x @ currents
            for contact in job.contacts:
                if contact.mode != "interface":
                    continue
                group = d.regions[contact.id]
                terminal = d.taps[contact.id][0][0]
                v = fields["potential_v"][d.triangles[group]] - potentials[terminal]
                # Exact integral of the squared linear potential drop on a triangle.
                heat[group] += (
                    d.area[group]
                    * ((v * v).sum(axis=1) + v.sum(axis=1) ** 2)
                    / (12 * contact.contact_ohm_mm2)
                )
        power = self.transfer @ heat
        branch = sol.branch @ currents
        for link, amps, (_, _, ids, weights) in zip(links, branch, self.link_data, strict=True):
            power[ids] += weights * (amps**2 * link.ohm)
        delivered = float(currents @ sol.z @ currents)
        if not np.isfinite(power).all() or abs(power.sum() - delivered) > 1e-7 * max(delivered, 1e-15):
            raise ArithmeticError("Electrical drive and projected Joule power disagree")
        return power, sol

    def summary(self, ambient, sol, power, iterations, residual):
        job = self.board.job
        return {
            "iterations": iterations,
            "fixed_point_residual_k": residual,
            "joule_w": float(power.sum()),
            "ambient_joule_w": ambient["dissipated_w"],
            "ambient_port_v": ambient["port_v"],
            "ambient_links": ambient["links"],
            "dc_checks": sol.checks,
            "triangles": len(sol.domain.area),
            **_case_result(job, sol, self.case),
        }

    def checks(self, sol, previous):
        flux = flux_indicator(sol.domain, sol.x, sol.z)
        job = self.board.job
        case = _check_case(job, self.case, previous, _metrics(sol))
        interfaces = _interfaces(job, sol)
        gaps = _surface_gaps(self.board, sol)
        resolution = resolution_screen(self.board, sol.domain, flux)
        return {
            "passed": bool(
                flux["max"] <= 0.1
                and case["passed"]
                and gaps["passed"]
                and resolution["passed"]
                and all(i["passed"] for i in interfaces.values())
            ),
            "case": case,
            "interfaces": interfaces,
            "surface_gaps": gaps,
            "flux_indicator": flux,
            "resolution": resolution,
        }
