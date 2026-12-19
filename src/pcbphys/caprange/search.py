"""Maximize a window voltage on one continuous far-end capacitance interval."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import pairwise

import numpy as np

from ..si.board import UnsupportedBoard
from ..si.time import time_grid
from ..stream.sampling import clip, read_window
from .transfer import PAD, make_transfer


def norm(x):
    return float(np.max(abs(x)))


@dataclass(frozen=True)
class Point:
    pf: float
    peak: float
    change: float
    time: float
    screens: np.ndarray


@dataclass(frozen=True)
class Cell:
    lo: Point
    hi: Point
    residual: float
    upper: float
    guarded: float
    screen: float


class Search:
    """Only scalar diagnostics survive a point evaluation. Reuse the three line meshes."""

    def __init__(self, req, model, baseline):
        job = model.job
        self.req = req
        self.grid = time_grid(job.edge, float(model.delays.max()))
        self.amp = job.edge.incident_v
        self.port = int(req.window.port == "far")
        self.times = self.grid.times_ps
        if job.edge.window_ps is not None and req.window.stop_ps > job.edge.window_ps:
            raise UnsupportedBoard("sampling_window_outside_record", "Past the declared edge window")
        clip(self.times, req.window)
        self.precursor = self.times < -2 * job.edge.rise_ps
        # At max C this also includes the C-independent matched waves. Keep
        # this value as a conservative floor on the period-change indicator.
        self.wrap_floor = baseline["time"]["wrap_change_abs"]
        self.curves = [
            make_transfer(lines, job, self.grid, req.min_pf, req.max_pf, half=half)
            for lines, half in (
                (model.lines, False),
                (model.coarse, False),
                (model.small_domain, False),
                (model.lines, True),
            )
        ]
        self.points = {}

    def point(self, pf):
        main, mesh, extent, short = (c.wave(pf, self.grid) for c in self.curves)
        wrap = max(self.wrap_floor, norm(main - short))
        # Odd and even decimations retain both end samples. Each missing
        # interior point is halfway between the two retained adjacent knots.
        parity = norm(main[:, 1:-1] - (main[:, :-2] + main[:, 2:]) * 0.5)
        screens = np.array(
            [
                wrap,
                norm(main[:, self.precursor]),
                norm(main[:, -16:]),
                norm(main - mesh),
                norm(main - extent),
                parity,
            ]
        )
        if not np.all(np.isfinite(screens)):
            raise ArithmeticError("Nonfinite time-domain screen")
        if max(screens) > self.req.task.settings.step_atol:
            raise UnsupportedBoard(
                "capacitance_time_screen", f"Loaded waveform screen failed at {pf:.12g} pF"
            )
        row = read_window(
            self.times,
            *(w[self.port] * self.amp for w in (main, mesh, extent)),
            wrap * self.amp,
            self.req.window,
        )
        rec = Point(pf, row["worst_abs_v"], row["observed_change_v"], row["worst_at_ps"], screens)
        self.points[pf] = rec
        return rec

    def cell(self, lo, hi):
        m, c, e, s = (t.residual(lo.pf, hi.pf) for t in self.curves)
        errors = np.array([m + s, m, m, m + c, m + e, 2 * m])
        # All the pointwise statistics below are convex functions of the
        # endpoint traces. Add just the departure from linear interpolation.
        screen = float(max(np.maximum(lo.screens, hi.screens) + errors))
        residual = self.amp * m
        upper = max(lo.peak, hi.peak) + residual
        guarded = max(lo.peak + lo.change, hi.peak + hi.change)
        guarded += self.amp * (m + (m + c) + (m + e) + 2 * m + (m + s))
        if not np.isfinite(screen + upper + guarded):
            raise ArithmeticError("Nonfinite segment estimate")
        return Cell(lo, hi, residual, upper, guarded, screen)

    def run(self):
        req = self.req
        edges = sorted({req.min_pf, req.task.victim.far.capacitance_pf, req.max_pf})
        leaves = [self.cell(a, b) for a, b in pairwise(self.point(pf) for pf in edges)]
        pad = self.amp * PAD
        while True:
            lower = max(p.peak for p in self.points.values()) - pad
            plus = max(p.peak + p.change for p in self.points.values()) - pad
            active = []
            for cell in leaves:
                if (
                    cell.screen > req.task.settings.step_atol
                    or cell.upper - lower > req.resolution_v
                    or cell.guarded - plus > req.resolution_v
                ):
                    active.append(cell)
            if not active:
                return leaves
            if len(leaves) + len(active) > req.max_intervals:
                raise UnsupportedBoard(
                    "capacitance_subdivision_limit",
                    f"Unresolved after {len(leaves)} intervals, limit {req.max_intervals}",
                )
            replace = {c.lo.pf for c in active}
            next_level = []
            for cell in leaves:
                if cell.lo.pf not in replace:
                    next_level.append(cell)
                    continue
                mid = (cell.lo.pf + cell.hi.pf) / 2
                if not cell.lo.pf < mid < cell.hi.pf:
                    raise ArithmeticError("Unresolved capacitance spacing")
                probe = self.point(mid)
                next_level.extend([self.cell(cell.lo, probe), self.cell(probe, cell.hi)])
            leaves = next_level

    def results(self, leaves):
        points = sorted(self.points.values(), key=lambda p: p.pf)
        best = max(points, key=lambda p: p.peak)
        worst = max(points, key=lambda p: p.peak - p.change)
        pad = self.amp * PAD
        floor = max(0.0, worst.peak - worst.change - 9 * pad)
        ceiling = max(c.guarded for c in leaves)
        budget = self.req.window.limit_v
        verdict = "not_requested"
        if budget is not None:
            verdict = "within" if ceiling <= budget else "exceeded" if floor > budget else "uncertain"
        return {
            "peak_lower_v": max(0.0, best.peak - pad),
            "peak_upper_v": max(c.upper for c in leaves),
            "peak_witness_pf": best.pf,
            "peak_at_ps": best.time,
            "screened_witness_pf": worst.pf,
            "screened_floor_v": floor,
            "screened_ceiling_v": ceiling,
            "worst_case_budget": verdict,
            "points": [
                {"pf": p.pf, "peak_v": p.peak, "observed_change_v": p.change, "peak_at_ps": p.time}
                for p in points
            ],
            "intervals": [
                {
                    "lo_pf": c.lo.pf,
                    "hi_pf": c.hi.pf,
                    "chord_change_v": c.residual,
                    "upper_v": c.upper,
                    "screened_upper_v": c.guarded,
                    "time_screen": c.screen,
                }
                for c in leaves
            ],
        }
