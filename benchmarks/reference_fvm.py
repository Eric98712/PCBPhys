"""Independent, cell-centred finite-volume reference for four DC sheet fixtures.

Coordinates are in mm, thickness in µm, resistivity in Ω·m. An ideal 1 V
drive is applied at x=0 and the return at x=L is grounded. The two point
probes draw no current. No geometry, mesh or solver code is shared with the
device under test.
"""

from __future__ import annotations

from math import floor, isclose, isfinite

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

# Each rectangle is (xmin, ymin, xmax, ymax). Shared faces conduct, while
# the lateral edges and the perimeter of the cut-outs carry no normal flux.
_RECTS = {
    "strip": ((0, 0, 20, 6),),
    "constriction": ((0, 0, 8, 6), (8, 2.5, 12, 3.5), (12, 0, 20, 6)),
    "side_notch": ((0, 0, 6.5, 6), (6.5, 0, 9.5, 2), (9.5, 0, 20, 6)),
    "slot": ((0, 0, 7, 6), (7, 0, 13, 1), (7, 4, 13, 6), (13, 0, 20, 6)),
}
FIXTURE_NAMES = tuple(_RECTS)


def get_fixture(name: str) -> dict:
    """Return a fresh, JSON-compatible description of a fixed benchmark."""
    if name not in _RECTS:
        raise ValueError(f"Unknown fixture {name!r}. Choose from {FIXTURE_NAMES}.")
    return {
        "name": name,
        "length_mm": 20.0,
        "rects_mm": [list(rect) for rect in _RECTS[name]],
        "thickness_um": 35.0,
        "rho_ohm_m": 1.724e-8,
        "probes_mm": [[3.0, 2.0], [17.0, 4.0]],
    }


def _cell_ids(fixture: dict, h: float) -> np.ndarray:
    """Rasterize the exact union of aligned rectangles. -1 means insulation."""

    def edge(x: float) -> int:
        scaled = x / h
        if not isfinite(scaled) or not isclose(scaled, round(scaled), rel_tol=0, abs_tol=1e-8):
            raise ValueError(f"step_mm={h} does not align with edge at {x} mm.")
        return round(scaled)

    boxes = [tuple(map(edge, rect)) for rect in fixture["rects_mm"]]
    nx = edge(fixture["length_mm"])
    ny = max(box[3] for box in boxes)
    copper = np.zeros((ny, nx), dtype=bool)
    for x0, y0, x1, y1 in boxes:
        copper[y0:y1, x0:x1] = True
    ids = np.full(copper.shape, -1, dtype=np.int64)
    ids[copper] = np.arange(np.count_nonzero(copper))
    return ids


def _probe_voltage(point: list[float], h: float, ids: np.ndarray, v: np.ndarray) -> float:
    """Interpolate in physical coordinates from the four surrounding centres."""
    x, y = (coordinate / h - 0.5 for coordinate in point)
    col, row = floor(x), floor(y)
    stencil = ids[row : row + 2, col : col + 2]
    if row < 0 or col < 0 or stencil.shape != (2, 2) or np.any(stencil < 0):
        raise ValueError(f"Probe {point} lacks a full copper interpolation stencil.")
    dx, dy = x - col, y - row
    lower, upper = v[stencil] @ np.array([1.0 - dx, dx])
    return float((1.0 - dy) * lower + dy * upper)


def solve_reference(name: str, step_mm: float) -> dict:
    """Solve the selected fixture. Its rectangular edges must lie on grid lines.

    Currents and power refer to a 1 V drive. Both terminal currents are
    reported as positive magnitudes in the left-to-right direction.
    """
    fixture = get_fixture(name)
    h = float(step_mm)
    if not isfinite(h) or h <= 0:
        raise ValueError("step_mm must be finite and positive.")
    ids = _cell_ids(fixture, h)
    n = int(np.count_nonzero(ids >= 0))
    left, right = ids[:, 0], ids[:, -1]

    # Visit each interior face once, omitting boundaries with zero flux.
    a = np.concatenate((ids[:, :-1].ravel(), ids[:-1, :].ravel()))
    b = np.concatenate((ids[:, 1:].ravel(), ids[1:, :].ravel()))
    conducting = (a >= 0) & (b >= 0)
    a, b = a[conducting], b[conducting]

    # Divide all balances by the sheet conductance. On a square mesh
    # each centre-to-centre link has unit weight. Each electrode is only
    # half a cell away and has weight 2, including in the power integral.
    row = np.concatenate((a, b))
    col = np.concatenate((b, a))
    diagonal = np.bincount(row, minlength=n).astype(float)
    diagonal[left] += 2.0
    diagonal[right] += 2.0
    operator = coo_matrix((-np.ones(row.size), (row, col)), shape=(n, n)).tocsc()
    operator.setdiag(diagonal)
    rhs = np.zeros(n)
    rhs[left] = 2.0
    v = spsolve(operator, rhs)

    sheet_s = fixture["thickness_um"] * 1e-6 / fixture["rho_ohm_m"]
    drop_left, drop_right = 1.0 - v[left], v[right]
    source_a = float(2.0 * sheet_s * np.sum(drop_left))
    sink_a = float(2.0 * sheet_s * np.sum(drop_right))
    power_w = float(
        sheet_s * (np.sum((v[a] - v[b]) ** 2) + 2.0 * np.sum(drop_left**2) + 2.0 * np.sum(drop_right**2))
    )
    if not (isfinite(source_a) and source_a > 0 and isfinite(power_w)):
        raise ArithmeticError("Reference failed to obtain a finite conducting solution.")
    probes = [_probe_voltage(p, h, ids, v) for p in fixture["probes_mm"]]
    return {
        "name": name,
        "step_mm": h,
        "cells": n,
        "area_mm2": n * h * h,
        "drive_ohm": 1.0 / source_a,
        "transfer_ohm": (probes[0] - probes[1]) / source_a,
        "probe_volts": probes,
        "source_current_a": source_a,
        "sink_current_a": sink_a,
        "power_w": power_w,
        "energy_error_rel": abs(power_w - source_a) / source_a,
        "current_error_rel": abs(sink_a - source_a) / source_a,
        "max_cell_imbalance_rel": float(sheet_s * np.max(np.abs(operator @ v - rhs)) / source_a),
    }
