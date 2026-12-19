"""Independent pulse-boundary and point-source checks of local magnetic models.

Uses direct kernel integration and collocation, not the production eigenmodes
or angular interaction blocks. The aperture check fixes the *signal* current.
"""

from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.constants import mu_0
from scipy.linalg import solve
from scipy.special import xlogy

from pcbphys.loops import barrels, slot
from pcbphys.loops.board import extract_board
from pcbphys.loops.evaluate import loop_code_hash
from pcbphys.loops.schema import Barrel, Slot, Via, load_job

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/loop"
MU = mu_0 * 1e6


def _cheby(a, b, n):
    return (a + b) / 2 - (b - a) / 2 * np.cos(np.linspace(0, np.pi, n + 1))


def reference_line(g, n=144):
    """Independent 1D current pulses on both finite strips. Integrate -log r exactly."""
    signal = _cheby(-g.width_mm / 2, g.width_mm / 2, n)
    lower = _cheby(-g.negative_mm, 0, 2 * n)
    upper = _cheby(0, g.positive_mm, 2 * n)
    ground = np.r_[lower[:-1], upper]
    a = np.r_[signal[:-1], ground[:-1]]
    b = np.r_[signal[1:], ground[1:]]
    x = (a + b) / 2
    labels = np.arange(len(x)) >= n
    dz = (labels[:, None] != labels) * g.height_mm

    def primitive(t):
        return -0.5 * xlogy(t, t * t + dz * dz) + t - dz * np.arctan2(t, dz)

    field = (primitive(x[:, None] - a) - primitive(x[:, None] - b)) / (b - a)
    total = np.array([~labels, labels], float)
    kernel = np.block([[field, -total.T], [total, np.zeros((2, 2))]])
    solution = solve(kernel, np.r_[np.zeros(len(x)), 1.0, -1.0])
    inductance = MU / (2 * np.pi) * (solution[-2] - solution[-1])
    cumulative = np.r_[0.0, -np.cumsum(solution[n:-2])]
    if abs(cumulative[-1] - 1) > 1e-10 or not np.all(np.diff(cumulative) > 0):
        raise ArithmeticError("Invalid conductor charges from reference pulses")
    return float(inductance), ground, cumulative


def _rectangle_field(x, y, tiles):
    """Integrate 1/r over each source tile at all requested observation points."""

    def primitive(u, v):
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(u == 0, 0.0, u * np.arcsinh(v / abs(u))) + np.where(
                v == 0, 0.0, v * np.arcsinh(u / abs(v))
            )

    a, b, c, d = tiles.T
    u = x[:, None] - a
    v = y[:, None] - c
    w = x[:, None] - b
    z = y[:, None] - d
    return primitive(u, v) - primitive(w, v) - primitive(u, z) + primitive(w, z)


def _tiles(x, y):
    a, b = np.meshgrid(x[:-1], y[:-1])
    c, d = np.meshgrid(x[1:], y[1:])
    return np.column_stack([v.ravel() for v in (a, c, b, d)])


def aperture_collocation(g, n, background):
    """Solve for surface sources on the slot AND outside both plane edges.

    |D|^-1 has free-space kernel 1/(2 pi r). Symmetry about x=0 halves
    the dense system. This checks the frozen-trace auxiliary problem only.
    """
    _, line, current = background
    hole = g.aperture
    a, b = hole.along_mm / 2, hole.across_mm / 2
    lower, upper = hole.offset_mm - b, hole.offset_mm + b
    x = a * np.sin(np.linspace(0, np.pi / 2, n + 1))
    y = np.r_[_cheby(lower, 0, 2 * n)[:-1], _cheby(0, upper, 2 * n)]
    inner = _tiles(x, y)
    # Exterior patches approximate the zero stream beyond the finite return strip.
    length = 3 * (g.negative_mm + g.positive_mm)
    radial = length * (np.arange(n + 1) / n) ** 2
    outer_x = length * (np.arange(n + 1) / n) ** 1.6
    tiles = np.concatenate(
        [inner, _tiles(outer_x, -g.negative_mm - radial[::-1]), _tiles(outer_x, g.positive_mm + radial)]
    )
    x0, x1, y0, y1 = tiles.T
    area = (x1 - x0) * (y1 - y0)
    x, y = (x0 + x1) / 2, (y0 + y1) / 2
    inside = np.arange(len(tiles)) < len(inner)
    green = np.empty((len(tiles), len(tiles)))
    for i in range(0, len(tiles), 96):
        q = slice(i, i + 96)
        green[q] = (_rectangle_field(x[q], y[q], tiles) + _rectangle_field(-x[q], y[q], tiles)) / (
            2 * np.pi
        )
    target = np.where(inside, np.interp(y, line, current), 0.0)
    matrix = np.block([[green, inside[:, None]], [np.atleast_2d(inside * area), np.zeros((1, 1))]])
    rhs = np.r_[target, 0.0]
    sol = solve(matrix, rhs)
    residual = float(np.max(abs(matrix @ sol - rhs)))
    excess = MU * ((sol[:-1] * area) @ target)
    if residual > 1e-8 or excess <= 0:
        raise ArithmeticError("Aperture collocation failed")
    return {
        "n": n,
        "panels": len(tiles),
        "frozen_trace_nh": float(excess),
        "negative_fraction": float(sol[-1]),
        "residual": residual,
    }


def cylinder_collocation(g, n):
    """Logarithmic line sources *inside* each circle. Independently sample potentials."""
    conductors = [g.signal, *g.returns]
    z = np.array([complex(r.x_mm, r.y_mm) for r in conductors])
    r = np.array([v.radius_mm for v in conductors])
    angles = np.arange(n) * 2 * np.pi / n

    def samples(scale, phase):
        return (z[:, None] + scale * r[:, None] * np.exp(1j * (angles + phase))).ravel()

    src = samples(0.72, 0.15 / n)
    field = -np.log(abs(samples(1, 0)[:, None] - src))
    signal = np.arange(len(src)) < n
    total = np.array([signal, ~signal], float)
    kernel = np.block([[field, -total.T], [total, np.zeros((2, 2))]])
    sol = solve(kernel, np.r_[np.zeros(len(src)), 1.0, -1.0])
    check = -np.log(abs(samples(1, np.pi / n)[:, None] - src)) @ sol[:-2]
    change = max(abs(check - total.T @ sol[-2:])) / (sol[-2] - sol[-1])
    l_section = MU * g.height_mm / (2 * np.pi) * (sol[-2] - sol[-1])
    split = -sol[:-2].reshape(len(z), n).sum(axis=1)[1:]
    return {
        "n": n,
        "section_nh": float(l_section),
        "return_fractions": split.tolist(),
        "surface_relative": float(change),
    }


def _job(key):
    spec = load_job(EX / (key + ".json")).geometry
    return spec if isinstance(spec, (Slot, Via)) else extract_board(spec, EX)[0]


def _aperture(key):
    g = _job(key)
    line = reference_line(g)
    base, lp, tail = slot.background(g, line[1][1:-1])
    panel = [aperture_collocation(g, n, line) for n in (6, 10, 16)]
    trials = []
    for n in (6, 12, 20):
        response = slot.solve_level(g, n)
        frozen = slot.solve_level(g, n, frozen_trace=True)
        trials.append(
            {
                "order": n,
                "frozen_trace_nh": frozen["excess_nh"],
                "negative_fraction": frozen["negative_fraction"],
                "mobile_trace_nh": response["excess_nh"],
                "mobile_negative_fraction": response["negative_fraction"],
                "energy_decrease_nh": frozen["excess_nh"] - response["excess_nh"],
            }
        )
    return {
        "straight": {
            "pulse_nh_per_mm": line[0],
            "spectral_nh_per_mm": lp,
            "charge_tail": tail,
            "max_fraction_difference": float(np.max(abs(line[2][1:-1] - base))),
        },
        "collocation": panel,
        "stream": trials,
        "relative_difference_frozen": trials[-1]["frozen_trace_nh"] / panel[-1]["frozen_trace_nh"] - 1,
        "fraction_difference_frozen": trials[-1]["negative_fraction"] - panel[-1]["negative_fraction"],
    }


def _barrel(key):
    g = _job(key)
    reference = [cylinder_collocation(g, n) for n in (16, 32, 64)]
    result = barrels.solve_level(g, 10)
    current = np.array([result["return_fractions"][v.id] for v in g.returns])
    return {
        "collocation": reference,
        "fourier": result,
        "relative_difference": result["section_nh"] / reference[-1]["section_nh"] - 1,
        "max_fraction_difference": float(abs(current - reference[-1]["return_fractions"]).max()),
    }


def _bipolar():
    # Unequal radii, non-axial placements and difficult but separated boundaries.
    rows = []
    for r1, r2, d, h in [
        (0.17, 0.17, 1, 1),
        (0.14, 0.21, 0.68, 1.3),
        (0.08, 0.16, 0.41, 0.72),
        (0.18, 0.18, 0.45, 0.8),
        (0.23, 0.16, 1.05, 0.6),
    ]:
        v = Via(
            kind="via",
            height_mm=h,
            signal=Barrel(id="signal", x_mm=0, y_mm=0, radius_mm=r1),
            returns=[Barrel(id="return", x_mm=0.6 * d, y_mm=0.8 * d, radius_mm=r2)],
        )
        exact = MU * h / (2 * np.pi) * np.arccosh((d * d - r1 * r1 - r2 * r2) / (2 * r1 * r2))
        trial = [barrels.solve_level(v, n)["section_nh"] for n in (6, 10, 18)]
        rows.append(
            {
                "geometry": v.model_dump(),
                "exact_nh": float(exact),
                "orders": [6, 10, 18],
                "section_nh": trial,
                "relative_differences": [float(t / exact - 1) for t in trial],
            }
        )
    return rows


def evaluate():
    return {
        "format": "pcbphys.loop.independent/1",
        "code_sha256": loop_code_hash(),
        "processor_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "hardware_validation": "not_established",
        "assumption": "The panel reference holds the signal distribution fixed. No bounds.",
        "slots": {key: _aperture(key) for key in ("slot", "slot-short", "slot-offset")},
        "barrels": {
            key: _barrel(key) for key in ("via-far", "via-near", "via-double", "via-skew", "via-ring")
        },
        "bipolar": _bipolar(),
    }


if __name__ == "__main__":
    value = evaluate()
    out = ROOT / "artifacts/loop/reference/independent.json"
    out.parent.mkdir(exist_ok=True, parents=True)
    out.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(out)
