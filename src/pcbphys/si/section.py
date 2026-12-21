"""Quasi-static capacitance of a trace or lateral mirror pair on ideal references.

The x direction uses edge-graded quadratic finite elements. Each horizontal
layer is uniform in y, so its discrete x modes propagate analytically in y.
Only potentials at the upper and lower faces of the conductor are unknown.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from numbers import Integral, Real

import numpy as np
from scipy.constants import epsilon_0
from scipy.linalg import block_diag, cholesky, solve, solve_triangular, svd

from ..core import current


@dataclass(frozen=True)
class Section:
    """Maxwell capacitances in F/m. The third matrix is the substrate energy
    contribution at the loaded electrostatic solution, not C minus C0.
    """

    c0_f_m: np.ndarray
    c_f_m: np.ndarray
    csub_f_m: np.ndarray
    diagnostics: dict


def _graded(length: float, knee: float, n: int) -> np.ndarray:
    """Start at a copper edge. Resolve its integrable field singularity."""
    # Do not append a roundoff-sized geometric tail to an almost exact knee.
    # Such a sliver destroys the SVD's long-wavelength modes even when the
    # energy residual is tiny. Keep the actual endpoint, not a rounded width.
    if length - knee <= 1e-8:
        knee = length
    near = knee * (np.arange(n + 1) / n) ** 4
    if length <= knee:
        return near
    intervals = max(1, math.ceil(n * math.log2(length / knee) / 4))
    return np.r_[near, np.geomspace(knee, length, intervals + 1)[1:]]


def _grid(w: float, gap: float | None, n: int, extent: float) -> tuple[np.ndarray, int, int]:
    # Half domain only. The conductor edges are element boundaries.
    outer = min(w / 2, 1.0)
    right = _graded(w / 2, outer, n)
    tail = _graded(extent, outer, n)
    if gap is None:
        edges = np.r_[w / 2 - right[::-1], w / 2 + tail[1:]]
        return edges, 0, right.size - 1
    a = gap / 2
    inner = min(a, w / 2, 1.0)
    left = _graded(a, inner, n)
    middle = _graded(w / 2, inner, n)
    edges = np.r_[
        a - left[::-1],
        a + middle[1:],
        a + w - right[-2::-1],
        a + w + tail[1:],
    ]
    return edges, left.size - 1, edges.size - tail.size


def _nodes(edges: np.ndarray) -> np.ndarray:
    points = np.empty(2 * edges.size - 1)
    points[::2] = edges
    points[1::2] = (edges[1:] + edges[:-1]) / 2
    return points


@dataclass(frozen=True)
class _Modes:
    k: np.ndarray
    dual: np.ndarray

    def admittance(self, height: float, *, grounded: bool) -> np.ndarray:
        """Dirichlet-to-Neumann map of a slab with prescribed face potential."""
        z = self.k * height
        if grounded:
            # The zero spatial frequency is a parallel-plate field.
            factor = np.divide(self.k, np.tanh(z), out=np.full_like(z, 1 / height), where=z != 0)
        else:
            factor = self.k * np.tanh(z)
        mat = (self.dual * factor) @ self.dual.T
        return (mat + mat.T) * 0.5

    def grounded_stack(self, plies):
        """Plies run outward from the trace. Transfer a grounded modal load inward."""
        height, er = plies[-1]
        z = self.k * height
        factor = er * np.divide(self.k, np.tanh(z), out=np.full_like(z, 1 / height), where=z != 0)
        for height, er in reversed(plies[:-1]):
            # Divide the usual slab recursion by eps*k. tanh(kh)/k -> h at k=0.
            t = np.tanh(self.k * height)
            ratio = np.divide(t, self.k, out=np.full_like(t, height), where=self.k != 0)
            factor = (factor + er * self.k * t) / (1 + factor * ratio / er)
        mat = (self.dual * factor) @ self.dual.T
        return (mat + mat.T) * 0.5


def _modes(edges: np.ndarray, left: bool, right: bool) -> _Modes:
    """P2 mass matrix M and exact derivative factor D with K=D.T@D.

    An SVD of D L^-T (M=L L.T) avoids squaring the spectral condition
    number on the strongly graded grid. L times the right singular vectors
    are the mass-weighted modes. A free/free strip has one exact zero mode.
    """
    widths = np.diff(edges)
    count = 2 * widths.size + 1
    mass = np.zeros((count, count))
    derivative = np.zeros((count - 1, count))
    i = np.arange(0, count - 1, 2)
    m = np.array([[4, 2, -1], [2, 16, 2], [-1, 2, 4]]) / 30
    d = np.array([[-1, 0, 1], [2, -4, 2]]) / np.array([[1], [math.sqrt(3)]])
    for a in range(3):
        for b in range(3):
            mass[i + a, i + b] += widths * m[a, b]
        for b in range(2):
            derivative[i + b, i + a] = d[b, a] / np.sqrt(widths)
    active = slice(int(left), count - int(right))
    lower = cholesky(mass[active, active], lower=True, check_finite=False)
    gradient = solve_triangular(lower, derivative[:, active].T, lower=True, check_finite=False).T
    _, k, vt = svd(gradient, check_finite=False)
    if not (left or right):
        k = np.r_[k, 0.0]
    return _Modes(k, lower @ vt.T)


@dataclass(frozen=True)
class _Gap:
    even: np.ndarray
    odd: np.ndarray
    baseline: np.ndarray
    energy: float


def _gap(
    edges: np.ndarray, start: int, stop: int, t: float, odd: bool, strip: bool, rail: int | None = None
) -> _Gap:
    """Rectangles adjacent to vertical copper walls, with q=0 at each wall
    after subtracting the baseline. Odd x excitation adds a linear potential
    between the symmetry ground and inner wall. Even/odd here refer to y.
    """
    coords = _nodes(edges)
    free = coords.size - (2 * (stop - start) + 1) - int(odd)
    if rail is not None:
        free -= coords.size - 2 * rail
    if t == 0:
        return _Gap(np.zeros((free, free)), np.zeros((free, free)), np.ones(free), 0.0)
    regions = []
    baseline = np.ones(free)
    energy = 0.0
    if start:
        regions.append(_modes(edges[: start + 1], left=odd, right=True))
        if odd:
            a = edges[start]
            baseline[: 2 * start - 1] = coords[1 : 2 * start] / a
            energy = (t / 2 if strip else t) / a
    if rail is None:
        regions.append(_modes(edges[stop:], left=True, right=False))
    else:
        # Lift the potential between 1 V and 0 V vertical copper walls.
        # The homogeneous correction vanishes on BOTH walls. The linear lift
        # contributes its own Dirichlet energy, including in the vacuum solve.
        slot = edges[stop : rail + 1]
        distance = slot[-1] - slot[0]
        count = 2 * (rail - stop) - 1
        baseline[-count:] = (slot[-1] - coords[2 * stop + 1 : 2 * rail]) / distance
        energy += (t / 2 if strip else t) / distance
        regions.append(_modes(slot, left=True, right=True))
    even_y = block_diag(*(m.admittance(t / 2, grounded=False) for m in regions))
    odd_y = (
        np.zeros_like(even_y)
        if strip
        else block_diag(*(m.admittance(t / 2, grounded=True) for m in regions))
    )
    return _Gap(even_y, odd_y, baseline, energy)


def _field(
    bottom: np.ndarray,
    top: np.ndarray,
    gap: _Gap,
    trace: np.ndarray,
    t: float,
    strip: bool,
    rail: int | None = None,
) -> tuple[float, float, dict]:
    """Minimize the energy over unconstrained face nodes for a unit excitation."""
    free = ~trace
    if rail is not None:
        # Both faces of the coplanar ground are prescribed zero Dirichlet
        # nodes. Keep the full slab maps above and below the grounded metal.
        free[rail:] = False
    idx = np.ix_(free, free)
    total = bottom + top
    scale = 1 if strip else 2
    mean = trace.astype(float)
    delta = np.zeros_like(mean)
    h = total[idx] + scale * gap.even
    rhs = scale * (gap.even @ gap.baseline) - (total @ mean)[free]
    if t > 0 and not strip:
        # Unknowns are the mean face potential and half-difference divided
        # by sqrt(t). Scaling keeps the thin-gap limit well conditioned.
        cross = math.sqrt(t) * (bottom - top)
        odd_y = t * (total[idx] + 2 * gap.odd)
        h = np.block([[h, cross[idx]], [cross[idx], odd_y]])
        rhs = np.r_[rhs, -(cross @ mean)[free]]
        p, d = np.split(solve(h, rhs, assume_a="pos", check_finite=False), 2)
        mean[free], delta[free] = p, math.sqrt(t) * d
    else:
        mean[free] = solve(h, rhs, assume_a="pos", check_finite=False)

    low, high = mean + delta, mean - delta
    displaced = mean[free] - gap.baseline
    q_low, q_high = bottom @ low, top @ high
    q_gap = scale * (gap.even @ displaced)
    q_odd = scale * (gap.odd @ delta[free])
    sub = low @ q_low
    cap = sub + high @ q_high + displaced @ q_gap + delta[free] @ q_odd + gap.energy
    # Differentiate the minimized energy wrt electrode and reference voltages,
    # retaining side-wall charge and the odd-mode symmetry plane.
    charge = (q_low + q_high)[trace].sum() - gap.baseline @ q_gap + gap.energy
    ground = -(q_low + q_high).sum() - (1 - gap.baseline) @ q_gap - gap.energy
    if rail is not None:
        ground += (q_low[rail:] + q_high[rail:]).sum()
    residual = np.max(np.abs((q_low + q_high)[free] + q_gap))
    if t > 0 and not strip:
        residual = max(residual, np.max(np.abs((q_low - q_high)[free] + q_odd)))
    if not np.isfinite(cap) or not 0 < sub <= cap:
        raise ArithmeticError("Invalid electrostatic energy")
    checks = {
        "charge_balance_rel": float(abs(charge + ground) / cap),
        "energy_charge_rel": float(abs(charge - cap) / cap),
        "interface_residual_rel": float(residual / cap),
    }
    if not all(0 <= value < 1e-7 for value in checks.values()):
        raise ArithmeticError(f"Cross-section charge or field residual is too large: {checks}")
    return float(cap), float(cap if strip else sub), checks


def _maxwell(values: list[float]) -> np.ndarray:
    if len(values) == 1:
        return np.array([values])
    even, odd = values
    return np.array([[even + odd, even - odd], [even - odd, even + odd]]) * 0.5


def extract(
    *,
    kind: str,
    width_mm: float,
    gap_mm: float | None,
    height_mm: float,
    thickness_mm: float,
    er: float,
    resolution: int = 12,
    extent: float = 18.0,
    lower_plies: tuple[tuple[float, float], ...] = (),
    upper_plies: tuple[tuple[float, float], ...] = (),
    side_er: float | None = None,
    coplanar_gap_mm: float | None = None,
) -> Section:
    """Compute static C0, C and substrate energy for a single line or equal pair.

    Height is the lower gap. If no upper plies are provided a stripline
    mirrors its lower stack. List plies from the copper outward. Gap is the
    edge-to-edge distance. Insulated walls are extent * min_gap away from
    the outer copper edges, using the smaller vertical gap. One solve does not
    certify resolution, truncation error, or the physical model. A coplanar
    gap places mirrored grounded rails outside the signal(s), same copper
    thickness, measured from the outer trace edges to the inner ground edges.
    """
    core = current()
    return _compute(
        None if core is None else core.field,
        kind=kind,
        width_mm=width_mm,
        gap_mm=gap_mm,
        height_mm=height_mm,
        thickness_mm=thickness_mm,
        er=er,
        resolution=resolution,
        extent=extent,
        lower_plies=lower_plies,
        upper_plies=upper_plies,
        side_er=side_er,
        coplanar_gap_mm=coplanar_gap_mm,
    )


def _compute(
    kernel,
    *,
    kind,
    width_mm,
    gap_mm,
    height_mm,
    thickness_mm,
    er,
    resolution=12,
    extent=18.0,
    lower_plies=(),
    upper_plies=(),
    side_er=None,
    coplanar_gap_mm=None,
) -> Section:
    """Common physical validation for the reference and native field operators."""
    if kind not in ("microstrip", "stripline"):
        raise ValueError("Expected microstrip or stripline")
    if isinstance(resolution, bool) or not isinstance(resolution, Integral) or not 4 <= resolution <= 48:
        raise ValueError("resolution must be an integer from 4 to 48")
    values = [width_mm, height_mm, thickness_mm, er, extent]
    if gap_mm is not None:
        values.append(gap_mm)
    if coplanar_gap_mm is not None:
        values.append(coplanar_gap_mm)
    if any(isinstance(v, bool) or not isinstance(v, Real) or not math.isfinite(v) for v in values):
        raise ValueError("Cross-section parameters must be finite real numbers")
    if not (height_mm > 0 and 1 <= er <= 30 and 6 <= extent <= 96):
        raise ValueError("Expected positive height, 1 <= er <= 30 and 6 <= extent <= 96")
    if kind == "microstrip" and (upper_plies or side_er is not None):
        raise ValueError("Microstrip requires air at top and sides")
    lower = tuple(lower_plies) or ((height_mm, er),)
    upper = (tuple(upper_plies) or lower) if kind == "stripline" else ()
    if any(
        isinstance(v, bool) or not isinstance(v, Real) or not math.isfinite(v)
        for ply in lower + upper
        for v in ply
    ) or any(h <= 0 or not 1 <= e <= 30 for h, e in lower + upper):
        raise ValueError("Invalid layer thickness or permittivity")
    if abs(sum(h for h, _ in lower) - height_mm) > 1e-10 or lower[0][1] != er:
        raise ValueError("Inconsistent lower gap")
    if upper and thickness_mm and lower[0][1] != upper[0][1] and side_er is None:
        raise ValueError("Missing permittivity in the conductor gap")
    wall = (er if side_er is None else side_er) if upper else 1.0
    if isinstance(wall, bool) or not isinstance(wall, Real) or not 1 <= wall <= 30:
        raise ValueError("Invalid side permittivity")
    top_height = sum(h for h, _ in upper)
    if upper and max(height_mm, top_height) > 30 * min(height_mm, top_height):
        raise ValueError("Unsupported dielectric height ratio")
    unit = min(height_mm, top_height or height_mm)
    w = float(width_mm) / unit
    t = float(thickness_mm) / unit
    g = None if gap_mm is None else float(gap_mm) / unit
    if not (0.03 <= w <= 30 and (g is None or 0.03 <= g <= 30) and 0 <= t <= 1):
        raise ValueError("Expected width/height, gap/height in [0.03, 30], thickness/height in [0, 1]")
    if 0 < t < 1e-10:
        raise ValueError("Use an explicit zero thickness for an ideal sheet")
    n = int(resolution)
    if coplanar_gap_mm is not None and not 0.03 <= coplanar_gap_mm / unit <= 1000:
        raise ValueError("Expected coplanar gap/height in [0.03, 1000]")
    # The native symmetric ABI has no grounded rail argument.
    if kernel is not None and coplanar_gap_mm is None:
        return kernel.symmetric(width_mm, gap_mm, height_mm, thickness_mm, lower, upper, wall, n, extent)
    # The half-height symmetry reduction only applies to homogeneous symmetric stripline.
    strip = bool(upper) and lower == upper and all(e == er for _, e in lower) and wall == er
    layered = not strip and (bool(upper) or len(lower) > 1)
    edges, first, last = _grid(w, g, n, float(extent))
    rail = None
    if coplanar_gap_mm is not None:
        distance = float(coplanar_gap_mm) / unit
        knee = min(w / 2, distance / 2, 1.0)
        half = _graded(distance / 2, knee, n)
        slot = np.r_[half, distance - half[-2::-1]]
        rail = last + slot.size - 1
        edges = np.r_[
            edges[: last + 1],
            edges[last] + slot[1:],
            edges[last] + distance + _graded(float(extent), knee, n)[1:],
        ]
    if not np.all(np.diff(edges) > 0):
        raise ArithmeticError("Unresolved horizontal mesh")
    trace = np.zeros(2 * edges.size - 1, dtype=bool)
    trace[2 * first : 2 * last + 1] = True
    factor = epsilon_0 * (2 if strip else 1) * (2 if g is None else 1)
    vacuum, loaded, substrate = [], [], []
    quality = []
    for odd in [False] if g is None else [False, True]:
        modes = _modes(edges, left=odd, right=False)
        bottom = modes.admittance(height_mm / unit, grounded=True)
        top = (
            np.zeros_like(bottom)
            if strip
            else modes.admittance(top_height / unit if upper else float(extent), grounded=bool(upper))
        )
        gap = _gap(edges, first, last, t, odd, strip, rail)
        rail_node = None if rail is None else 2 * rail - int(odd)
        signal = trace[int(odd) :]
        c0, part, q0 = _field(bottom, top, gap, signal, t, strip, rail_node)
        quality.append(q0)
        if layered:
            lower_y = modes.grounded_stack([(h / unit, e) for h, e in lower])
            upper_y = modes.grounded_stack([(h / unit, e) for h, e in upper]) if upper else top
            scaled = _Gap(gap.even * wall, gap.odd * wall, gap.baseline, gap.energy * wall)
            cap, sub, q = _field(lower_y, upper_y, scaled, signal, t, False, rail_node)
            if upper:
                # All dielectrics share a common fractional loss law if broadband is requested.
                sub = cap
            quality.append(q)
        elif strip or er == 1:
            cap, sub = c0 * er, part * er
        else:
            cap, sub, q = _field(er * bottom, top, gap, signal, t, strip, rail_node)
            quality.append(q)
        vacuum.append(c0 * factor)
        loaded.append(cap * factor)
        substrate.append(sub * factor)
    return Section(
        _maxwell(vacuum),
        _maxwell(loaded),
        _maxwell(substrate),
        {
            "method": "graded_p2_laminated_dtn" if layered else "graded_p2_layer_dtn",
            "resolution": n,
            "extent_h": float(extent),
            "half_section_x_nodes": int(trace.size),
            **(
                {
                    "boundary": "grounded_coplanar",
                    "coplanar_gap_mm": float(coplanar_gap_mm),
                    "field_backend": "python_p2",
                }
                if rail is not None
                else {}
            ),
            **{key: max(row[key] for row in quality) for key in quality[0]},
        },
    )
