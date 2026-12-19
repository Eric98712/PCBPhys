"""Independent finite-volume, full-width transmission-line and optional AC circuit references.

Run from a source checkout with PYTHONPATH=src or after installing PCBPhys.
The comparison imports only public PDN entry points. No continuous cavity
eigenvalues, modal weights or network routines are reused here.
"""

from __future__ import annotations

import argparse
import ctypes as ct
import hashlib
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import scipy
from scipy.constants import epsilon_0, mu_0
from scipy.fft import dct
from scipy.optimize import minimize_scalar
from scipy.sparse import coo_matrix, csc_matrix, diags
from scipy.sparse.linalg import splu

ROOT = Path(__file__).resolve().parents[2]
JOBS = ROOT / "examples/pdn"
OUT = ROOT / "artifacts/pdn/reference.json"
LEVELS_MM = (0.4, 0.2, 0.1, 0.05)
ANCHORS = {
    "budget": [1e4, 1e5, 5e5, 1e6, 2e6, 3e6],
    "shared": [1e4, 1e5, 1e6, 5e6, 10e6, 12e6, 13e6, 13.1e6, 14e6, 20e6, 25e6, 30e6],
    "cavity": [1e8, 3e8, 5e8, 7e8, 7.4e8, 7.45e8, 7.5e8, 8e8, 9e8, 1.1e9],
}
PEAK_BANDS = {"shared": (7e6, 20e6), "cavity": (6.8e8, 8.1e8)}


@dataclass(frozen=True)
class Material:
    """At one frequency, a series sheet in ohms/square and a shunt in S/m²."""

    r: float
    l: float
    c: float
    g: float
    omega: float

    @property
    def series(self):
        return complex(self.r, self.omega * self.l)

    @property
    def parallel(self):
        return complex(self.g, self.omega * self.c)


def material(plane, frequency):
    """Surface impedance from the real and imaginary parts of coth((1+j)t/delta)."""
    w = math.tau * frequency
    rho = plane.rho_ohm_m
    depth = math.sqrt(2 * rho / (w * mu_0))
    gap = plane.dielectric_mm / 1000
    c = epsilon_0 * plane.er / gap
    r = 0.0
    l = mu_0 * gap
    for um in plane.copper_um:
        # Multiplication by exp(-u) keeps the hyperbolic functions bounded.
        u = 2 * um * 1e-6 / depth
        attenuation = math.exp(-u)
        denom = math.expm1(-u) ** 2 + 4 * attenuation * math.sin(u / 2) ** 2
        scale = (rho / depth) / denom
        first = -math.expm1(-2 * u)
        second = 2 * attenuation * math.sin(u)
        r += scale * (first + second)
        l += scale * (first - second) / w
    return Material(r, l, c, c * w * plane.tan_delta, w)


def loads(job, frequency):
    """Shunt admittances in the input port order, each branch built from SI units."""
    w = math.tau * frequency
    y = np.zeros(len(job.ports), complex)
    names = [p.id for p in job.ports]
    for branch in job.shunts:
        reactance = branch.l_nh * 1e-9 * w
        if branch.kind == "decap":
            reactance -= 1e9 / (w * branch.c_nf)
        y[names.index(branch.port)] += 1 / complex(branch.r_mohm / 1000, reactance)
    return y


def connect(open_z, branch_y):
    """Solve for the *remaining* currents injected into the plane by the external ports."""
    n = len(open_z)
    net_current = np.linalg.solve(np.eye(n) + np.diag(branch_y) @ open_z, np.eye(n))
    return open_z @ net_current


def _fractions(job, axis, count):
    """Fraction of each port's uniform current deposited in each finite volume."""
    plane = job.plane
    nodes = np.linspace(0, plane.size_mm[axis], count + 1)
    parts = []
    for port in job.ports:
        centre = port.at_mm[axis] - plane.origin_mm[axis]
        width = port.size_mm[axis]
        low = np.maximum(nodes[:-1], centre - width / 2)
        high = np.minimum(nodes[1:], centre + width / 2)
        parts.append(np.maximum(high - low, 0) / width)
    result = np.array(parts)
    if not np.allclose(np.sum(result, axis=1), 1, rtol=0, atol=1e-11):
        raise ArithmeticError("Finite-volume port deposit lost charge")
    return result


class Mesh:
    """Open-boundary rectangular finite-volume graph; one voltage per cell centre."""

    def __init__(self, job, nx, ny):
        self.job = job
        self.nx = nx
        self.ny = ny
        self.dx, self.dy = job.plane.size_mm[0] / nx / 1000, job.plane.size_mm[1] / ny / 1000
        self.px = _fractions(job, 0, nx)
        self.py = _fractions(job, 1, ny)
        ix, iy = self.ij = np.triu_indices(len(job.ports))
        # Discrete eigenvectors diagonalize the *cell circuit* with end
        # nodes having one neighbour. The zero-frequency spatial mode is retained.
        u = dct(self.px, type=2, norm="ortho", axis=1)
        v = dct(self.py, type=2, norm="ortho", axis=1)
        self.ux = u[ix] * u[iy]
        self.vy = v[ix] * v[iy]
        ex = 4 * (self.dy / self.dx) * np.sin(math.pi * np.arange(nx) / (2 * nx)) ** 2
        ey = 4 * (self.dx / self.dy) * np.sin(math.pi * np.arange(ny) / (2 * ny)) ** 2
        self.eigenvalue = ex[:, None] + ey[None, :]

    @classmethod
    def step(cls, job, pitch_mm):
        return cls(job, *(round(d / pitch_mm) for d in job.plane.size_mm))

    def electrode(self):
        return np.einsum("pi,pj->ijp", self.px, self.py).reshape(self.nx * self.ny, -1)

    def dct(self, frequency):
        m = material(self.job.plane, frequency)
        # Resolvent is evaluated at every eigenvalue, without a tail expansion.
        mode = m.series / (self.eigenvalue + m.series * m.parallel * self.dx * self.dy)
        z = np.empty((len(self.job.ports), len(self.job.ports)), complex)
        # Evaluate just the required diagonal of ux @ mode @ vy.T.
        z[self.ij] = np.sum((self.ux @ mode) * self.vy, axis=1)
        z[self.ij[::-1]] = z[self.ij]
        return connect(z, loads(self.job, frequency))

    def links(self):
        for x in range(self.nx):
            for y in range(self.ny):
                here = x * self.ny + y
                if x + 1 < self.nx:
                    yield here, here + self.ny, self.dx / self.dy
                if y + 1 < self.ny:
                    yield here, here + 1, self.dy / self.dx

    def nodal(self, frequency):
        """Direct KCL stamp of every finite-volume branch; includes loads in the sparse matrix."""
        nodes = self.nx * self.ny
        if nodes > 16384:
            raise ValueError("Direct nodal check is reserved for small reference circuits")
        m = material(self.job.plane, frequency)
        rows, cols, data = [], [], []
        for left, right, squares in self.links():
            rows.extend((left, right, left, right))
            cols.extend((left, right, right, left))
            y = 1 / (squares * m.series)
            data.extend((y, y, -y, -y))
        laplacian = coo_matrix((data, (rows, cols)), shape=(nodes, nodes)).tocsc()
        shunt = diags(np.full(nodes, m.parallel * self.dx * self.dy))
        b = self.electrode()
        weights = csc_matrix(b)
        assembly = laplacian + shunt + weights @ diags(loads(self.job, frequency)) @ weights.T
        v = splu(assembly.tocsc()).solve(b.astype(complex))
        return b.T @ v


def _sinhc(x):
    return np.sinh(x) / x


def _self_term(x):
    """Stable (sinh(x) - x)/x**2 for a distributed drive and observation on one interval."""
    if abs(x) < 0.1:
        return x * (1 / 6 + x**2 * (1 / 120 + x**2 * (1 / 5040 + x**2 / 362880)))
    return (np.sinh(x) - x) / x**2


def stripe_exact(job, frequency):
    """Green function for an open-ended 1-D transmission line, integrated over each stripe."""
    board = job.plane
    length, width = np.array(board.size_mm) * 1e-3
    if any(p.size_mm[1] != board.size_mm[1] for p in job.ports):
        raise ValueError("The analytic check needs full-width port stripes")
    m = material(board, frequency)
    gamma = np.sqrt(m.series * m.parallel)
    z0 = (m.series / width) / gamma
    x = np.array([p.at_mm[0] - board.origin_mm[0] for p in job.ports]) * 1e-3
    extent = np.array([p.size_mm[0] for p in job.ports]) * 1e-3
    lo, hi = np.minimum.outer(x, x), np.maximum.outer(x, x)
    factor = _sinhc(gamma * extent / 2)
    pair = np.cosh(gamma * lo) * np.cosh(gamma * (length - hi)) / np.sinh(gamma * length)
    pair *= np.outer(factor, factor)
    pair -= np.diag([_self_term(gamma * u) for u in extent])
    return connect(z0 * pair, loads(job, frequency))


def stripes(job, *, loaded=False):
    """Asymmetric, unequal stripes including both edge contacts. No centre-point shortcuts."""
    base = job.model_dump()
    plane = base["plane"]
    plane.update(origin_mm=[-33.0, 71.0], size_mm=[80.0, 18.0], copper_um=[17.5, 42.0])
    base["sweep"].update(start_hz=1e5, stop_hz=1.1e9)
    base["ports"] = [
        {"id": name, "at_mm": [x - 33, 80.0], "size_mm": [w, 18.0]}
        for name, x, w in (("P1", 5, 10), ("P2", 43, 7), ("P3", 73, 14))
    ]
    base["probes"] = [{"id": "test", "drive": "P1", "observe": "P3", "target_mohm": 100}]
    base["shunts"] = []
    if loaded:
        base["shunts"] = [
            {"id": "RL", "kind": "source", "port": "P1", "r_mohm": 30, "l_nh": 0.6, "source": "fixture"},
            {
                "id": "RLC",
                "kind": "decap",
                "port": "P2",
                "r_mohm": 18,
                "l_nh": 0.39,
                "c_nf": 33,
                "source": "fixture",
            },
        ]
    return type(job).model_validate(base)


def spice_deck(mesh: Mesh, frequency: float, drive: int) -> str:
    """Frequency-by-frequency physical R/L/G/C netlist with area transformers."""
    m = material(mesh.job.plane, frequency)
    b = mesh.electrode()
    lines = ["PCBPhys finite-volume AC check", ".options reltol=1e-10 abstol=1e-14"]
    for index, (left, right, squares) in enumerate(mesh.links()):
        lines.append(f"Rz{index} g{left} link{index} {m.r * squares:.17g}")
        lines.append(f"Lz{index} link{index} g{right} {m.l * squares:.17g}")
    area = mesh.dx * mesh.dy
    for k, weight in enumerate(b[:, drive]):
        lines.append(f"Csh{k} g{k} 0 {m.c * area:.17g}")
        if m.g:
            lines.append(f"Rsh{k} g{k} 0 {1 / (m.g * area):.17g}")
        if weight:
            lines.append(f"Iin{k} 0 g{k} AC {weight:.17g}")
    names = [p.id for p in mesh.job.ports]
    for j, part in enumerate(mesh.job.shunts):
        # A lossless ideal area transformer for each shunt. Series voltage
        # sources sum the weighted voltages; controlled currents distribute
        # the same branch current back to the cells with the same weights.
        previous = "0"
        column = names.index(part.port)
        for k in np.flatnonzero(b[:, column]):
            weight = b[k, column]
            lines.append(f"Eavg{j}_{k} mid{j}_{k} {previous} g{k} 0 {weight:.17g}")
            lines.append(f"Fdraw{j}_{k} g{k} 0 Vsense{j} {weight:.17g}")
            previous = f"mid{j}_{k}"
        elements = [("R", part.r_mohm * 1e-3)]
        if part.l_nh:
            elements.append(("L", part.l_nh * 1e-9))
        if part.c_nf:
            elements.append(("C", part.c_nf * 1e-9))
        for kind, value in elements:
            output = f"part{kind}{j}"
            lines.append(f"{kind}term{j} {previous} {output} {value:.17g}")
            previous = output
        lines.append(f"Vsense{j} {previous} 0 0")
    # Open boards with a lossless dielectric need a DC path for ngspice.
    if not m.g and not any(v.kind == "source" for v in mesh.job.shunts):
        lines.append("Rdc g0 0 1e15")
    lines.extend((f".ac lin 1 {frequency:.17g} {frequency:.17g}", ".end"))
    return "\n".join(lines) + "\n"


def spice_values(engine, deck, mesh):
    """Read complex vectors through the same ngspice shared API as the transient checks."""
    lines = [raw.encode("ascii") for raw in deck.splitlines()]
    circuit = (ct.c_char_p * (len(lines) + 1))(*lines, None)
    engine._messages.clear()
    engine._check(engine.lib.ngSpice_Circ(circuit))
    engine._check(engine.lib.ngSpice_Command(b"run"))

    def phasor(name):
        vector = engine.lib.ngGet_Vec_Info(name.encode("ascii"))
        if not vector or not vector.contents.complex or vector.contents.length != 1:
            raise RuntimeError(f"Expected one complex ngspice AC value of {name}")
        payload = ct.cast(vector.contents.complex, ct.POINTER(ct.c_double))
        return complex(payload[0], payload[1])

    try:
        freq = phasor("frequency")
        weights = mesh.electrode()
        v = np.zeros(len(mesh.job.ports), complex)
        for k in np.flatnonzero(weights.any(axis=1)):
            v += weights[k] * phasor(f"v(g{k})")
    finally:
        engine._check(engine.lib.ngSpice_Command(b"destroy all"))
        engine._check(engine.lib.ngSpice_Command(b"remcirc"))
    if not np.all(np.isfinite(v)):
        raise ArithmeticError("Non-finite AC voltage")
    return freq, v


def errors(value, reference):
    """Absolute / pointwise relative complex difference and wrapped phase difference."""
    actual, expected = np.asarray(value), np.asarray(reference)
    if (
        actual.shape != expected.shape
        or not np.all(np.isfinite(actual))
        or not np.all(np.isfinite(expected))
    ):
        raise ArithmeticError("Expected equally shaped finite complex samples")
    magnitudes = np.abs(expected)
    if not np.all(magnitudes > 0):
        raise ArithmeticError(
            "The selected reference contains zeros, phase and relative error undefined"
        )
    difference = abs(actual - expected)
    return {
        "samples": int(actual.size),
        "min_reference_abs_ohm": float(np.min(magnitudes)),
        "max_complex_difference_ohm": float(np.max(difference)),
        "max_relative_complex_difference": float(np.max(difference / magnitudes)),
        "max_wrapped_phase_difference_deg": float(np.max(abs(np.angle(actual / expected, deg=True)))),
    }


def peak(mesh, observe, drive, band):
    """Find one *local* maximum in a predeclared single-peak band, independent of solver samples."""
    left, right = band
    result = minimize_scalar(
        lambda f: -abs(mesh.dct(f)[observe, drive]),
        bounds=(left, right),
        method="bounded",
        options={"xatol": 0.05, "maxiter": 100},
    )
    if not result.success or not -result.fun > max(abs(mesh.dct(f)[observe, drive]) for f in band):
        raise ArithmeticError("Unexpected local peak search result")
    return {"frequency_hz": float(result.x), "magnitude_ohm": float(-result.fun)}


def _require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def _check_peak(job, case, values, finest):
    bands = PEAK_BANDS.get(case)
    if not bands:
        return []
    names = [p.id for p in job.ports]
    rows = []
    for p, actual in zip(job.probes, values["probes"], strict=True):
        observe, drive = names.index(p.observe), names.index(p.drive)
        reference = peak(finest, observe, drive, bands)
        df = abs(actual["peak_hz"] / reference["frequency_hz"] - 1)
        dz = abs(actual["peak_mohm"] * 1e-3 / reference["magnitude_ohm"] - 1)
        row = {
            "probe": p.id,
            "drive": p.drive,
            "observe": p.observe,
            "search_bracket_hz": list(bands),
            "pcbphys": {"frequency_hz": actual["peak_hz"], "magnitude_ohm": actual["peak_mohm"] * 1e-3},
            "finite_volume": reference,
            "relative_frequency_difference": df,
            "relative_magnitude_difference": dz,
        }
        _require(df < 1e-3 and dz < 2e-3, f"Peak mismatch in {case} {p.id}")
        rows.append(row)
    return rows


def _reference_case(case):
    from pcbphys.pdn import impedance, load_task, solve

    path = JOBS / f"{case}.pdn"
    job = load_task(path)
    frequencies = ANCHORS[case]
    response = impedance(job, frequencies)
    assessment = solve(job, include_curves=False)
    _require(response.accepted and assessment["status"] == "ok", f"Solver rejected {case}")
    samples, levels = None, []
    for pitch in LEVELS_MM:
        mesh = Mesh.step(job, pitch)
        matrices = np.asarray([mesh.dct(f) for f in frequencies])
        level = {
            "pitch_mm": pitch,
            "cells_xy": [mesh.nx, mesh.ny],
            "solver_vs_mesh": errors(response.z_ohm, matrices),
            "coarser_vs_mesh": None if samples is None else errors(samples, matrices),
        }
        levels.append(level)
        samples = matrices
    final = levels[-1]["solver_vs_mesh"]
    _require(final["max_relative_complex_difference"] < 1e-3, f"Grid mismatch in {case}")
    _require(final["max_wrapped_phase_difference_deg"] < 0.06, f"Phase mismatch in {case}")
    last = levels[-1]["coarser_vs_mesh"]["max_complex_difference_ohm"]
    previous = levels[-2]["coarser_vs_mesh"]["max_complex_difference_ohm"]
    _require(last < previous / 2, f"Last refinement did not contract for {case}")
    names = [p.id for p in job.ports]
    probes = []
    for p in job.probes:
        i, j = names.index(p.observe), names.index(p.drive)
        probes.append(
            {
                "probe": p.id,
                "drive": p.drive,
                "observe": p.observe,
                "solver_vs_finest_mesh": errors(response.z_ohm[:, i, j], samples[:, i, j]),
                "pcbphys_ohm_ri": [[v.real.item(), v.imag.item()] for v in response.z_ohm[:, i, j]],
                "finest_mesh_ohm_ri": [[v.real.item(), v.imag.item()] for v in samples[:, i, j]],
            }
        )
    coarse = Mesh(job, 19, 13)
    explicit = np.asarray([coarse.nodal(f) for f in frequencies])
    discrete = np.asarray([coarse.dct(f) for f in frequencies])
    check = errors(discrete, explicit)
    _require(check["max_relative_complex_difference"] < 1e-7, f"KCL mismatch in {case}")
    return {
        "case": case,
        "task_sha256": assessment["task_sha256"],
        "solver_code_sha256": assessment["code_sha256"],
        "ports": names,
        "frequency_hz": frequencies,
        "levels": levels,
        "probes": probes,
        "independent_peaks": _check_peak(job, case, assessment, mesh),
        "dct_vs_sparse_on_19x13": check,
    }


def _exact_check(loaded):
    from pcbphys.pdn import impedance, load_task

    job = stripes(load_task(JOBS / "shared.pdn"), loaded=loaded)
    frequencies = np.geomspace(job.sweep.start_hz, job.sweep.stop_hz, 60)
    response = impedance(job, frequencies)
    exact = np.array([stripe_exact(job, f) for f in frequencies])
    stats = errors(response.z_ohm, exact)
    _require(response.accepted, "Stripe job was not accepted")
    _require(stats["max_relative_complex_difference"] < 1e-5, "Stripe reference disagrees")
    _require(stats["max_wrapped_phase_difference_deg"] < 0.001, "Stripe phase disagrees")
    # Pure spatial uncertainty excludes roundoff. Subtract only the analytic
    # truncation estimate and report the observed excess separately in ohms.
    _require(np.all(np.isfinite(response.truncation_ohm)), "Stripe truncation unresolved")
    excess = np.abs(response.z_ohm - exact) - response.truncation_ohm
    excess_max = float(np.max(excess, initial=0))
    _require(excess_max < 1e-10, "Spatial discrepancy in excess of roundoff guard")
    return {
        "termination": "RL_plus_series_RLC" if loaded else "open",
        "frequency_hz": {
            "geometric": [float(frequencies[0]), float(frequencies[-1])],
            "count": len(frequencies),
        },
        "solver_vs_exact": stats,
        "max_excess_above_spatial_only_bound_ohm": excess_max,
    }


def _spice_check(path):
    from pcbphys.pdn import load_task

    if __package__:
        from .si_spice import Engine
    else:
        from si_spice import Engine

    engine = Engine(path)
    checks = []
    count = 0
    for case, bands in (
        ("budget", [1e5, 1e6]),
        ("shared", [1e6, 13e6, 25e6]),
        ("cavity", [1e8, 745e6, 1.1e9]),
    ):
        job = load_task(JOBS / (case + ".pdn"))
        grid = Mesh(job, 19, 13)
        incoming, reference = [], []
        for frequency in bands:
            columns = []
            for drive in range(len(job.ports)):
                deck = spice_deck(grid, frequency, drive)
                f, voltage = spice_values(engine, deck, grid)
                _require(f == frequency, "ngspice returned the wrong AC frequency")
                columns.append(voltage)
                count += 1
            incoming.append(np.column_stack(columns))
            reference.append(grid.dct(frequency))
        stats = errors(incoming, reference)
        _require(stats["max_relative_complex_difference"] < 1e-7, f"ngspice mismatch in {case}")
        checks.append({"case": case, "frequency_hz": bands, "ngspice_vs_dct": stats})
    return {
        "version": engine.version,
        "library_sha256": engine.sha,
        "cells_xy": [19, 13],
        "decks": count,
        "checks": checks,
    }


def compare(library=None):
    from pcbphys.contract import digest

    record = {
        "format": "pcbphys.pdn.reference/1",
        "status": "ok",
        "scope": "same_material_and_magnetic_edge_model; numerical_checks_only",
        "hardware_validation": "not_established",
        "convention": "exp(+jwt), [observation, drive], complex ohms",
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "reference_source_sha256": hashlib.sha256(
            Path(__file__).read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest(),
        "finite_volume": [_reference_case(name) for name in ANCHORS],
        "full_width_stripes": [_exact_check(active) for active in (False, True)],
        "ngspice": _spice_check(library) if library is not None else None,
    }
    record["result_sha256"] = digest(record)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ngspice", type=Path, help="Optional locally trusted ngspice shared library")
    parser.add_argument(
        "--out", type=Path, help="Write a new JSON evidence file, or print to stdout if omitted"
    )
    args = parser.parse_args()
    if args.out and (args.out.suffix.lower() != ".json" or args.out.is_symlink()):
        parser.error("Use a detached JSON file. Board files and symbolic links are not valid outputs")
    result = compare(args.ngspice)
    raw = json.dumps(result, allow_nan=False, ensure_ascii=False, indent=2) + "\n"
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("x", encoding="utf-8", newline="\n") as stream:
            stream.write(raw)
    else:
        sys.stdout.write(raw)


if __name__ == "__main__":
    main()
