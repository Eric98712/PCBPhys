"""Independent cosine-series check for signed transfer voltages on a shared copper sheet.

The reference has no geometric, linear-system or mesh dependency on PCBPhys.
All dimensions below are in mm except the stated copper thickness and resistivity.
"""

from __future__ import annotations

import json
from math import exp, pi, tanh
from pathlib import Path

import numpy as np

LENGTH = 8.0
WIDTH = 6.0
RHO = 1.724e-8
THICKNESS_UM = 35.0
SHEET_OHM = RHO / (THICKNESS_UM * 1e-6)
CONTACTS = {"A+": (0.36, 1.29), "A-": (3.15, 4.00), "B+": (1.62, 2.63), "B-": (4.58, 5.77)}
PORTS = ("A", "B")
# x,y for point taps or x0,y0,x1,y1 for nonloading area averages.
TAPS = {
    "N1": (0.58, 0.85),
    "N2": (0.58, 2.16),
    "F1": (6.4, 0.85),
    "F2": (6.4, 2.16),
    "M1": (2.1, 1.1),
    "M2": (2.1, 5.3),
    "P1": (0.42, 0.55, 1.12, 1.23),
    "P2": (0.46, 4.56, 1.18, 5.45),
}
SENSE = {
    "near": ("N1", "N2"),
    "far": ("F1", "F2"),
    "middle": ("M1", "M2"),
    "pads": ("P1", "P2"),
    "reversed": ("N2", "N1"),
}
MODES = 65536


def _cosine(k, begin, end):
    """Mean of cos(ky), including the limiting point value."""
    return np.cos(k * (begin + end) / 2) * np.sinc(k * (end - begin) / (2 * pi))


def _decay(k, begin, end):
    """Mean of cosh(k(L-x))/sinh(kL) over x, using only nonpositive exponents."""
    first = np.exp(-k * begin)
    reflected = np.exp(-k * (2 * LENGTH - end))
    value = (first + reflected) / (-np.expm1(-2 * k * LENGTH))
    if end > begin:
        interval = k * (end - begin)
        value *= -np.expm1(-interval) / interval
    return value


def _tap(k, coords):
    if len(coords) == 2:
        x, y = coords
        return _cosine(k, y, y) * _decay(k, x, x)
    x0, y0, x1, y1 = coords
    return _cosine(k, y0, y1) * _decay(k, x0, x1)


def reference(modes: int = MODES) -> tuple[np.ndarray, np.ndarray]:
    """Return the Neumann solution's Z and H in ohms for the fixed contacts."""
    if type(modes) is not int or modes < 1:
        raise ValueError("A positive integer mode count is required")
    k = np.arange(1, modes + 1, dtype=float) * pi / WIDTH
    forcing = np.array([_cosine(k, *CONTACTS[p + "+"]) - _cosine(k, *CONTACTS[p + "-"]) for p in PORTS])
    amplitude = forcing * (2 * SHEET_OHM / (WIDTH * k))
    drive = forcing * _decay(k, 0.0, 0.0)
    observe = np.array([_tap(k, TAPS[a]) - _tap(k, TAPS[b]) for a, b in SENSE.values()])
    return drive @ amplitude.T, observe @ amplitude.T


def series_tail():
    """Absolute series-tail bounds in exact arithmetic. H already decays at 128 terms."""
    largest = max(
        sum(2 / (CONTACTS[p + sign][1] - CONTACTS[p + sign][0]) for sign in "+-") for p in PORTS
    )
    scale = WIDTH / pi
    z = SHEET_OHM / WIDTH * largest**2 * scale**3 / MODES**2 / tanh((MODES + 1) * LENGTH / scale)
    n = 128
    q = exp(-min(point[0] for point in TAPS.values()) / scale)
    h = (
        8
        * SHEET_OHM
        / WIDTH
        * largest
        * scale**2
        * q ** (n + 1)
        / ((n + 1) ** 2 * (1 - q) * (1 - exp(-2 * (n + 1) * LENGTH / scale)))
    )
    return {"max_z_tail_uohm_at_65536": z * 1e6, "max_h_tail_uohm_at_128": h * 1e6}


def drives(h):
    """Cancellation and small signed targets derived only from the reference."""
    row = h[list(SENSE).index("pads")]
    cases = {"A_only": [1.0, 0.0], "B_only": [0.0, 1.0], "A_reversed": [-1.0, 0.0], "mixed": [1.0, 0.35]}
    for label, voltage in (
        ("null", 0.0),
        ("plus_5nV", 5e-9),
        ("minus_5nV", -5e-9),
        ("plus_20nV", 2e-8),
        ("minus_20nV", -2e-8),
    ):
        cases[label] = [1.0, float((voltage - row[0]) / row[1])]
    return cases


def task(edge_mm: float, levels: int, cases: dict | None = None) -> dict:
    surface = {"net": "GND", "layer": "Cu"}

    def area(x0, y0, x1, y1):
        return [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]

    return {
        "format": "pcbphys.dc/1",
        "name": "Signed transfer on an insulated rectangle",
        "layers": [{"id": "Cu", "z_mm": 0, "thickness_um": THICKNESS_UM}],
        "material": {"rho20_ohm_m": RHO, "source": "Fixed Cu sheet analytic benchmark"},
        "copper": [{**surface, "outline_mm": area(0, 0, LENGTH, WIDTH)}],
        "contacts": [
            {**surface, "id": label, "mode": "uniform", "edge_mm": [[0, a], [0, b]]}
            for label, (a, b) in CONTACTS.items()
        ],
        "ports": [{"id": p, "positive": p + "+", "negative": p + "-"} for p in PORTS],
        "probes": [
            {
                **surface,
                "id": name,
                **({"at_mm": list(coords)} if len(coords) == 2 else {"outline_mm": area(*coords)}),
            }
            for name, coords in TAPS.items()
        ],
        "observations": [{"id": key, "positive": a, "negative": b} for key, (a, b) in SENSE.items()],
        "cases": [
            {"id": key, "currents_a": dict(zip(PORTS, amps))} for key, amps in (cases or {}).items()
        ],
        "settings": {"max_edge_mm": edge_mm, "levels": levels},
    }


def assess(edge_mm, levels, z, h, cases):
    from pcbphys.evaluate import solve

    analysis = solve(task(edge_mm, levels, cases))
    report = analysis.report
    quality = report["quality"]
    final = quality["levels"][-1]
    z_num, h_num = np.array(report["z_ohm"]), np.array(report["h_ohm"])
    case_results = {}
    for item in report["cases"]:
        label = item["id"]
        expected = h @ cases[label]
        actual = np.array([item["observation_v"][key] for key in SENSE])
        ix = list(SENSE).index("pads")
        absolute = report["specification"]["settings"]["absolute_tolerance_ohm"] * sum(
            map(abs, cases[label])
        )
        reference_sign = int(np.sign(expected[ix])) if abs(expected[ix]) > 1e-16 else 0
        case_results[label] = {
            "mesh_check_passed": item["mesh_check"]["passed"],
            "violations": item["mesh_check"]["violations"],
            "pads_reference_nv": float(expected[ix] * 1e9),
            "pads_fem_nv": float(actual[ix] * 1e9),
            "pads_error_nv": float((actual[ix] - expected[ix]) * 1e9),
            "pads_absolute_floor_nv": absolute * 1e9,
            "pads_within_absolute_floor": bool(abs(actual[ix]) <= absolute),
            "pads_sign_resolved": item["observation_sign_resolved"]["pads"],
            "pads_wrong_sign": bool(actual[ix] * reference_sign < 0) if reference_sign else None,
            "pads_mesh_change_nv": item["mesh_check"].get("observation_change_v", {}).get("pads", 0.0)
            * 1e9
            if levels > 1
            else None,
            "observation_error_nv": ((actual - expected) * 1e9).tolist(),
        }
    return {
        "first_max_edge_mm": edge_mm,
        "levels": levels,
        "last_max_edge_mm": final["max_edge_mm"],
        "mesh_nodes": final["mesh_nodes"],
        "status": report["status"],
        "reasons": quality["reasons"],
        "max_kcl_residual": final["checks"]["max_kcl_a_per_unit_a"],
        "flux_indicator": quality["flux_indicator"]["max"],
        "max_z_error_uohm": float(abs(z_num - z).max() * 1e6),
        "max_h_error_uohm": float(abs(h_num - h).max() * 1e6),
        "z_uohm": (z_num * 1e6).tolist(),
        "h_uohm": (h_num * 1e6).tolist(),
        "h_error_uohm": ((h_num - h) * 1e6).tolist(),
        "cases": case_results,
        "result_sha256": report["result_sha256"],
        "code_sha256": report["provenance"]["code_sha256"],
    }


def run():
    z, h = reference()
    cases = drives(h)
    truncation = []
    for k in (32, 128, 512, 2048, 8192, 32768):
        z0, h0 = reference(k)
        truncation.append(
            {
                "modes": k,
                "max_z_difference_uohm": float(abs(z0 - z).max() * 1e6),
                "max_h_difference_uohm": float(abs(h0 - h).max() * 1e6),
            }
        )
    runs = []
    for edge, levels in ((0.8, 2), (0.8, 3), (0.8, 4), (0.8, 5), (0.05, 2)):
        row = assess(edge, levels, z, h, cases)
        print(
            f"{edge:.3f} -> {row['last_max_edge_mm']:.3f} mm  {row['mesh_nodes']:6} nodes  "
            f"{row['status']:7}  max Z / H error {row['max_z_error_uohm']:.6f} / "
            f"{row['max_h_error_uohm']:.6f} uOhm  pads null {row['cases']['null']['pads_fem_nv']:+.3f} nV",
            flush=True,
        )
        runs.append(row)
    return {
        "scope": "Analytical planar DC check only, no hardware measurements.",
        "nominal_modes": MODES,
        "series_tail_bounds_exact_arithmetic": series_tail(),
        "ports": list(PORTS),
        "observations": list(SENSE),
        "currents_a": cases,
        "z_uohm": (z * 1e6).tolist(),
        "h_uohm": (h * 1e6).tolist(),
        "mode_checks": truncation,
        "runs": runs,
    }


if __name__ == "__main__":
    result = run()
    target = Path(__file__).resolve().parents[1] / "artifacts/analog.json"
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    finest = result["runs"][-1]
    if finest["max_h_error_uohm"] > 0.05 or finest["max_z_error_uohm"] > 0.5:
        raise SystemExit("Analytical benchmark regression tolerance exceeded")
