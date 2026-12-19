"""Independent steady thermal checks. No fitted or measured hardware parameters."""

from __future__ import annotations

import argparse
import json
from contextlib import nullcontext
from pathlib import Path
from time import perf_counter

import numpy as np

from pcbphys.core import NativeCore
from pcbphys.review import check_outputs, emit
from pcbphys.thermal import solve, solve_file, verify

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples" / "thermal"


def spectral_task(n):
    return {
        "format": "pcbphys.thermal/1",
        "name": "Insulated-edge plate, unequal rectangular source and sensor",
        "board_mm": [0, 0, 40, 20],
        "layers": [
            {
                "id": "sheet",
                "thickness_mm": 0.1,
                "k_xy_w_mk": 15,
                "k_z_w_mk": 2,
                "source": "Synthetic plate",
            }
        ],
        "boundary": {"ambient_c": 25, "top_w_m2k": 10, "bottom_w_m2k": 20, "source": "Linear exchange"},
        "sources": [
            {"id": "A", "layer": "sheet", "rect_mm": [5, 5, 15, 15], "power_w": 0.16},
            {"id": "B", "layer": "sheet", "rect_mm": [25, 0, 35, 5], "power_w": 0.07},
        ],
        "settings": {"nx": 2 * n, "ny": n},
    }


def spectrum(modes):
    """Continuum Neumann cosines, analytically integrated over each rectangular support."""
    x, y = 0.04, 0.02
    sheet = 15 * 0.0001
    h = sum(1 / (1 / side + 0.0001 / 4) for side in (10, 20))
    n = np.arange(modes, dtype=float)

    def basis(length, low, high):
        wave = n / length
        norm = np.where(n == 0, 1, np.sqrt(2))
        return norm * np.cos(np.pi * wave * (low + high) / 2) * np.sinc(wave * (high - low) / 2)

    inverse = 1 / (x * y * (h + sheet * np.pi**2 * ((n[:, None] / x) ** 2 + (n / y) ** 2)))
    sites = [
        np.outer(basis(x, 0.005, 0.015), basis(y, 0.005, 0.015)),
        np.outer(basis(x, 0.025, 0.035), basis(y, 0, 0.005)),
    ]
    return np.array([[(a * b * inverse).sum() for b in sites] for a in sites])


def strip_task():
    job = json.loads((ROOT / "examples" / "strip.json").read_text(encoding="utf-8"))
    return {
        "format": "pcbphys.thermal/1",
        "name": "Uniform self-heating strip",
        "board_mm": [0, 0, 20, 6],
        "layers": [
            {
                "id": "F.Cu",
                "thickness_mm": 0.035,
                "k_xy_w_mk": 390,
                "k_z_w_mk": 390,
                "source": "Nominal copper",
            }
        ],
        "boundary": {"ambient_c": 25, "top_w_m2k": 25, "bottom_w_m2k": 25, "source": "Linear exchange"},
        "sources": [{"id": "average", "layer": "F.Cu", "rect_mm": [0, 0, 20, 6], "power_w": 0}],
        "settings": {"nx": 5, "ny": 3, "tolerance_k": 1e-8},
        "electrical": {"job": job, "currents_a": {"drive": 6}},
    }


def strip_solution():
    """I²R(T) with a uniform profile and identical convection on the two faces."""
    rth = (1 / 25 + 35e-6 / (2 * 390)) / (2 * 0.020 * 0.006)
    resistance_20 = 1.724e-8 * 0.020 / (0.006 * 35e-6)
    power_20 = 6**2 * resistance_20
    power = power_20 * (1 + 0.00393 * 5) / (1 - power_20 * 0.00393 * rth)
    return 25 + rth * power, power


def run(multilayer=False):
    exact = spectrum(1024)
    truncation = float(np.abs(exact - spectrum(512)).max())
    levels = []
    for n in (4, 8, 16, 32, 64):
        result = solve(spectral_task(n))
        verify(result)
        measured = np.array(result["rth_k_per_w"])
        error = float(np.abs(measured - exact).max())
        levels.append(
            {"nx": 4 * n, "ny": 2 * n, "max_abs_error_k_per_w": error, "status": result["status"]}
        )
    last = levels[-1]["max_abs_error_k_per_w"]
    if (
        last > 0.05
        or last > 0.35 * levels[-2]["max_abs_error_k_per_w"]
        or truncation > 1e-5
        or result["status"] != "ok"
    ):
        raise AssertionError("Plate did not converge to the independent cosine expansion")
    strip = solve(strip_task())
    verify(strip)
    temp, power = strip_solution()
    temperature_error = abs(strip["peak"]["temperature_c"] - temp)
    power_error = abs(strip["electrical"]["joule_w"] - power)
    if temperature_error > 1e-7 or power_error > 1e-9 or strip["status"] != "ok":
        raise AssertionError("Uniform electrothermal fixed point does not agree with the closed form")
    evidence = {
        "format": "pcbphys.thermal.reference/1",
        "hardware_validation": "not_established",
        "backend": strip["backend"],
        "code_sha256": strip["code_sha256"],
        "cosine_modes_per_axis": 1024,
        "cosine_matrix_k_per_w": exact.tolist(),
        "cosine_512_to_1024_change_k_per_w": truncation,
        "refinement": levels,
        "strip_analytic_c": temp,
        "strip_analytic_w": power,
        "strip_error_k": temperature_error,
        "strip_error_w": power_error,
    }
    if multilayer:
        rows = []
        for name in ("kicad-via", "supply-4", "supply-6"):
            start = perf_counter()
            report = solve_file(EXAMPLES / (name + ".thermal"))
            elapsed = perf_counter() - start
            verify(report)
            if report["status"] != "ok":
                raise AssertionError(f"{name} did not converge")
            rows.append(
                {
                    "example": name,
                    "elapsed_s": elapsed,
                    "peak_c": report["peak"]["temperature_c"],
                    "peak_change_k": report["quality"]["peak_change_k"],
                    "joule_w": report["electrical"]["joule_w"],
                    "iterations": report["electrical"]["iterations"],
                    "result_sha256": report["result_sha256"],
                }
            )
        evidence["kicad_regression"] = rows
    return evidence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--multilayer", action="store_true", help="Also run 2/4/6-layer KiCad boards")
    parser.add_argument("--core", type=Path)
    parser.add_argument("-o", "--out", type=Path)
    args = parser.parse_args()
    check_outputs(inputs=[ROOT / "examples" / "strip.json"], out=args.out, html=None)
    with NativeCore(args.core).activate() if args.core else nullcontext():
        emit(run(args.multilayer), args.out)


if __name__ == "__main__":
    main()
