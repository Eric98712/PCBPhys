"""Exact modal solution for a zero-thickness pad connected to a conducting cylindrical sheet."""

from __future__ import annotations

import json
from math import isfinite, log, pi
from pathlib import Path

import numpy as np
from benchmarks.via3d.check import BORE, FOIL, LAND, RIM, SIGMA, WALL, barrel_r, sheet_r


def shell_r(h: float, degrees: float, orientation: str, n_modes: int = 65536) -> float:
    """DC driving resistance in ohms, h in mm, projected contacts on outer cylindrical sides."""
    if not (isfinite(h) and h > 0 and 0 < degrees <= 360 and n_modes >= 1):
        raise ValueError("Invalid via span, angular width or expansion order")
    if orientation not in ("same", "opposite"):
        raise ValueError("Orientation must be same or opposite")
    mean_radius = BORE + WALL / 2
    k = np.arange(1, n_modes + 1)
    shape = np.sinc(k * degrees / 360)
    # Existing zero-order branch includes both radial pads and the complete barrel.
    zero = barrel_r(h) + 2 * sheet_r(360, 0)
    # In log-radius and axial-distance/radius coordinates each nonzero mode
    # obeys u'' = k² u. The two lands see identical half cylinders.
    q = np.tanh(k * h / (2 * mean_radius))
    if orientation == "opposite":
        # Odd modes then have the same sign excitation at both ends. The
        # axial derivative, rather than the potential, vanishes at midspan.
        q[::2] = 1 / q[::2]
    ratio = FOIL / WALL * q
    spread = np.tanh(k * log(LAND / RIM))
    modal_impedance = (spread + ratio) / (1 + spread * ratio) / (k * SIGMA * FOIL)
    return float(zero + 2 / pi * np.sum(shape**2 * modal_impedance))


def run():
    source = Path(__file__).with_name("results.json")
    records = []
    for row in json.loads(source.read_bytes())["cases"]:
        if row["refine"] != 8:
            continue
        h = row["height_mm"]
        if abs(shell_r(h, 360, "same") / row["axis_thin_ohm"] - 1) > 1e-12:
            raise ArithmeticError("Uniform feed should reproduce the axial solution")
        for c in row["sectors"]:
            degrees, side = c["aperture_deg"], c["orientation"]
            resistance = shell_r(h, degrees, side)
            error = abs(resistance / shell_r(h, degrees, side, 32768) - 1)
            if error > 1e-8:
                raise ArithmeticError("Incomplete angular convergence")
            records.append(
                {
                    "height_mm": h,
                    "aperture_deg": degrees,
                    "orientation": side,
                    "shell_ohm": resistance,
                    "solid_ohm": c["solid_ohm"],
                    "thin_ohm": c["thin_ohm"],
                    "solid_over_shell_minus_one": c["solid_ohm"] / resistance - 1,
                    "last_order_change_rel": error,
                }
            )
    return records


if __name__ == "__main__":
    result = run()
    Path(__file__).with_name("shell_analytic.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    for r in result:
        print(
            f"{r['height_mm']:.3f} mm {r['aperture_deg']} deg {r['orientation']:8} "
            f"shell={1e6 * r['shell_ohm']:.4f} uOhm, solid vs shell {100 * r['solid_over_shell_minus_one']:+.4f}%"
        )
