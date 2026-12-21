"""Engineering pi estimate for short, stub-free vias with saved reference apertures.

This is not a 3-D extraction. The pair-cylinder external L and finite-wall skin R
omit plane spreading and proximity loss. C uses the empirical 1.41 pF/in pad /
antipad formula, integrated over dielectric plies; its error is uncalibrated.
"""

from __future__ import annotations

from math import dist, pi, sqrt

import numpy as np
import shapely as sh
from scipy.constants import c, mu_0

from ..jlceda.geometry import Exclusion
from ..loops.barrels import pair_exact_nh
from ..loops.schema import Via

SCOPE = "automatic_quasistatic_via_pi"
RHO = 1.724e-8  # Copper at 20 C, ohm metre.


def antipad_geometry(aperture, hole):
    """Screen shape about its own centroid, but clearance and span about the actual bore."""
    point = sh.Point(hole.xy)
    centre = aperture.centroid
    offset = centre.distance(point)
    clearance = aperture.boundary.distance(point) - hole.land_mm / 2
    if clearance <= 0 or offset > 0.05 + 1e-9 or not aperture.contains(centre):
        return None
    vertices = aperture.exterior.coords
    inner = aperture.boundary.distance(centre)
    xy0 = centre.coords[0]
    ratio = max(dist(xy0, xy) for xy in vertices) / inner
    if ratio > 1.25 + 1e-9:
        return None
    return {
        "center_offset_mm": offset,
        "roundness_ratio": ratio,
        "min_land_clearance_mm": clearance,
        "outer_radius_mm": max(dist(hole.xy, xy) for xy in vertices),
    }


def barrel_resistance(model, frequency_hz):
    """Finite-wall slab skin correction, mapped to the annular copper area.

    Re[q coth(q)] tends to 1 at DC and wall_depth / skin_depth at high f.
    Mapping the wall depth to area / outer circumference preserves both the
    exact annular DC resistance and the outer-surface high-frequency limit.
    Signal and the selected return barrel are in series around the loop.
    """
    f = np.asarray(frequency_hz, float)
    resistance = np.zeros_like(f)
    for bore in model["finished_bores_mm"]:
        inner = bore * 0.5e-3
        outer = inner + model["plating_um"] * 1e-6
        area = pi * (outer * outer - inner * inner)
        dc = model["rho_ohm_m"] * model["length_mm"] * 1e-3 / area
        depth = area / (2 * pi * outer)
        q = (1 + 1j) * np.maximum(depth * np.sqrt(pi * mu_0 * f / model["rho_ohm_m"]), 1e-12)
        resistance += dc * (q / np.tanh(q)).real
    return resistance


def estimate(s, req, via):
    def reject(reason, detail):
        raise Exclusion(reason, detail, uid=via["id"], at=via["at_mm"])

    if req.sweep.stop_hz > 1e9:
        reject("outside_auto_via_band", "Automatic quasi-static via models are limited to 1 GHz")
    if via["stubs"]:
        reject("via_stub", "Automatic pi model requires a stub-free signal barrel")
    if via["reasons"]:
        reject(via["reasons"][0], "The reference transfer is unresolved")
    signal = s.layout.holes[via["id"]]
    first, last = (s.order.index(lid) for lid in via["layers"])
    levels = s.stack["layers"]
    length = levels[last]["z_mm"] - levels[first]["z_mm"]
    if not np.isfinite(length) or length <= 0:
        reject("auto_via_geometry", "Signal taps must have a positive vertical separation")

    # Every crossed internal reference must have an actual, separate near-round
    # antipad. A zone clearance setting alone is not evidence of saved metal.
    apertures, geometry, regions = {}, {}, []
    point = sh.Point(signal.xy)
    for lid in s.order[first + 1 : last]:
        plane = s.planes.get((lid, req.reference_net))
        found = []
        for piece in sh.get_parts(plane) if plane is not None else []:
            for ring in piece.interiors:
                aperture = sh.Polygon(ring)
                if aperture.contains(point):
                    found.append((piece, aperture))
        if len(found) != 1:
            reject("auto_via_reference_geometry", f"No separate reference antipad on layer {lid}")
        piece, aperture = found[0]
        shape = antipad_geometry(aperture, signal)
        if shape is None:
            reject("antipad_geometry", f"Insufficient clearance or irregular antipad on layer {lid}")
        geometry[str(lid)] = shape
        outer = shape["outer_radius_mm"]
        if any(
            f.net != req.reference_net and f.uid != signal.uid
            for f in s.layout.nearby(lid, point, outer)
        ):
            reject("auto_via_reference_geometry", f"Other copper enters the aperture on layer {lid}")
        apertures[lid] = 2 * sqrt(aperture.area / pi)
        regions.append(piece)
    if not apertures:
        reject("auto_via_reference_geometry", "Need internal reference planes and saved antipads")
    bonded = {h.uid: h for h in s.returns(req.reference_net, regions)}
    candidates = [v for v in via["direct_returns"] if v["id"] in bonded]
    if not candidates:
        reject("no_direct_return", "No return via bonds every crossed reference plane")
    nearest = min(candidates, key=lambda v: (v["distance_mm"], v["id"]))
    separation = nearest["distance_mm"]
    if separation > req.circuit.auto_via_max_return_mm:
        reject("auto_via_return_too_far", "Nearest bonded return exceeds the automatic model limit")
    ground = bonded[nearest["id"]]
    plating = req.circuit.auto_via_plating_um
    for hole in (signal, ground):
        if (
            not np.isfinite([hole.drill_mm, hole.land_mm]).all()
            or hole.drill_mm <= 0
            or hole.drill_mm + 2 * plating / 1000 >= hole.land_mm
            or plating / 1000 > hole.drill_mm / 8
        ):
            reject("auto_via_geometry", "Invalid bore, annular land or thin copper wall")
    outer = max(row["outer_radius_mm"] for row in geometry.values())
    if separation <= outer + ground.land_mm / 2:
        reject("auto_via_geometry", "Return land intersects the signal aperture")

    gaps = s.stack["gaps"][first:last]
    er = [p["er"] for gap in gaps for p in gap["plies"]]
    if not er or any(e is None or not np.isfinite(e) or e < 1 for e in er):
        reject("missing_permittivity", "Automatic via model needs every crossed dielectric")
    # Enclose the full loop, rather than testing just the signal length.
    span = max(length, separation + (signal.land_mm + ground.land_mm) / 2, 2 * outer)
    valid_to = min(1e9, 0.05 * c * 1e3 / (span * sqrt(max(er))))
    if req.sweep.stop_hz > valid_to:
        reject("electrically_long_via", "The via loop exceeds one twentieth of a dielectric wavelength")

    def barrel(hole):
        return {
            "id": hole.uid,
            "x_mm": hole.xy[0],
            "y_mm": hole.xy[1],
            "radius_mm": hole.drill_mm / 2 + plating / 1000,
        }

    inductance = pair_exact_nh(
        Via(kind="via", height_mm=length, signal=barrel(signal), returns=[barrel(ground)])
    )
    cap = 0.0
    for idx, gap in enumerate(gaps, first):
        left = apertures.get(s.order[idx], apertures[s.order[first + 1]])
        right = apertures.get(s.order[idx + 1], apertures[s.order[last - 1]])
        if any(not np.isfinite(p["height_mm"]) or p["height_mm"] <= 0 for p in gap["plies"]):
            reject("auto_via_geometry", "Nonpositive dielectric thickness")
        dielectric = sum(p["er"] * p["height_mm"] for p in gap["plies"])
        cap += (
            (1.41 / 25.4)
            * dielectric
            * signal.land_mm
            * (1 / (left - signal.land_mm) + 1 / (right - signal.land_mm))
            / 2
        )
    resistance_model = {
        "kind": "finite_wall_skin",
        "rho_ohm_m": RHO,
        "length_mm": length,
        "plating_um": plating,
        "finished_bores_mm": [signal.drill_mm, ground.drill_mm],
    }
    return {
        "series_ohm": float(barrel_resistance(resistance_model, req.sweep.stop_hz)),
        "series_nh": inductance,
        "total_shunt_pf": cap,
        "valid_to_hz": valid_to,
        "source": "Automatic quasi-static estimate from saved stack, antipads and bonded return",
        "resistance_model": resistance_model,
        "scope": SCOPE,
        "provenance": {
            "mode": "automatic_quasistatic",
            "at_mm": via["at_mm"],
            "effective_length_mm": length,
            "return_via": nearest,
            "antipad_diameter_mm_by_layer": {str(k): v for k, v in apertures.items()},
            "antipad_geometry_by_layer": geometry,
            "series_ohm_frequency_hz": req.sweep.stop_hz,
            "dc_loop_ohm": float(barrel_resistance(resistance_model, 0)),
            "plating_basis": "Assumed radial plating on finished bores, copper at 20 C",
            "inductance_basis": "Nearest bonded cylinder pair, external loop L, loops.barrels.pair_exact_nh",
            "capacitance_basis": "Empirical C[pF] = (1.41/25.4) sum(er*h_mm*Dpad/(Dantipad-Dpad))",
            "uncertainty": "Uncalibrated engineering estimate; C fringing, plane spreading, internal L and proximity loss unresolved",
            "maximum_frequency_hz": 1e9,
            "maximum_electrical_span_wavelengths": 0.05,
        },
    }
