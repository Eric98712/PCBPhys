"""Closed-form, one-dimensional contact checks independent of the FEM mesh."""

from __future__ import annotations

from math import cos, cosh, radians, sin, sinh, tanh

import pytest

from pcbphys.evaluate import solve

RHO = 1.75e-8  # ohm m
THICKNESS = 35  # um
RS = RHO / (THICKNESS * 1e-6)  # ohm/square
WIDTH, GAP = 1.5, 4.0  # mm
LEFT, RIGHT = 1.6, 2.4  # mm, contact lengths
LENGTH = LEFT + GAP + RIGHT
R = RS / WIDTH  # ohm/mm


def _task(left, right, *, step=0.2, angle_deg=0):
    """Each contact parameter is 'ideal', 'uniform', or a transfer length in mm."""
    base = {"layer": "F.Cu", "net": "PWR"}

    def at(x, y):
        theta = radians(angle_deg)
        return [x * cos(theta) - y * sin(theta), x * sin(theta) + y * cos(theta)]

    def region(start, end):
        return {**base, "outline_mm": [at(start, 0), at(end, 0), at(end, WIDTH), at(start, WIDTH)]}

    def contact(name, model, start, end):
        terminal = {"id": name, **region(start, end)}
        if isinstance(model, str):
            return {**terminal, "mode": model}
        return {**terminal, "mode": "interface", "contact_ohm_mm2": RS * model**2}

    return {
        "format": "pcbphys.dc/1",
        "name": "Asymmetric transfer-length coupon",
        "layers": [{"id": "F.Cu", "z_mm": 0, "thickness_um": THICKNESS}],
        "material": {"rho20_ohm_m": RHO, "alpha_per_k": 0},
        "copper": [region(0, LENGTH)],
        "contacts": [
            contact("A", left, 0, LEFT),
            contact("B", right, LENGTH - RIGHT, LENGTH),
        ],
        "probes": [
            {"id": "A_point", **base, "at_mm": at(0.4 * LEFT, 0.2 * WIDTH)},
            {"id": "B_point", **base, "at_mm": at(LENGTH - 0.6 * RIGHT, 0.7 * WIDTH)},
            {"id": "A_avg", **region(0, LEFT)},
            {"id": "B_avg", **region(LENGTH - RIGHT, LENGTH)},
        ],
        "ports": [{"id": "drive", "positive": "A", "negative": "B"}],
        "observations": [
            {"id": "points", "positive": "A_point", "negative": "B_point"},
            {"id": "averages", "positive": "A_avg", "negative": "B_avg"},
            {"id": "A_drop", "positive": "A", "negative": "A_avg"},
            {"id": "B_drop", "positive": "B_avg", "negative": "B"},
        ],
        "cases": [{"id": "load", "currents_a": {"drive": -2.5}}],
        "settings": {"max_edge_mm": step, "levels": 2},
    }


def _lengths(model, d, fraction):
    """Return equivalent lengths for sheet loss, interface loss, point drop and area drop."""
    if model == "ideal":
        return 0, 0, 0, 0
    if model == "uniform":
        return d / 3, 0, d * (1 - fraction**2) / 2, d / 3
    z = d / model
    total = model / tanh(z)
    interface = (total + d / sinh(z) ** 2) / 2
    point = model * (cosh(z) - cosh(z * fraction)) / sinh(z)
    avg = total - model**2 / d
    return total - interface, interface, point, avg


@pytest.mark.parametrize(
    ("left", "right", "angle_deg"),
    [
        ("ideal", "ideal", 0),
        ("uniform", "uniform", 0),
        (0.5, 1.5, 0),
        (0.5, 1.5, 30),
        (0.5, "uniform", 0),
        (4.0, "ideal", 0),
    ],
)
def test_full_width_asymmetric_contacts(left, right, angle_deg):
    """Compare terminal, point and area voltages plus both loss terms to 1D solutions."""
    job = _task(left, right, angle_deg=angle_deg)
    report = solve(job).report
    assert report["status"] == "ok", report["quality"]
    case = report["cases"][0]
    amps = job["cases"][0]["currents_a"]["drive"]
    a = _lengths(left, LEFT, 0.4)
    b = _lengths(right, RIGHT, 0.6)
    sheet, interface, point, avg = [x + y for x, y in zip(a, b)]
    z = R * (GAP + sheet + interface)
    assert report["z_ohm"][0][0] == pytest.approx(z, rel=5e-4)
    assert case["port_v"]["drive"] == pytest.approx(amps * z, rel=5e-4)
    sense = case["observation_v"]
    assert sense["points"] == pytest.approx(amps * R * (GAP + point), rel=8e-4)
    assert sense["averages"] == pytest.approx(amps * R * (GAP + avg), rel=8e-4)
    assert case["layer_loss_w"]["F.Cu"] == pytest.approx(amps**2 * R * (GAP + sheet), rel=1e-3)
    for name, model, length, part in [("A", left, LEFT, a), ("B", right, RIGHT, b)]:
        if part[1]:
            expected = amps**2 * R * part[1]
            assert case["interface_loss_w"][name] == pytest.approx(expected, rel=4e-3)
            # This identity follows by integrating current across the whole footprint.
            # It is exact even in the discrete contact model, for any mesh density.
            assert sense[f"{name}_drop"] == pytest.approx(amps * R * model**2 / length, rel=2e-8)
        else:
            assert name not in case["interface_loss_w"]
            assert sense[f"{name}_drop"] == pytest.approx(0.0, abs=1e-12)
    assert case["dissipated_w"] == pytest.approx(amps**2 * z, rel=5e-4)
    assert case["input_power_w"] == pytest.approx(case["dissipated_w"], rel=1e-8)


def test_underresolved_transfer_length_abstains():
    """A stable total voltage alone cannot establish the local contact loss."""
    job = _task(0.005, "ideal", step=0.4)
    report = solve(job).report
    assert report["status"] == "abstain"
    assert not report["quality"]["passed"]
    assert report["quality"]["reasons"]
