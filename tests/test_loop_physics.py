"""Physics tests for energy, symmetries, constraints and independent solutions."""

from __future__ import annotations

import itertools

import numpy as np
import pytest
from benchmarks.loop_reference import aperture_collocation, cylinder_collocation, reference_line
from scipy.constants import mu_0

from pcbphys.loops import barrels, slot
from pcbphys.loops.schema import Aperture, Barrel, Slot, Via


def slot_spec(scale=1.0, offset=0.0, left=6.0, right=7.0, span=6.0):
    return Slot(
        kind="slot",
        width_mm=0.2 * scale,
        height_mm=0.2 * scale,
        negative_mm=left * scale,
        positive_mm=right * scale,
        aperture=Aperture(along_mm=2 * scale, across_mm=span * scale, offset_mm=offset * scale),
    )


def via_spec(pos=(1.0,), r=0.17, rr=0.17, h=1.0, rotation=0.0, move=0j, scale=1.0, ap=None):
    def at(z):
        z = move + scale * z * np.exp(1j * rotation)
        return {"x_mm": float(z.real), "y_mm": float(z.imag)}

    return Via(
        kind="via",
        height_mm=h * scale,
        signal=Barrel(id="S", radius_mm=r * scale, **at(0.0)),
        returns=[Barrel(id=f"G{i}", radius_mm=rr * scale, **at(z)) for i, z in enumerate(pos)],
        antipad_radius_mm=ap * scale if ap else None,
    )


@pytest.mark.parametrize(
    "r,rr,d", [(0.17, 0.17, 0.4), (0.22, 0.11, 0.52), (0.1, 0.3, 0.75), (0.08, 0.08, 3)]
)
@pytest.mark.parametrize("theta", [0.0, np.pi / 2, 2.71])
def test_bipolar_exact_different_radii(r, rr, d, theta):
    spec = via_spec([d], r=r, rr=rr, h=1.7, rotation=theta, move=55.5 + 44.2j)
    result = barrels.solve_level(spec, 20)
    exact = 1e6 * mu_0 / (2 * np.pi) * 1.7 * np.arccosh((d * d - r * r - rr * rr) / (2 * r * rr))
    assert result["section_nh"] == pytest.approx(exact, rel=1e-9)
    assert result["pair_exact_nh"] == pytest.approx(exact, rel=3e-12)
    assert result["return_fractions"] == pytest.approx({"G0": 1.0})
    assert result["surface_relative"] < 2e-6


@pytest.mark.parametrize("num", [2, 3, 4, 6, 10, 12])
def test_symmetric_bonded_group_shares_current(num):
    z = np.exp(2j * np.pi * np.arange(num) / num)
    actual = barrels.solve_level(via_spec(z), 10, fields=True)
    shares = actual["return_fractions"]
    np.testing.assert_allclose(list(shares.values()), 1 / num, rtol=1e-12)
    for name, density in actual["field"]["signed_current_per_rad"].items():
        assert np.mean(density) * 2 * np.pi == pytest.approx(1 if name == "S" else -1 / num)
    assert actual["balance_abs"] < 1e-11
    assert actual["energy_work_relative"] < 1e-10
    assert actual["section_nh"] < barrels.pair_exact_nh(via_spec())
    assert actual["pair_exact_nh"] is None


@pytest.mark.parametrize("pos", [(1.0, -2.0), (1.0, -1.1j, 2.4j), (1.0 + 0.1j, -0.7 - 0.4j, 1j, -1j)])
def test_unbalanced_bonded_group_direct_logarithms(pos):
    g = via_spec(pos)
    trial = barrels.solve_level(g, 12)
    alt = barrels.solve_level(via_spec(pos, move=5 - 3j, rotation=1.122, scale=3.0), 12)
    point = cylinder_collocation(g, 56)
    assert trial["section_nh"] == pytest.approx(point["section_nh"], rel=1e-8)
    assert alt["section_nh"] == pytest.approx(3 * trial["section_nh"], rel=1e-11)
    assert alt["return_fractions"] == pytest.approx(trial["return_fractions"], abs=1e-11)
    np.testing.assert_allclose(
        list(trial["return_fractions"].values()), point["return_fractions"], rtol=1e-8
    )
    reversed_g = via_spec(list(reversed(pos)))
    reverse = barrels.solve_level(reversed_g, 12)
    np.testing.assert_allclose(
        list(reverse["return_fractions"].values())[::-1], point["return_fractions"], rtol=1e-8
    )


def test_barrel_order_reduces_minimum_energy_and_boundary_error():
    g = via_spec([0.45], r=0.2, rr=0.18)
    rows = [barrels.solve_level(g, m) for m in [3, 6, 12]]
    assert all(a["section_nh"] > b["section_nh"] for a, b in itertools.pairwise(rows))
    assert all(a["surface_relative"] > b["surface_relative"] for a, b in itertools.pairwise(rows))
    assert rows[-1]["section_nh"] >= barrels.pair_exact_nh(g) - 1e-14


def test_one_ampere_flows_toward_closest_return_but_not_exclusively():
    v = via_spec([1.0, -2.0], ap=0.5)
    assert barrels.span_mm(v) == pytest.approx(3.34)
    small = barrels.solve_level(v, 12)
    large = barrels.solve_level(v, 12, aperture=True)
    fraction = small["return_fractions"]["G0"]
    assert 0.62 < fraction < 0.63
    assert small["section_nh"] > large["section_nh"] > 0
    assert large["return_fractions"]["G0"] > fraction
    with pytest.raises(ValueError):
        barrels.pair_exact_nh(v)


@pytest.mark.parametrize(
    "g,reason",
    [
        (via_spec([]), "no_return_conductor"),
        (via_spec([0.8], ap=0.65), "antipad_intersects_return"),
        (via_spec([0.345]), "barrels_too_close"),
        (via_spec([100], r=0.001), "unsupported_via_proportions"),
    ],
)
def test_barrel_domain(g, reason):
    assert barrels.screen(g) == reason
    with pytest.raises(ValueError):
        barrels.solve_level(g, 10)


def test_ground_charge_integral_and_spectral_solution():
    g = slot_spec(left=5, right=7)
    lp, y, q = reference_line(g, 100)
    current, bg, tail = slot.background(g, y)
    assert lp == pytest.approx(bg, rel=1e-4)
    assert tail < 1e-11
    np.testing.assert_allclose(q, current, atol=2e-4)
    assert np.all(np.diff(current) > 0)
    g = slot_spec(left=5, right=5)
    current, _, _ = slot.background(g, np.linspace(-6, 6, 301))
    np.testing.assert_allclose(current + current[::-1], 1, atol=1e-12)


@pytest.mark.parametrize("offset", [0.0, 1.5, -1.0])
def test_aperture_energy_independent_panels(offset):
    g = slot_spec(offset=offset)
    line = reference_line(g, 96)
    check = aperture_collocation(g, 8, line)
    static = slot.solve_level(g, 10, frozen_trace=True)
    mobile = slot.solve_level(g, 10)
    assert check["frozen_trace_nh"] == pytest.approx(static["excess_nh"], rel=0.007)
    assert check["negative_fraction"] == pytest.approx(static["negative_fraction"], abs=0.0015)
    assert static["excess_nh"] > mobile["excess_nh"] > 0
    assert mobile["energy_work_relative"] < 1e-8
    assert mobile["residual"] < 1e-7


def test_mirror_and_scaling_of_aperture_and_slot_constraints():
    base = slot.solve_level(slot_spec(offset=2), 10, fields=True)
    mirror = slot.solve_level(slot_spec(scale=2, offset=-2, left=7, right=6), 10)
    assert mirror["excess_nh"] == pytest.approx(2 * base["excess_nh"], rel=1e-8)
    assert mirror["negative_fraction"] == pytest.approx(base["positive_fraction"], abs=1e-7)
    assert 0.77 < base["negative_fraction"] < 0.78
    f = base["field"]
    x, y = np.array(f["x_mm"]), np.array(f["y_mm"])
    u, v = np.array(f["return_cumulative"]), np.array(f["signal_stream_change"])
    assert u.shape == v.shape == (len(x), len(y))
    inside = (x[:, None] <= 1 + 1e-10) & (y[None, :] >= -1 - 1e-10) & (y[None, :] <= 5 + 1e-10)
    np.testing.assert_allclose(u[inside], base["negative_fraction"], atol=1e-9)
    np.testing.assert_allclose(u[:, -1] - u[:, 0], 1, atol=1e-12)
    np.testing.assert_array_equal(u[-1], f["baseline_return_cumulative"])
    assert np.all(v[:, abs(y) >= 0.1] == 0) and np.max(abs(v)) > 1e-4


def test_symmetric_strip_slot_has_equal_arms_shorter_is_lower():
    g = slot_spec(left=6, right=6)
    b = slot.solve_level(g, 8)
    short = slot.solve_level(slot_spec(left=6, right=6, span=3.0), 8)
    assert b["negative_fraction"] == pytest.approx(0.5, abs=1e-9)
    assert 1.0 < short["excess_nh"] < b["excess_nh"] < 2.0
    assert slot.solve_level(g.model_copy(update={"aperture": None}), 8)["excess_nh"] == 0.0


@pytest.mark.parametrize(
    "geom,reason",
    [
        (slot_spec(offset=3), "aperture_not_fully_crossed"),
        (slot_spec(offset=-3), "open_or_split_plane"),
        (slot_spec(offset=-2.48, span=7), "narrow_return_neck"),
        (slot_spec(span=0.05), "unsupported_aperture_proportions"),
        (slot_spec(left=0.2), "unsupported_strip_proportions"),
    ],
)
def test_aperture_screen(geom, reason):
    assert slot.screen(geom) == reason
    with pytest.raises(ValueError):
        slot.solve_level(geom, 8)


@pytest.mark.parametrize("frozen", [False, True])
def test_spectral_preconditioner_is_spd_and_agrees_with_direct_dense_solve(monkeypatch, frozen):
    minimize = slot._minimize

    def check(op, rhs, precondition):
        # Explicit dense matrix on a deliberately tiny mesh. This checks the sign
        # and transpose for the shared aperture degree of freedom independently.
        eye = np.eye(len(rhs))
        a = np.column_stack([op(e) for e in eye])
        m = np.column_stack([precondition(e) for e in eye])
        np.testing.assert_allclose(a, a.T, atol=1e-11)
        np.testing.assert_allclose(m, m.T, atol=1e-11)
        assert np.linalg.eigvalsh(a).min() > 0
        assert np.linalg.eigvalsh(m).min() > 0
        expected = np.linalg.solve(a, rhs)
        x, steps, residual = minimize(op, rhs, precondition)
        assert steps < len(x)
        np.testing.assert_allclose(x, expected, atol=5e-8, rtol=1e-7)
        return x, steps, residual

    monkeypatch.setattr(slot, "_minimize", check)
    result = slot.solve_level(slot_spec(offset=1.4), 2, frozen_trace=frozen)
    assert result["energy_work_relative"] < 1e-8


def test_axis_cache_tracks_boundary_condition_coordinates_and_is_read_only():
    slot._cached_modes.cache_clear()
    x = np.array([0, 0.1, 0.4, 0.55, 0.9, 1.6])
    a, k, v = slot._modes(x, True)
    np.testing.assert_allclose(v.T @ a, np.eye(5), atol=1e-13)
    assert slot._modes(x.copy(), True)[0] is a
    assert slot._modes(x)[0].shape == (6, 4)
    assert not k.flags.writeable and not v.flags.writeable
    with pytest.raises(ValueError):
        a[0, 1] *= 2
    x[1] += 1e-4
    assert not np.array_equal(k, slot._modes(x, True)[1])
    assert slot._cached_modes.cache_info().hits == 1
