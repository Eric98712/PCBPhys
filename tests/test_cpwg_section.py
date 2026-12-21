"""Grounded side walls, symmetry, mesh convergence and local saved fill extraction."""

from pathlib import Path

import numpy as np
import pytest
from route_coupons import coupon
from scipy.constants import c, epsilon_0
from scipy.special import ellipk

from pcbphys import board, si
from pcbphys.si.section import extract


def modes(kind, g, cp, *, t=0.035, n=12, **extra):
    field = extract(
        kind=kind,
        width_mm=0.14,
        height_mm=0.0994,
        thickness_mm=t,
        gap_mm=g,
        coplanar_gap_mm=cp,
        er=4.45,
        resolution=n,
        extent=48,
        **extra,
    )
    cv = np.linalg.eigvalsh(field.c0_f_m)
    cm = np.linalg.eigvalsh(field.c_f_m)
    z = 1 / (c * np.sqrt(cv * cm))
    assert np.all(cm >= cv)
    assert field.diagnostics["charge_balance_rel"] < 1e-7
    assert field.diagnostics["energy_charge_rel"] < 1e-7
    if cp is not None:
        assert field.diagnostics["boundary"] == "grounded_coplanar"
    return cm[-1], z[-1] * (2 if g else 1)


@pytest.mark.parametrize("kind", ["microstrip", "stripline"])
@pytest.mark.parametrize("g", [None, 0.154])
@pytest.mark.parametrize("t", [0, 0.035])
def test_physical_order_and_far_limit(kind, g, t):
    near, mid, wide, far, ordinary = [modes(kind, g, d, t=t) for d in (0.045, 0.10, 0.20, 5.0, None)]
    assert near[0] > mid[0] > wide[0] and near[1] < mid[1] < wide[1]
    assert far == pytest.approx(ordinary, rel=0.01, abs=0)
    assert near == pytest.approx(modes(kind, g, 0.045, t=t, n=20), rel=0.01, abs=0)


def test_layered_and_native_fallback(native_core):
    kwargs = {"upper_plies": ((0.08, 3.6), (0.1, 4.1)), "side_er": 4.2}
    ref = modes("stripline", 0.154, 0.11, **kwargs)
    with native_core.activate():
        assert modes("stripline", 0.154, 0.11, **kwargs) == pytest.approx(ref, rel=1e-9, abs=0)
    for bad in (0, -0.1, float("nan"), True, [0.1, 0.2]):
        with pytest.raises(ValueError):
            modes("microstrip", None, bad)


@pytest.mark.parametrize("gap", [0.05, 0.1, 0.2])
def test_symmetric_sheet_against_conformal_mapping(gap):
    # Zero-thickness strip between two identical dielectric slabs with flat
    # grounded backing. Reflection doubles the one-sided conformal capacitance.
    h, a = 0.0994, 0.07
    k = np.tanh(np.pi * a / (2 * h)) / np.tanh(np.pi * (a + gap) / (2 * h))
    expected = 4 * epsilon_0 * 4.45 * ellipk(k * k) / ellipk(1 - k * k)
    actual, _ = modes("stripline", None, gap, t=0)
    assert actual == pytest.approx(expected, rel=0.01, abs=0)


def screen(tmp_path, pair=True, *, asymmetric=False, foreign=False, obstruction=False, broken=False):
    tracks = [("P", "F.Cu", [(5, 10), (55, 10)])]
    if pair:
        tracks.append(("N", "F.Cu", [(55, 10.6), (5, 10.6)]))
    job = coupon(tmp_path, 4, tracks)
    spec = job["analyses"]["path"]
    if pair:
        spec.update(nets=["P", "N"], pair={})
    else:
        spec.update(net="P")
    path = Path(job["project"])
    data = path.read_text().rstrip()[:-1] + '\n(net 9 "VDD")'

    def rail(x, u, y, v):
        pts = f"(pts (xy {x} {y}) (xy {u} {y}) (xy {u} {v}) (xy {x} {v}))"
        return f'(zone (net {9 if foreign else 1}) (layer "F.Cu") (polygon {pts}) (filled_polygon (layer "F.Cu") {pts}))'

    top = 10 + (0.6 if pair else 0) + 0.12 + (0.32 if asymmetric else 0.2)
    data += rail(2, 58, 2, 9.68) + rail(2, 20 if broken else 58, top, 18)
    if broken:
        data += rail(21, 58, top, 18)
    if obstruction:
        data += '(segment (start 18 9.78) (end 22 9.78) (width 0.08) (layer "F.Cu") (net 9))'
    path.write_text(data + ")")
    return board.solve(job)


@pytest.mark.parametrize("pair", [False, True])
def test_local_rails_and_direct_solver(tmp_path, pair):
    report = screen(tmp_path, pair)
    row = report["analyses"]["path"]
    r = row["result"]
    assert r is not None, row
    (w,) = r["summary"]["windows"]
    assert w["basis"] == "grounded_coplanar" and not w["signoff_eligible"]
    assert w["geometry"]["coplanar_gap_mm"] == [0.2, 0.2]
    direct = si.solve(
        {
            "format": "pcbphys.si/1",
            "name": "explicit CPWG",
            "stackup": {"kind": "microstrip", "height_mm": 0.16, "thickness_mm": 0.035, "er": 4.1},
            "segments": [
                {
                    "width_mm": 0.24,
                    "gap_mm": 0.36 if pair else None,
                    "coplanar_gap_mm": 0.2,
                    "length_mm": 50.0,
                }
            ],
            "loss": {"model": "lossless"},
            "reference_ohm": 50.0,
            "sweep": {"points": 51, "stop_hz": 900e6},
        }
    )
    assert direct["status"] == "ok"
    section = direct["sections"][0]
    if pair:
        assert w["z_diff_ohm"] == pytest.approx(section["differential_ohm"], rel=1e-6)
    else:
        assert w["z0_ohm"] == pytest.approx(section["z_quasistatic_ohm"][0], rel=1e-6)
        path = tmp_path / "screen.s2p"
        board.write_route_touchstone(report, path, analysis="path", window=w["id"])
        assert "CPWG ideal ground each side at 0.2 mm" in path.read_text()


@pytest.mark.parametrize("option", ["asymmetric", "foreign"])
def test_no_invented_ground(tmp_path, option):
    row = screen(tmp_path, **{option: True})["analyses"]["path"]
    assert not row["result"]["summary"]["windows"]
    assert "nearby_copper" in row["reasons"]


@pytest.mark.parametrize("option", ["broken", "obstruction"])
def test_rails_do_not_hide_interruption_or_foreign_metal(tmp_path, option):
    row = screen(tmp_path, **{option: True})["analyses"]["path"]
    wins = row["result"]["summary"]["windows"]
    assert len(wins) >= 2 and "nearby_copper" in row["reasons"]
    assert all(w["end_mm"][0] < 20 or w["start_mm"][0] > 21 for w in wins)
