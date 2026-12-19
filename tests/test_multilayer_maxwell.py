"""Analytic and numerical cross-checks of the optional Maxwell references."""

import numpy as np
import pytest
from scipy.constants import c

pytest.importorskip("skfem")

from benchmarks import multilayer_modes as guide
from benchmarks import multilayer_window_fields as film


def test_homogeneous_guide_has_analytic_tem_modes():
    record = guide.simulate("buried-4", 4, (0, 6, 12))
    for mode in record["modes"].values():
        for row in mode:
            assert row["effective_er"] == pytest.approx(4.2, abs=1e-9, rel=0)
            assert row["phase_delay_ps"] == pytest.approx(50e9 * 4.2**0.5 / c, rel=1e-9)
    np.testing.assert_allclose(record["skew_ps"], 0, atol=1e-7, rtol=0)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("wall", [3.0, 5.0, 8.0])
def test_metal_rectangle_and_reference_box_are_exactly_meshed(wall, reverse):
    geo = guide.GEOMETRIES["buried-6"]
    mesh = guide._mesh(geo, 6, wall, reverse)
    p, q, r = (mesh.p[:, nodes] for nodes in mesh.t)
    v, w = q - p, r - p
    area = np.sum(abs(v[0] * w[1] - v[1] * w[0])) * 0.5
    assert area == pytest.approx(wall * (0.30 + 0.18 + 0.035) - 0.24 * 0.035, abs=1e-12, rel=0)
    for h in (0.30, 0.335):
        y = mesh.p[1, mesh.t]
        assert not np.any((y.min(axis=0) < h - 1e-10) & (y.max(axis=0) > h + 1e-10))


@pytest.mark.parametrize("n,wall", [(3, 3.0), (5, 5.0), (6, 0.99)])
def test_reject_invalid_trial(n, wall):
    with pytest.raises(ValueError):
        guide.simulate("buried-6", n, (0,), wall)


def test_cross_section_shift_survives_mesh_diagonal_reflection():
    narrow = guide.simulate("buried-6", 6, (0, 12), 3.0)
    reverse = guide.simulate("buried-6", 6, (0, 12), 3.0, True)
    wide = guide.simulate("buried-6", 6, (0, 12), 8.0)
    np.testing.assert_allclose(narrow["skew_ps"], reverse["skew_ps"], atol=1e-5, rtol=0)
    assert narrow["skew_ps"][-1] < -0.03 and wide["skew_ps"][-1] > 0.05
    assert narrow["skew_ps"][0] < 0 and wide["skew_ps"][0] < 0


def test_reject_unknown_symmetry_and_out_of_band_probe():
    m = guide._build(guide.GEOMETRIES["buried-6"], 4, 3.0, False)
    with pytest.raises(ValueError, match="symmetry"):
        guide._restrict(m, "TE")
    for f in (0.0, -1.0, 6.0, np.nan):
        with pytest.raises(ValueError, match="restricted"):
            guide._solve(guide._restrict(m, "even"), guide.GEOMETRIES["buried-6"], f)


@pytest.mark.parametrize("gap", [None, 0.25])
def test_additional_coating_and_clearance_comparison(gap):
    spec = {
        "stackup": {
            "thickness_mm": 0.035,
            "height_mm": 0.1,
            "lower_plies": [{"height_mm": 0.1, "er": 4.45}],
        },
        "gap_mm": gap,
        "width_mm": 0.13,
        "guard_mm": 0.508,
    }
    level = film.solve_fields(spec, 4)
    modes = film.mode_values(level)
    count = 1 if gap is None else 2
    for table in level["plates"].values():
        cmat = np.array(table["pf_per_m"])
        assert cmat.shape == (count, count) and np.linalg.eigvalsh(cmat)[0] > 0
        np.testing.assert_allclose(cmat, cmat[::-1, ::-1], rtol=1e-7, atol=1e-8)
        if gap is not None:
            assert cmat[0, 1] < 0
    for i in range(count):
        assert modes["bare"]["z_ohm"][i] > modes["guard"]["z_ohm"][i] > modes["coated"]["z_ohm"][i]
        assert modes["bare"]["delay_ps_per_mm"][i] < modes["coated"]["delay_ps_per_mm"][i]


def test_physical_bounds_on_mode_values():
    record = {"plates": {"bare": {"pf_per_m": [[1.0]]}, "vacuum": {"pf_per_m": [[2.0]]}}}
    with pytest.raises(ArithmeticError, match="permittivity"):
        film.mode_values(record)
