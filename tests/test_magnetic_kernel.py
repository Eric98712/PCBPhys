"""Independent dimensional and symmetry tests for magnetic integrals."""

import numpy as np
import pytest
from benchmarks.magnetic_reference import cylindrical, reference, wire
from scipy.special import roots_legendre

from pcbphys.board.magnetic import _field, _parents, _previous
from pcbphys.board.magnetic_grid import _Grid, _transfer
from pcbphys.board.magnetic_kernel import _green, _patch, _volume, barrels, sheets
from pcbphys.board.magnetic_sparse import _restrict, interactions, merge
from pcbphys.evaluate import solve
from pcbphys.schema import Layer


def test_reference_wires_and_split_barrel():
    result = reference()
    assert result["max_relative_error"] < 2e-7
    assert result["sparse_max_abs_nh"] < 1e-6
    assert result["independent_nh"][0] == pytest.approx(20.104161905, abs=1e-8)
    assert result["independent_nh"][3] == pytest.approx(0.677783927, abs=1e-8)


def test_coincident_sheet_and_cubic_volume_are_finite():
    assert _patch(0, 0, 0) == pytest.approx(4 * np.arcsinh(1) + 4 / 3 * (1 - np.sqrt(2)), abs=2e-14)
    assert _green(1, 1, 1, 0, 1, 1)[0, 0] == pytest.approx(1.8823126444, abs=2e-9)


@pytest.mark.parametrize("thick", [0.03, 0.35, 1.4, 3.0, 8.0])
def test_coincident_depth_extremes(thick):
    assert _green(1, 1, 1, 0, thick, thick)[0, 0] == pytest.approx(
        10 * wire(1, 1, thick, order=100), abs=1e-9
    )


@pytest.mark.parametrize("z,a,b", [(0.0, 0.35, 0.35), (1.5, 0.7, 0.35), (8.9, 1.5, 2.0)])
def test_far_kernel_has_no_visible_jump_at_switch(z, a, b):
    y, x = np.indices((19, 19), dtype=float)
    exact = _volume(x.ravel(), y.ravel(), z, a, b, 32).reshape(x.shape)
    np.testing.assert_allclose(_green(19, 19, 1.0, z, a, b), exact, rtol=1.5e-6)


@pytest.mark.parametrize("n", [1, 7, 12, 19])
def test_rectangular_coils_no_periodic_image_or_axis_bias(n):
    layer = Layer(id="A", z_mm=0, thickness_um=35)
    # Unit current in a 0.1 mm square cell row, one transverse unit port.
    values = np.zeros((1, 3, 2, 3, n))
    values[0, 0, 0, 0] = 0.1
    values[0, 1, 0, 2] = -0.1
    values[0, 2, 1, 0] = 0.1
    m = sheets(values, [layer], 0.1)[0][1]
    assert m[0, 1] == pytest.approx(-wire(0.1 * n, 0.1, 0.035, dy=0.2), rel=2e-7)
    assert m[0, 0] == pytest.approx(wire(n * 0.1, 0.1, 0.035), rel=2e-7)
    assert m[0, 2] == m[1, 2] == 0
    assert np.linalg.eigvalsh(m).min() > 0
    np.testing.assert_allclose(sheets(values.swapaxes(-1, -2), [layer], 0.1)[0][1], m, atol=1e-13)
    scaled = layer.model_copy(update={"thickness_um": 105.0})
    np.testing.assert_allclose(sheets(3 * values, [scaled], 0.3)[0][1], 3 * m, atol=1e-11)


@pytest.mark.parametrize("distance", [0.49, 1.6, 3.6, 23.2])
def test_barrel_interaction_by_independent_angular_quadrature(distance):
    length, ra, rb = 1.6, 0.17, 0.23
    xy, z = np.array([[0, 0], [distance, 0]]), np.tile([0, length], (2, 1))
    m = barrels(xy, z, np.array([ra, rb]), np.eye(2), 32)
    points, w = roots_legendre(110)
    phi = np.exp(1j * np.pi * points)
    rho = np.abs(distance + ra * phi[:, None] - rb * phi)
    mutual = 0.05 * w @ (length * np.arcsinh(length / rho) - np.hypot(length, rho) + rho) @ w
    assert m[0, 1] == pytest.approx(mutual, rel=1e-6)
    assert m[1, 1] == pytest.approx(cylindrical(length, rb), abs=1e-12)
    np.testing.assert_allclose(m, m.T)
    reverse = barrels(xy, z, np.array([ra, rb]), np.diag([1, -1]), 32)
    np.testing.assert_allclose(reverse, m * [[1, -1], [-1, 1]])


def test_split_barrel_branches_include_mutual_terms_and_signs():
    z = np.array([[0.0, 0.15], [0.15, 1.3], [1.3, 1.6]])
    m = barrels(np.zeros((3, 2)), z, np.full(3, 0.18), np.eye(3), 32)
    assert np.all(m > 0)
    assert m.sum() == pytest.approx(cylindrical(1.6, 0.18), rel=1e-12)
    a = np.array([1.0, -0.8, 0.2])
    value = barrels(np.zeros((3, 2)), z, np.full(3, 0.18), a[:, None], 32)
    assert value[0, 0] == pytest.approx(a @ m @ a, abs=1e-12)


def test_barrel_chunking_and_distant_segments():
    n = 71
    xy = np.column_stack((np.arange(n) * 1.1, np.zeros(n)))
    args = (xy, np.tile([0, 0.3], (n, 1)), np.full(n, 0.1))
    basis = np.random.default_rng(41).normal(size=(n, 3))
    direct = barrels(*args, np.eye(n), 16)
    np.testing.assert_allclose(barrels(*args, basis, 16), basis.T @ direct @ basis, atol=1e-12)
    for i in [0, 23, 65]:
        small = barrels(*(a[[i, -1]] for a in args), np.eye(2), 16)
        assert direct[i, -1] == pytest.approx(small[0, 1], rel=1e-12)


def test_sparse_interpolation_keeps_moments_and_signs(monkeypatch):
    from pcbphys.board import magnetic_sparse

    rng = np.random.default_rng(2040)
    cells = merge(rng.integers(0, 118, size=(75, 2)), rng.normal(size=(75, 2, 2)))
    reduced = _restrict(cells)
    for i in range(8):
        u = (cells.xy / 120) ** i
        v = ((2 * reduced.xy - 8) / 120) ** i
        for x, y in zip(u.T, v.T, strict=True):
            np.testing.assert_allclose(
                np.einsum("i,ijp->jp", x, cells.data),
                np.einsum("i,ijp->jp", y, reduced.data),
                atol=1e-11,
            )
    layers = [Layer(id="a", z_mm=0.0, thickness_um=70)]
    m = interactions([cells], layers, 0.04, force_depth=0)[0][0][1]
    result, depth, change = interactions([cells], layers, 0.04, force_depth=2, compare=True)
    assert depth == 2 and 0 < np.max(np.abs(change)) < 0.001
    m2 = result[0][1]
    monkeypatch.setattr(magnetic_sparse, "_RADIUS", 14)
    m14 = interactions([cells], layers, 0.04, force_depth=2)[0][0][1]
    np.testing.assert_allclose(m2 - m14, change, atol=1e-10)
    np.testing.assert_allclose(m2, m, atol=1e-6, rtol=3e-6)


def test_native_cuts_can_span_more_than_131072_board_cells(native_core):
    grid = _Grid(np.arange(601, dtype=float), np.arange(501, dtype=float))
    pts = np.array([[[0, 0], [2, 0], [0, 2]], [[598, 498], [600, 498], [598, 500]]], float)
    area = np.array([2.0, 2.0])
    reference, a, _ = _transfer(grid, pts, area)
    with native_core.activate():
        active, b, _ = _transfer(grid, pts, area)
    np.testing.assert_array_equal(reference, active)
    np.testing.assert_allclose(a.toarray(), b.toarray())
    np.testing.assert_allclose(np.asarray(a.sum(axis=0))[0], area)
    assert len(active) == 6


def test_dc_to_volume_on_exact_broadside_pair():
    # Edge excitation makes the linear FE field exact on every nested mesh.
    job = {
        "format": "pcbphys.dc/1",
        "name": "two uniform conductors",
        "layers": [],
        "copper": [],
        "contacts": [],
        "ports": [],
        "settings": {"max_edge_mm": 0.45, "levels": 2},
    }
    for i, name in enumerate(("top", "bottom")):
        job["layers"].append({"id": name, "z_mm": 0.2 * i, "thickness_um": 35})
        job["copper"].append(
            {"layer": name, "net": name, "outline_mm": [[0, 0], [10, 0], [10, 0.4], [0, 0.4]]}
        )
        for suffix, x in (("a", 0), ("b", 10)):
            job["contacts"].append(
                {"id": name + suffix, "layer": name, "net": name, "edge_mm": [[x, 0], [x, 0.4]]}
            )
        job["ports"].append({"id": name, "positive": name + "a", "negative": name + "b"})
    dc = solve(job)
    assert dc.report["status"] == "ok"
    m, deltas, grid, _ = _field(dc.board.job, dc.solution, 0.05, refine=True)
    np.testing.assert_allclose(m[0], [wire(10, 0.4, 0.035), wire(10, 0.4, 0.035, dz=0.2)], rtol=5e-7)
    np.testing.assert_allclose(grid["sheet_norm"], np.eye(2) * 25, atol=1e-10)
    np.testing.assert_allclose(grid["projected_norm"], grid["sheet_norm"], atol=1e-10)
    assert abs(deltas["cell"]).max() < 1e-6
    meshes = _parents(dc.board, dc.solution.domain)
    coarse = _previous(dc.board, meshes, dc.solution.z)
    np.testing.assert_allclose(_field(dc.board.job, coarse, 0.05, refine=False), m, atol=1e-9)
    dc.solution.domain.triangles[3, 0] += 1
    with pytest.raises(ArithmeticError, match="children"):
        _parents(dc.board, dc.solution.domain)
