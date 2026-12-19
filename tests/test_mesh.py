"""Independent geometric checks of complete P1 meshes and contact partitions."""

import numpy as np
import pytest
import shapely as shp
from shapely.affinity import rotate

from pcbphys.mesh import mesh_layer


def _check(copper, regions, h, **kwargs):
    mesh = mesh_layer(copper, regions, h, **kwargs)
    xy, tri = mesh.xy_mm, mesh.triangles
    assert xy.shape[1:] == (2,) and tri.shape[1:] == (3,)
    assert np.issubdtype(tri.dtype, np.integer) and np.issubdtype(xy.dtype, np.floating)
    assert np.array_equal(np.unique(tri), np.arange(len(xy)))
    assert len(mesh.triangle_nets) == len(tri) and mesh.triangle_nets.dtype.kind == "U"
    assert np.isfinite(xy).all()
    points = xy[tri]
    assert np.linalg.norm(points - points[:, [1, 2, 0]], axis=2).max() <= h * (1 + 2e-12)
    polys = shp.polygons(points)
    assert shp.is_ccw(shp.get_exterior_ring(polys)).all()
    # GEOS checks non-overlap and identical edge subdivision on both sides.
    assert shp.coverage_is_valid(polys)
    for name, poly in copper.items():
        combined = shp.coverage_union_all(polys[mesh.triangle_nets == name])
        assert (combined ^ poly).area <= 1e-9 * poly.area
    assert mesh.region_triangles.keys() == regions.keys()
    for name, (net, poly) in regions.items():
        ids = mesh.region_triangles[name]
        assert np.array_equal(ids, np.unique(ids)) and (mesh.triangle_nets[ids] == net).all()
        assert (shp.coverage_union_all(polys[ids]) ^ poly).area <= 1e-9 * poly.area
        # Area-weighted P1 integration of x and y gives the analytical centroid.
        centroid = np.average(points[ids].mean(axis=1), weights=shp.area(polys[ids]), axis=0)
        np.testing.assert_allclose(centroid, poly.centroid.coords[0], atol=1e-10, rtol=1e-10)
    return mesh


def test_concave_holes_and_partial_straight_electrode():
    outline = shp.Polygon([(0, 0), (6, 0), (6, 1), (2, 1), (2, 4), (0, 4), (0, 2.65), (0, 1.15)])
    hole = shp.Point(1.15, 2.0).buffer(0.365, quad_segs=12)
    plate = outline - hole
    annulus = shp.Point(1.15, 2.0).buffer(0.53) - hole
    mesh = _check({"PWR": plate}, {"pad": ("PWR", annulus)}, 0.28)
    nodes = {tuple(p) for p in mesh.xy_mm}
    assert {(0, 2.65), (0, 1.15)} <= nodes
    assert set(hole.exterior.coords) <= nodes


def test_inserted_collinear_electrode_endpoints_remain_mesh_vertices():
    # The caller splits a non-axis-aligned copper edge with two points. Neither
    # endpoint creates a corner, yet both must survive meshing exactly.
    plate = rotate(shp.box(0, 0, 10, 2), 25)
    a, b = np.asarray(plate.exterior.coords)[:2]
    endpoints = [a + (b - a) * fraction for fraction in (0.2, 0.8)]
    split = shp.snap(plate, shp.MultiPoint(endpoints), 1e-8)
    mesh = _check({"A": split}, {}, 0.4)
    assert set(map(tuple, endpoints)) <= set(map(tuple, mesh.xy_mm))


def test_multiple_overlapping_nested_and_identical_regions():
    plate = shp.box(0, 0, 7, 4)
    left = shp.box(0, 0, 2, 4)
    regions = {
        "L": ("A", left),
        "copy": ("A", left),
        "R": ("A", shp.box(2, 0, 6, 4)),
        "inside": ("A", shp.box(0.3, 1, 1.9, 2.2)),
        "cross": ("A", shp.box(1, 1.5, 3.5, 3)),
        "all": ("A", plate),
        "corner": ("A", shp.box(6, 3.5, 7, 4)),
    }
    mesh = _check({"A": plate}, regions, 0.41)
    ids = mesh.region_triangles
    np.testing.assert_array_equal(ids["L"], ids["copy"])
    assert not np.intersect1d(ids["L"], ids["R"]).size
    assert set(ids["inside"]) < set(ids["L"])
    assert len(ids["all"]) == len(mesh.triangles)


def test_islands_and_nets_with_narrow_gaps_stay_disconnected():
    # Even a gap of one representable coordinate must not merge node maps.
    a = shp.box(0, 0, 2, 1)
    b = shp.box(np.nextafter(2.0, 3.0), 0, 4, 1)
    c = shp.box(-2.001, 0, -0.001, 1)
    copper = {"signal": shp.MultiPolygon([a, b]), "GND": c}
    both = shp.MultiPolygon([shp.box(0, 0, 1, 0.5), shp.box(3, 0, 4, 0.5)])
    m = _check(copper, {"both": ("signal", both)}, 0.34)
    middle = m.xy_mm[m.triangles].mean(axis=1)[:, 0]
    nodes = [
        set(m.triangles[mask].ravel()) for mask in (middle < 0, (middle > 0) & (middle < 2), middle > 2)
    ]
    assert sum(map(len, nodes)) == len(m.xy_mm)


def test_nested_island_in_hole():
    ring = shp.box(0, 0, 6, 6) - shp.box(1, 1, 5, 5)
    center = shp.box(2, 2, 4, 4)
    m = _check({"net": shp.MultiPolygon([ring, center])}, {"inner": ("net", center)}, 0.51)
    inside = m.region_triangles["inner"]
    outside = np.setdiff1d(np.arange(len(m.triangles)), inside)
    assert not np.intersect1d(m.triangles[inside], m.triangles[outside]).size


def test_almost_coincident_clipped_contacts_on_angled_copper():
    plate = rotate(shp.box(0, 0, 10, 2), 25)
    regions = {
        "L": ("A", plate & shp.box(-2, -10, 2, 10)),
        "R": ("A", plate & shp.box(8, -10, 12, 10)),
        "middle": ("A", plate & shp.box(2 + 1e-14, -10, 8, 10)),
    }
    _check({"A": plate}, regions, 0.25)


def test_long_thin_diagonal_uses_trace_extent_instead_of_bounding_box_area():
    plate = rotate(shp.box(0, 0, 100, 0.025), 43)
    mesh = _check({"trace": plate}, {}, 0.1, max_nodes=6000)
    assert len(mesh.xy_mm) <= 6000


def test_stable_output_for_reordered_and_reversed_inputs():
    a, b = shp.box(0, 0, 5, 2), shp.box(7, 0, 10, 2)
    l, r = shp.box(0, 0, 1, 1), shp.box(2, 0, 4, 1.25)
    one = mesh_layer({"a": a, "b": b}, {"l": ("a", l), "r": ("a", r)}, 0.37)
    two = mesh_layer(
        {"b": b.reverse(), "a": a.reverse()},
        {"r": ("a", r.reverse()), "l": ("a", l.reverse())},
        0.37,
    )
    for field in ("xy_mm", "triangles", "triangle_nets"):
        np.testing.assert_array_equal(getattr(one, field), getattr(two, field))
    for name in one.region_triangles:
        np.testing.assert_array_equal(one.region_triangles[name], two.region_triangles[name])


@pytest.mark.parametrize("xy", [(0.2, 0.5), (1, 0), (1, 1)])
def test_other_net_overlap_edge_or_point_is_a_short(xy):
    with pytest.raises(ValueError, match=r"short.*VCC.*GND"):
        mesh_layer({"VCC": shp.box(0, 0, 1, 1), "GND": shp.box(*xy, 2, 2)}, {}, 0.5)


@pytest.mark.parametrize(
    "plate",
    [
        shp.MultiPolygon([shp.box(0, 0, 1, 1), shp.box(1, 1, 2, 2)]),
        shp.box(0, 0, 5, 5) - shp.Polygon([(2, 0), (1, 1), (2, 2), (3, 1)]),
    ],
)
def test_same_net_point_contact_is_ambiguous(plate):
    assert plate.is_valid
    with pytest.raises(ValueError, match="point contact"):
        mesh_layer({"A": plate}, {}, 0.5)


@pytest.mark.parametrize(
    "plate",
    [
        shp.Point(1, 1),
        shp.Polygon(),
        shp.Polygon([(0, 0), (2, 2), (2, 0), (0, 2)]),
        shp.Polygon([(1, 2, 3), (4, 0, 2), (6, 3, 1)]),
    ],
)
def test_invalid_copper(plate):
    with pytest.raises(ValueError, match="copper"):
        mesh_layer({"A": plate}, {}, 0.5)


@pytest.mark.parametrize(
    "region",
    [
        ("B", shp.box(0, 0, 1, 1)),
        ("A", shp.box(0, 0, 4, 4)),
        ("A", shp.box(0.2, 0.2, 1.01, 0.5)),
        ("A", shp.Polygon()),
    ],
)
def test_contact_must_be_a_clipped_area_on_its_net(region):
    with pytest.raises(ValueError, match="contact"):
        mesh_layer({"A": shp.box(0, 0, 1, 1)}, {"contact": region}, 0.2)


@pytest.mark.parametrize("h", [0, -1, np.inf, np.nan, True, None])
def test_invalid_edge(h):
    with pytest.raises(ValueError, match="max_edge_mm"):
        mesh_layer({}, {}, h)


def test_node_budget_and_poor_conditioning_fail_closed():
    with pytest.raises(ValueError, match="max_nodes"):
        mesh_layer({"A": shp.box(0, 0, 5, 5)}, {}, 1e-10, max_nodes=10)
    with pytest.raises(ValueError, match="max_nodes"):
        mesh_layer({"A": shp.box(0, 0, 1, 1), "B": shp.box(2, 2, 3, 3)}, {}, 5, max_nodes=7)
    with pytest.raises(ValueError, match="conditioned|Degenerate"):
        mesh_layer({"A": shp.box(0, 0, 1, 1e-10)}, {}, 1)


def test_empty_layer():
    m = mesh_layer({}, {}, 1)
    assert m.triangles.shape == (0, 3)
    assert m.xy_mm.shape == (0, 2)
    assert m.triangle_nets.shape == (0,) and m.region_triangles == {}
