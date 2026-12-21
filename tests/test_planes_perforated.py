"""Shared voids in a single power/return pair, tested through both public APIs."""

from __future__ import annotations

import numpy as np
import pytest
import shapely as shp
from benchmarks import planes_reference as ref

from pcbphys import planes
from pcbphys.contract import decode
from pcbphys.pdn.cavity import Unsupported
from pcbphys.planes import analysis


def _box(left, bottom, right, top):
    return [[left, bottom], [right, bottom], [right, top], [left, top]]


def _circle(x, y, radius):
    return [list(p) for p in shp.Point(x, y).buffer(radius, quad_segs=6).exterior.coords[:-1]]


def _coupon(case):
    # The centre of the first longitudinal mode carries large sheet current.
    # Keep both finite ports, the dielectric and the outside edges fixed.
    task = decode((ref.JOBS / "rectangle.json").read_bytes())
    job = task["pdn"]
    plane = job["plane"]
    plane["outline_mm"] = _box(10, 28, 110, 52)
    plane["tan_delta"] = 0.02
    if case == "single":
        plane["holes_mm"] = [_circle(60, 40, 6)]
    elif case == "array":
        plane["holes_mm"] = [
            _circle(60 + 2.4 * i, 40 + 2.4 * j, 0.8)
            for i in (-1.5, -0.5, 0.5, 1.5)
            for j in (-2.5, -1.5, -0.5, 0.5, 1.5, 2.5)
        ]
    for port in job["ports"]:
        port["size_mm"] = [4, 4]
    job["probes"] = [
        {"id": name, "drive": "IN", "observe": observe, "target_mohm": 1000}
        for name, observe in (("self", "IN"), ("transfer", "OUT"))
    ]
    job["sweep"].update(start_hz=100e6, stop_hz=950e6)
    job["settings"].update(max_edge_mm=0.4, max_nodes=80000, mesh_rtol=0.01)
    return task


def _measure(case):
    task = _coupon(case)
    report = planes.solve(task)
    assert report["status"] == "ok", (case, report.get("reason"), report.get("detail"))
    planes.verify(report)
    # Test each frequency separately. The common capacitive 1/f tail would
    # otherwise dominate the mesh error normalization near the self-Z minimum.
    high = planes.impedance(task, [400e6])
    assert np.all(high.spatial_indicator_ohm < 0.01 * np.abs(high.z_ohm))
    task["pdn"]["sweep"]["start_hz"] = 1e6
    low = planes.impedance(task, [1e6])
    # Drive +I and -I. Subtract the two port voltages to cancel the uniform mode.
    drive = np.array([1.0, -1.0])
    reactance = (drive @ low.z_ohm[0] @ drive).imag
    assert low.spatial_indicator_ohm.sum() < 0.01 * reactance
    return report, high, reactance / (2 * np.pi * 1e6)


@pytest.fixture(scope="module")
def solid():
    return _measure("solid")


@pytest.mark.parametrize("case", ["single", "array"])
def test_void_area_current_detour_and_resonance(case, solid):
    baseline, base_z, base_l = solid
    result, high, inductance = _measure(case)
    quality = result["quality"]
    assert quality["mesh_change_relative"] <= 0.01
    assert quality["meshes"][0]["nodes"] > quality["meshes"][1]["nodes"]
    removed = sum(shp.Polygon(r).area for r in result["task"]["pdn"]["plane"]["holes_mm"])
    for mesh in quality["meshes"]:
        assert 2400 - mesh["area_mm2"] == pytest.approx(removed, rel=0.01)
    assert [p["kind"] for p in result["probes"]] == ["self", "transfer"]
    z = high.z_ohm[0]
    assert z[0, 1] == pytest.approx(z[1, 0], rel=0.01)
    assert abs(z[1, 0]) > 1.01 * abs(base_z.z_ohm[0, 1, 0])
    assert inductance > base_l * 1.01
    for peak, base in zip(result["probes"], baseline["probes"], strict=True):
        assert 100e6 < peak["peak_hz"] < 0.99 * base["peak_hz"] < 950e6
        assert peak["peak_mohm"] > 0


def test_native_solves_the_same_perforated_mesh(native_core, monkeypatch):
    expected, reference, inductance = _measure("array")

    def unexpected(*args):
        pytest.fail("Native perforated planes fell back to the reference FEM")

    monkeypatch.setattr(analysis, "reference_model", unexpected)
    with native_core.activate():
        report, actual, native_l = _measure("array")
        bad = _coupon("single")
        bad["pdn"]["ports"][0]["at_mm"] = [60, 40]
        assert planes.solve(bad)["reason"] == "port_hole_overlap"
    assert report["backend"] == actual.backend == native_core.identity
    np.testing.assert_allclose(actual.z_ohm, reference.z_ohm, rtol=0.01)
    assert native_l == pytest.approx(inductance, rel=0.01)
    for p, q in zip(report["probes"], expected["probes"], strict=True):
        assert p["peak_hz"] == pytest.approx(q["peak_hz"], rel=0.01)
        assert p["peak_mohm"] == pytest.approx(q["peak_mohm"], rel=0.01)


@pytest.mark.parametrize(
    ("settings", "reason"),
    [({"max_nodes": 50000}, "mesh_unavailable"), ({"max_edge_mm": 1.5}, "mesh_convergence")],
)
def test_rim_refinement_honours_node_budget_and_mesh_tolerance(settings, reason):
    task = _coupon("array")
    task["pdn"]["settings"].update(settings)
    report = planes.solve(task)
    assert report["status"] == "abstain" and report["reason"] == reason
    assert report["probes"] == report["markers"] == []


@pytest.mark.parametrize(
    ("holes", "reason"),
    [
        ([_box(120, 35, 124, 40)], "invalid_holes"),
        ([_box(55, 25, 65, 30)], "invalid_holes"),
        ([[[55, 30], [60, 28], [65, 30]]], "invalid_holes"),
        ([_box(55, 34, 62, 44), _box(60, 40, 65, 46)], "invalid_holes"),
        ([_box(55, 34, 60, 40), _box(60, 40, 65, 46)], "invalid_holes"),
        ([_box(55, 34, 65, 46), _box(59, 39, 61, 41)], "invalid_holes"),
        ([[[55, 35], [65, 45], [55, 45], [65, 35]]], "invalid_holes"),
        ([_box(26, 39, 28, 41)], "port_hole_overlap"),
        ([_box(27, 39, 28, 41)], "port_hole_overlap"),
        ([_box(24, 39, 26, 41)], "port_hole_overlap"),
        ([_box(55, 28.1, 65, 45)], "thin_gap"),
        ([_box(55, 34, 60, 46), _box(60.1, 34, 65, 46)], "thin_gap"),
    ],
)
def test_bad_holes_withhold_both_sweep_and_matrix(holes, reason):
    task = _coupon("solid")
    task["pdn"]["plane"]["holes_mm"] = holes
    report = planes.solve(task)
    assert report["status"] == "abstain" and report["reason"] == reason
    assert not report["probes"] and not report["markers"] and "frequency_hz" not in report
    with pytest.raises(Unsupported) as caught:
        planes.impedance(task, [400e6])
    assert caught.value.reason == reason
