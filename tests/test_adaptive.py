"""Checks on pilot refinement independent of the final DC acceptance screen."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
import shapely as sh

from pcbphys.adaptive import _mark, _quality_mesh, _split
from pcbphys.elements import _subdivide
from pcbphys.evaluate import Network, solve
from pcbphys.mesh import MeshBudgetExceeded, mesh_layer, nested_node_count
from pcbphys.schema import Job

EX = Path(__file__).resolve().parents[1] / "examples"


def example(stem="via_pair", **settings):
    data = json.loads((EX / f"{stem}.json").read_bytes())
    data["settings"].update(max_edge_mm=0.65, levels=2, max_nodes=80_000, adaptive_passes=4)
    data["settings"].update(settings)
    return data


def test_pilot_is_not_a_verification_level():
    j = example(levels=1)
    r = solve(j).report
    assert r["status"] == "abstain" and "mesh_refinement_missing" in r["quality"]["reasons"]
    assert len(r["quality"]["levels"]) == 1
    assert any("Flux-adaptive" in v for v in r["warnings"])
    with pytest.raises(ValueError, match="accepted"):
        Network.from_report(r)
    impossible = solve(example(relative_tolerance=0, absolute_tolerance_ohm=0)).report
    assert impossible["status"] == "abstain"
    assert "mesh_change_exceeds_tolerance" in impossible["quality"]["reasons"]


def test_pilot_on_analytical_uniform_strip():
    r = solve(example("strip", adaptive_passes=2)).report
    assert r["status"] == "ok"
    assert r["z_ohm"][0][0] == pytest.approx(1.724e-8 * 20 / 6 / 35e-6, rel=1e-9)
    assert r["h_ohm"][0][0] == pytest.approx(1.724e-8 * 14 / 6 / 35e-6, rel=1e-9)
    assert r["quality"]["variational_bounds"]["passed"]


def test_multiple_drives_branch_kcl_and_cache_isolation(native_core):
    j = example(adaptive_passes=5, levels=3)
    expected = solve(j).report
    standard = example(adaptive_passes=0)
    with native_core.activate():
        before = solve(standard).report
        result = solve(j).report
        after = solve(standard).report
    assert before == after
    for r in (expected, result):
        assert r["status"] == "ok"
        levels = r["quality"]["levels"]
        assert len(levels) == 3 and levels[-1]["mesh_nodes"] <= j["settings"]["max_nodes"]
        assert [x["triangles"] for x in levels] == [levels[0]["triangles"] * 4**i for i in range(3)]
        assert all(x["checks"]["passed"] for x in levels)
        assert all(c["mesh_check"]["passed"] for c in r["cases"])
        assert r["quality"]["flux_indicator"]["passed"]
        network = Network.from_report(r)
        assert network.batch(np.array([[1.0, 0.2]])).accepted[0]
        top = [x["a_per_a"] for x in r["links"] if x["layers"][0] == "F.Cu"]
        np.testing.assert_allclose(np.sum(top, axis=0), [1, 1], atol=1e-8)
    np.testing.assert_allclose(expected["z_ohm"], result["z_ohm"], rtol=1e-6)
    np.testing.assert_allclose(expected["h_ohm"], result["h_ohm"], rtol=1e-6)


def test_area_region_and_boundary_invariants_after_local_refinement():
    p = sh.Polygon(
        [(0, 0), (9, 0), (9, 3), (3, 3), (3, 6), (0, 6)], holes=[[(1, 1), (2, 1), (2, 2), (1, 2)]]
    )
    q = sh.box(10, 0, 11, 2)
    contact = sh.box(2.4, 0.7, 3.6, 2.9)
    original = mesh_layer({"A": p, "B": q}, {"tap": ("A", contact)}, 0.9)
    t = original.triangles.copy()
    m = _quality_mesh(original, 0.9)
    for _ in range(2):
        center = m.xy_mm[m.triangles].mean(axis=1)
        split, extra = _mark(m, (center[:, 0] < 3.4) & (center[:, 1] < 2))
        m = _quality_mesh(_split(m, split, extra), 0.9)
    assert np.array_equal(t, original.triangles)
    assert len(m.xy_mm) > len(original.xy_mm)
    coords = m.xy_mm[m.triangles]
    a, b, c = coords.transpose(1, 0, 2)
    assert np.all((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) > (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))
    assert np.max(np.linalg.norm(coords - np.roll(coords, 1, axis=1), axis=2)) <= 0.9 + 1e-10
    faces = sh.polygons(coords)
    assert sh.coverage_is_valid(faces)
    for label, shape in [("A", p), ("B", q)]:
        union = sh.coverage_union_all(faces[m.triangle_nets == label])
        assert union.symmetric_difference(shape).area < 1e-10
    region = sh.coverage_union_all(faces[m.region_triangles["tap"]])
    assert region.symmetric_difference(contact).area < 1e-10
    child = m
    for levels in (1, 2, 3):
        assert nested_node_count(m, levels) == len(child.xy_mm)
        child = _subdivide(child, 1_000_000)


def test_cannot_ignore_budget_or_switch_barrel_model():
    with pytest.raises(ValueError, match="max_nodes"):
        solve(example(levels=3, max_nodes=3000))
    j = example()
    j["vias"][0]["model"] = "shell"
    with pytest.raises(ValueError, match="axial"):
        solve(j)
    for value in (-1, 17, True):
        with pytest.raises(ValueError):
            Job.model_validate(example(adaptive_passes=value))


def test_default_job_wire_format_unchanged():
    job = json.loads((EX / "strip.json").read_bytes())
    data = Job.model_validate(job)
    assert "adaptive_passes" not in data.model_dump()["settings"]
    assert "adaptive_passes" not in json.loads(data.model_dump_json())["settings"]
    assert (
        Job.model_validate(example(adaptive_passes=0)).model_dump()["settings"]["adaptive_passes"] == 0
    )


@pytest.mark.parametrize("passes", [0, 2])
def test_budget_diagnostic_matches_actual_nested_nodes_before_solving(monkeypatch, passes):
    from pcbphys import adaptive, evaluate

    spec = example(adaptive_passes=0, levels=3)
    expected = solve(spec).report["quality"]["levels"][-1]["mesh_nodes"]

    def unexpected(*args):
        pytest.fail("Detected an impossible refinement only after starting a voltage solve")

    monkeypatch.setattr(evaluate, "solve_system", unexpected)
    monkeypatch.setattr(adaptive, "solve_system", unexpected)
    spec["settings"].update(max_nodes=expected - 1, adaptive_passes=passes)
    with pytest.raises(MeshBudgetExceeded) as lack:
        solve(spec)
    assert sum(lack.value.sheet_nodes.values()) == expected
    assert lack.value.code == "mesh_budget_exceeded"
