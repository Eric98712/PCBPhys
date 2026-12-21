"""Board-level budget, convergence and reporting contracts for independent tasks."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import jsonschema
import pytest
from tools import release

from pcbphys import board
from pcbphys.board import mesh_policy
from pcbphys.board.__main__ import main
from pcbphys.board.report import render_html
from pcbphys.physics import _summary
from pcbphys.schema import Settings

ROOT = Path(__file__).parents[1]
EX = ROOT / "examples/board"
PLACED = EX / "assembly/placed.json"


def one(path=PLACED, **settings):
    task = json.loads(path.read_bytes())
    name, req = next((k, r) for k, r in task["analyses"].items() if r["kind"] in {"dc", "magnetic"})
    task["analyses"] = {name: req}
    req.setdefault("settings", {}).update(settings)
    return task, req


@pytest.mark.parametrize("path", [PLACED, EX / "magnetic-via.json"])
def test_host_budget_applies_to_implicit_cap_only(path):
    task, row = one(path)
    job = board.BoardTask.model_validate(task)
    assert "auto_mesh" not in next(iter(job.model_dump()["analyses"].values()))
    opt = board.with_auto_mesh(job, 1_600_000)
    request = next(iter(opt.analyses.values()))
    assert request.auto_mesh and request.settings.max_nodes == 1_600_000
    assert next(iter(job.analyses.values())).settings.max_nodes == 250_000
    row["settings"]["max_nodes"] = 450_000
    bounded = board.with_auto_mesh(task, 1_600_000)
    assert next(iter(bounded.analyses.values())).settings.max_nodes == 450_000
    assert (
        next(iter(board.with_auto_mesh(bounded, 350_000).analyses.values())).settings.max_nodes
        == 350_000
    )
    with pytest.raises(ValueError):
        board.with_auto_mesh(task, 2_000_001)
    jsonschema.validate(opt.model_dump(mode="json"), board.schema_for("request"))


@pytest.mark.parametrize(
    "settings,extra",
    [
        ({"adaptive_passes": 0}, {}),
        ({"levels": 1}, {}),
        ({}, {"auto_mesh": False}),
        ({}, {"via_model": "shell"}),
    ],
)
def test_host_may_lower_fixed_task_budget_but_never_opt_it_in(settings, extra):
    task, req = one(**settings)
    req.update(extra)
    if req.get("via_model") == "shell":
        req["settings"].pop("adaptive_passes")
    opt = board.with_auto_mesh(task, 8)
    row = opt.analyses["rail"]
    assert row.auto_mesh is not True and row.settings.max_nodes == 8
    r = board.solve(opt, base_dir=PLACED.parent)["analyses"]["rail"]
    assert r["status"] == "abstain" and "mesh_attempts" not in r["mapping"]
    assert r["reasons"] == ["mesh_budget_exceeded"]


def test_explicitly_incompatible_shell_refinement_is_never_silently_changed():
    task, req = one(adaptive_passes=3)
    req["via_model"] = "shell"
    opt = board.with_auto_mesh(task, 8)
    r = board.solve(opt, base_dir=PLACED.parent)["analyses"]["rail"]
    assert r["reasons"] == ["model_or_input_error"] and "requires axial" in r["detail"]
    assert "mesh_attempts" not in r["mapping"]


@pytest.mark.parametrize("native", [False, True])
def test_budget_retry_retains_physics_and_all_nested_checks(native_core, native):
    from contextlib import nullcontext

    task, req = one(max_nodes=2850)
    with native_core.activate() if native else nullcontext():
        initial = board.solve(task, base_dir=PLACED.parent)["analyses"]["rail"]
        assert initial["reasons"] == ["mesh_budget_exceeded"]
        req["auto_mesh"] = True
        result = board.solve(task, base_dir=PLACED.parent)
    jsonschema.validate(result, board.schema_for("result"))
    a = result["analyses"]["rail"]
    attempts = a["mapping"]["mesh_attempts"]
    assert a["status"] == "ok" and attempts[0]["stage"] == "mesh"
    assert attempts[0]["required_sheet_nodes"] > 2850
    assert attempts[-1]["stage"] == "solve" and len(attempts[-1]["nodes"]) == 2
    assert max(attempts[-1]["nodes"]) <= 2850
    assert all(x["settings"]["max_nodes"] == 2850 for x in attempts)
    assert all(x["settings"]["levels"] == 2 for x in attempts)
    assert all(x["settings"]["relative_tolerance"] == 0.01 for x in attempts)
    assert attempts[-1]["settings"] == a["result"]["specification"]["settings"]
    assert all(v["passed"] for v in a["result"]["quality"]["levels"][-1]["changes"].values())
    short = _summary("board", result)["analyses"]["rail"]
    assert short["dc"]["z_ohm"] == a["result"]["z_ohm"]
    assert short["dc"]["mesh_change_ohm"] == a["result"]["mesh_delta"]["z_ohm"]
    assert short["dc"]["terminals"]["source"]["object_id"] == "J1.1"
    assert short["mesh_attempts"] == attempts
    assert "网格检查记录" in render_html(result)


@pytest.mark.parametrize("name", ["via", "magnetic-via"])
def test_geometry_preflight_refines_bore_without_reducing_depth(name):
    task, req = one(EX / f"{name}.json", via_sides=12)
    req["auto_mesh"] = False
    r = next(iter(board.solve(task, base_dir=EX)["analyses"].values()))
    assert r["status"] == "abstain" and "mesh_attempts" not in r["mapping"]
    req["auto_mesh"] = True
    result = board.solve(task, base_dir=EX)
    r = next(iter(result["analyses"].values()))
    attempts = r["mapping"]["mesh_attempts"]
    assert attempts[0]["stage"] == "geometry" and attempts[0]["reasons"] == ["via_polygon_unresolved"]
    assert attempts[0]["finding"]["size_mm"] > attempts[0]["finding"]["limit_mm"]
    assert 12 < attempts[-1]["settings"]["via_sides"] <= 512
    assert r["status"] == "ok" and len(attempts[-1]["nodes"]) == 3
    assert all(x["settings"]["levels"] == 3 for x in attempts)
    compact = next(iter(_summary("board", result)["analyses"].values()))
    assert compact["mesh_attempts"] == attempts
    assert ("magnetic" in compact) == (name == "magnetic-via")


def test_budget_exhaustion_preserves_history_without_dc_numbers(tmp_path):
    out = tmp_path / "result.json"
    html = tmp_path / "result.html"
    assert main([str(PLACED), "--auto-mesh", "8", "--out", str(out), "--html", str(html)]) == 3
    report = json.loads(out.read_bytes())
    a = report["analyses"]["rail"]
    assert a["result"] is None and a["reasons"] == ["mesh_budget_exceeded"]
    small = _summary("board", report)["analyses"]["rail"]
    assert "dc" not in small and small["mesh_budget"]["max_nodes"] == 8
    assert len(small["mesh_attempts"]) == 3
    assert all(m["settings"]["max_nodes"] == 8 for m in small["mesh_attempts"])
    assert "网格检查记录" in html.read_text(encoding="utf8")
    with pytest.raises(SystemExit):
        main(["--schema", "request", "--auto-mesh", "10000"])
    assert main([str(PLACED), "--auto-mesh", "7", "--out", str(tmp_path / "no.json")]) == 2
    assert not (tmp_path / "no.json").exists()


def test_numerical_failure_does_not_become_relaxed_verdict():
    task, req = one(max_nodes=7000, relative_tolerance=0, absolute_tolerance_ohm=0)
    req["auto_mesh"] = True
    report = board.solve(task, base_dir=PLACED.parent)
    r = report["analyses"]["rail"]
    assert r["status"] == "abstain" and r["verdict"] == "inconclusive"
    assert "mesh_change_exceeds_tolerance" in r["reasons"]
    attempts = r["mapping"]["mesh_attempts"]
    assert 2 <= len(attempts) <= 4
    for step in attempts:
        spec = step["settings"]
        assert spec["relative_tolerance"] == spec["absolute_tolerance_ohm"] == 0
        assert spec["max_nodes"] == 7000 and spec["levels"] == 2
    assert "dc" not in _summary("board", report)["analyses"]["rail"]


def test_local_branch_finding_preserves_location_and_trigger():
    finding = {
        "passed": False,
        "worst_margin_index": (0, 0),
        "change_at_index": 16e-6,
        "limit_at_index": 14e-6,
    }
    report = {
        "quality": {
            "levels": [{"mesh_nodes": 100, "changes": {"link_a_per_a": finding}}],
            "flux_indicator": {"max": 0.001},
            "reasons": ["mesh_change_exceeds_tolerance"],
        },
        "links": [{"id": "hole", "kind": "via", "layers": ["F.Cu", "In1.Cu"]}],
        "ports": [{"id": "P1"}],
        "status": "abstain",
    }
    via = SimpleNamespace(id="hole", net="RET", at_mm=[1, 2])
    run = SimpleNamespace(report=report, board=SimpleNamespace(job=SimpleNamespace(vias=[via])))
    info = mesh_policy._diagnostic(run)
    point = info["unresolved_branch"]
    assert point["id"] == "hole" and point["at_mm"] == [1, 2] and point["port"] == "P1"
    assert point["change_a_per_a"] > point["limit_a_per_a"]
    coarse = Settings(max_nodes=300_000, adaptive_passes=8, levels=3)
    retry = mesh_policy._next(coarse, info, coarse.max_nodes)
    assert retry.adaptive_passes == 10 and retry.levels == 3
    dense = Settings(max_nodes=300_000, adaptive_passes=5, max_edge_mm=0.435)
    retry = mesh_policy._next(dense, info, dense.max_nodes)
    assert retry.max_edge_mm == pytest.approx(0.33) and retry.adaptive_passes == 4
    info["reasons"].append("nonphysical_result")
    assert mesh_policy._next(dense, info, dense.max_nodes) is None


def test_non_numerical_issues_and_input_errors_do_not_retry():
    task, req = one()
    req["auto_mesh"] = True
    req["contacts"][0]["pad_id"] = "absent"
    result = board.solve(task, base_dir=PLACED.parent)["analyses"]["rail"]
    assert result["status"] == "abstain" and "mesh_attempts" not in result["mapping"]
    assert result["result"] is None
    req["auto_mesh"] = "yes"
    with pytest.raises(ValueError):
        board.BoardTask.model_validate(task)


def test_release_includes_all_engineering_files():
    paths = release.ENGINEERING_FILES
    assert "src/pcbphys/board/mesh_policy.py" in paths
    assert all(
        p.relative_to(ROOT).as_posix() in paths for p in (ROOT / "src/pcbphys/board").glob("kicad_*.py")
    )
    for key in paths:
        assert (ROOT / key).is_file()
