"""Magnetic extraction must be signed, source-bound and independently rejectable."""

from copy import deepcopy
from pathlib import Path

import jsonschema
import numpy as np
import pytest
from pydantic import ValidationError
from tools import release

from pcbphys import board, physics
from pcbphys.board.__main__ import main
from pcbphys.board.report import render_html
from pcbphys.contract import decode, digest

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/board"


def task():
    return decode((EX / "magnetic.json").read_bytes())


@pytest.fixture(scope="module")
def pair(native_core):
    with native_core.activate():
        return board.solve_file(EX / "magnetic.json")


def test_auditable_four_layer_pair(pair):
    jsonschema.validate(task(), board.schema_for("request"))
    jsonschema.validate(pair, board.schema_for("result"))
    row = pair["analyses"]["pair"]
    m = row["result"]
    assert row["status"] == "ok" and row["verdict"] == "pass"
    assert m["hardware_validation"] == "not_established"
    assert m["closure"] == "external_paths_excluded"
    assert m["provenance"]["kicad_sha256"] == pair["board"]["board_sha256"]
    assert m["port_order"] == ["a", "b"]
    assert m["mode_order"] == ["a_only", "b_only", "opposite", "same"]
    assert m["quality"]["grid"]["layers"] == ["F.Cu"]
    assert len(m["layers"]) == 4
    assert m["dc_quality"]["passed"] and m["quality"]["passed"]
    assert m["quality"]["grid"]["max_element_area_relative_error"] < 1e-7
    assert m["quality"]["grid"]["projection"] == "cpp17_clip"
    assert not m["mode_matrix"]["sign_resolved"][2][3]
    l = np.asarray(m["partial_nh"])
    np.testing.assert_allclose(l, [[59.355467, 36.384004], [36.384004, 59.355467]], atol=2e-5)
    assert abs(m["dc_resistance_ohm"][0][1]) < 1e-12
    for i, sign in ((2, -1), (3, 1)):
        assert m["mode_matrix"]["partial_nh"][i][i] == pytest.approx(np.trace(l) + 2 * sign * l[0, 1])
        assert m["mode_matrix"]["self_sum_nh"][i] == pytest.approx(np.trace(l))
        assert m["mode_matrix"]["mutual_sum_nh"][i] == pytest.approx(2 * sign * l[0, 1])
    assert len(row["checks"]) == 2 and not pair["markers"]
    view = render_html(pair)
    assert "板上部分电感" in view and "P0A.1 → P0B.1" in view
    assert "指定电流组合" in view and "符号未定" in view and "<script" not in view


def test_reuse_signed_model(pair):
    model = board.MagneticModel.from_report(pair)
    assert model.ports == ("a", "b") and not model.partial_nh.flags.writeable
    u = np.array([[1, 0], [0, 1], [1, -1], [1, 1]])
    matrix = model.combine(u)
    assert matrix == pair["analyses"]["pair"]["result"]["mode_matrix"]
    amplitudes = np.linspace(0.1, 10, 10000)
    batch = model.batch(amplitudes[:, None] * [1, -1])
    assert np.all(batch.accepted)
    for field in ("partial_nh", "change_nh"):
        np.testing.assert_allclose(getattr(batch, field), amplitudes**2 * matrix[field][2][2])
    np.testing.assert_allclose(batch.resistance_ohm, amplitudes**2 * model.resistance_ohm.trace())
    for bad in [[[1]], [1, 2], [[0, 0]], [[1, np.inf]], [[None, 2]], [[101, 2]], [[1j, 1]]]:
        with pytest.raises(ValueError):
            model.batch(bad)
    with pytest.raises(ValueError):
        model.combine(np.ones((25, 2)))


def test_invalid_report_and_source_rejected(pair):
    with pytest.raises(ValueError, match="one magnetic analysis"):
        board.MagneticModel.from_report(pair, analysis="missing")
    fake = deepcopy(pair)
    row = fake["analyses"]["pair"]
    row["result"]["partial_nh"][0][1] *= -1
    with pytest.raises(ValueError, match="digest"):
        board.MagneticModel.from_report(fake)

    def sign():
        fake["result_sha256"] = digest({k: v for k, v in fake.items() if k != "result_sha256"})

    sign()
    with pytest.raises(ValueError, match="reciprocal"):
        board.MagneticModel.from_report(fake)
    row["result"]["partial_nh"] = [[1.0, 2.0], [2.0, 1.0]]
    sign()
    with pytest.raises(ValueError, match="Indefinite"):
        board.MagneticModel.from_report(fake)
    row["board_sha256"] = "f" * 64
    sign()
    with pytest.raises(ValueError, match="snapshot"):
        board.MagneticModel.from_report(fake)


def test_reversing_one_port_reverses_only_mutual_and_marks_both_sources(native_core, pair):
    job = task()
    req = job["analyses"]["pair"]
    req["ports"][1].update(positive="b1", negative="b0")
    req["mutual_limits"][0]["max_abs_nh"] = 10
    req["modes"]["<unsafe>"] = {"b": 1}
    with native_core.activate():
        rev = board.solve(job, base_dir=EX)
    row = rev["analyses"]["pair"]
    d = np.diag([1, -1])
    np.testing.assert_allclose(
        row["result"]["partial_nh"], d @ pair["analyses"]["pair"]["result"]["partial_nh"] @ d
    )
    assert row["verdict"] == "fail" and len(row["markers"]) == 2
    assert row["markers"][1]["signed_nh"] < 0
    assert {x["object_id"] for x in row["markers"][1]["locations"]} == {
        "P0A.1",
        "P0B.1",
        "P1A.1",
        "P1B.1",
    }
    assert all(m["root_cause"] is None for m in rev["markers"])
    html = render_html(rev)
    assert "&lt;unsafe&gt;" in html and "<unsafe>" not in html


def test_ambiguous_budget_and_jsonl_summary(native_core, pair):
    req = task()
    req["project"] = "multilayer/boards/surface-4.kicad_pcb"
    a = req["analyses"]["pair"]
    a["max_partial_nh"]["opposite"] = 45.94
    with native_core.activate():
        result = physics.evaluate({"id": "memo", "task": req}, root=ROOT / "examples")
    summary = result["result"]["analyses"]["pair"]
    assert summary["verdict"] == "inconclusive"
    assert summary["magnetic"] == pair["analyses"]["pair"]["mapping"]["magnetic_summary"]
    assert summary["magnetic"]["terminals"]["b0"]["object_id"] == "P1A.1"
    assert summary["magnetic"]["closure"] == "external_paths_excluded"


@pytest.mark.parametrize(
    "update,reason",
    [
        ({"settings": {"levels": 1}}, "dc_basis_unresolved"),
        ({"settings": {"max_nodes": 80}}, "mesh_budget_exceeded"),
        ({"absolute_tolerance_nh": 0, "relative_tolerance": 0}, "magnetic_refinement_failed"),
        ({"cell_mm": 2}, "magnetic_current_underresolved"),
    ],
)
def test_no_magnetic_answers_for_unresolved_fields(update, reason, native_core):
    job = task()
    job["analyses"]["pair"].update(update)
    with native_core.activate():
        result = board.solve(job, base_dir=EX)
    row = result["analyses"]["pair"]
    assert row["status"] == "abstain" and row["verdict"] == "inconclusive"
    assert reason in row["reasons"]
    assert not row["checks"] and "magnetic_summary" not in row["mapping"]
    assert "partial_nh" not in (row["result"] or {})
    assert reason in render_html(result)
    with pytest.raises(ValueError, match="accepted"):
        board.MagneticModel.from_report(result)


@pytest.mark.parametrize(
    "change",
    [
        lambda a: a.update(modes={"unknown": {"x": 1}}),
        lambda a: a.update(modes={"zero": {"a": 0}}),
        lambda a: a["contacts"][0].update(mode="interface", contact_ohm_mm2=0.01),
        lambda a: a["contacts"][0].update(layer=2),
        lambda a: a.update(plating_um=None),
        lambda a: a.update(hole_diameter="finished_inside"),
        lambda a: a["contacts"][0].update(id="a1"),
        lambda a: a["ports"][0].update(positive="unknown"),
        lambda a: a["ports"][0].update(id="b"),
        lambda a: a["mutual_limits"][0].update(modes=["a_only", "a_only"]),
        lambda a: a.update(via_model="shell"),
        lambda a: a.update(resistors=[]),
        lambda a: a.update(cell_mm=0.0),
        lambda a: a.update(frequency_hz=1e6),
    ],
)
def test_no_implicit_ports_or_working_conditions(change):
    job = task()
    change(job["analyses"]["pair"])
    with pytest.raises(ValidationError):
        board.BoardTask.model_validate(job)


@pytest.mark.parametrize("name,count", [("magnetic-via", 2), ("magnetic-six", 6)])
def test_barrel_and_plane_components(native_core, name, count):
    with native_core.activate():
        report = board.solve_file(EX / f"{name}.json")
    row = report["analyses"]["trace"]
    r = row["result"]
    assert row["status"] == "ok" and row["verdict"] == "not_evaluated"
    assert len(r["layers"]) == count
    c = r["contributions"]
    assert c["axial_nh"][0][0] > 0 and c["axial_spans"]
    assert any(abs(t["a_per_a"][0]) > 0.99 for t in c["axial_spans"])
    expected = sum(np.array(x["partial_nh"]) for x in c["layer_pairs"]) + c["axial_nh"]
    np.testing.assert_allclose(r["partial_nh"], expected)


def test_cli_and_python_projection(tmp_path, pair):
    out = tmp_path / "report.json"
    html = tmp_path / "report.html"
    assert main([str(EX / "magnetic.json"), "-o", str(out), "--html", str(html)]) == 0
    report = decode(out.read_bytes())
    ref = board.MagneticModel.from_report(report)
    np.testing.assert_allclose(
        ref.partial_nh, board.MagneticModel.from_report(pair).partial_nh, atol=2e-7
    )
    assert report["analyses"]["pair"]["result"]["quality"]["grid"]["projection"] == "geos_clip"
    assert "板上部分电感" in html.read_text("utf-8")


def test_magnetic_files_allowlisted_for_public_source_archive():
    for key in release.MAGNETIC_FILES:
        assert (ROOT / key).is_file() and not (ROOT / key).is_symlink()


def test_automatic_grid_retry_and_diagnostic_feedback(native_core):
    j = decode((EX / "magnetic-via.json").read_bytes())
    j["project"] = "board/Via.epcb2"
    a = j["analyses"]["trace"]
    with native_core.activate():
        a.update(relative_tolerance=0.0, absolute_tolerance_nh=0.028)
        result = board.solve(j, base_dir=EX.parent)
        assert result["status"] == "ok"
        g = result["analyses"]["trace"]["result"]["quality"]["grid"]
        assert (g["automatic"], g["initial_cell_mm"], g["cell_mm"]) == (True, 0.05, 0.025)
        assert "自动加密一次" in render_html(result)
        a["cell_mm"] = 0.05
        refused = physics.evaluate({"id": "retry", "task": j}, root=EX.parent)
    summary = refused["result"]["analyses"]["trace"]
    assert summary["status"] == "abstain" and "magnetic" not in summary
    issue = summary["magnetic_diagnostics"][0]
    assert issue["pair"] == ["rail", "rail"] and issue["change_nh"] > issue["limit_nh"]
    assert sum(issue["by_source_nh"].values()) == pytest.approx(issue["change_nh"])


def test_rehashed_inconsistent_parts_or_modes_rejected(pair):
    for area, key in (("contributions", "axial_nh"), ("mode_matrix", "partial_nh")):
        fake = deepcopy(pair)
        fake["analyses"]["pair"]["result"][area][key][0][0] += 1
        fake.pop("result_sha256")
        fake["result_sha256"] = digest(fake)
        with pytest.raises(ValueError, match="contribution mismatch|mode matrix"):
            board.MagneticModel.from_report(fake)


def test_redundant_port_cancellation_is_not_a_tiny_inductance(native_core):
    job = task()
    a = job["analyses"]["pair"]
    a["ports"].append({"id": "reverse_a", "positive": "a1", "negative": "a0"})
    with native_core.activate():
        report = board.solve(job, base_dir=EX)
    model = board.MagneticModel.from_report(report)
    assert model.batch([[1.0, 0.0, 1.0], [1.0, 0.0, -1.0]]).accepted.tolist() == [False, True]
    a["modes"]["null"] = {"a": 1, "reverse_a": 1}
    with pytest.raises(ValidationError, match="no net excitation"):
        board.BoardTask.model_validate(job)
