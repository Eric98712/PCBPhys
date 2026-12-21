"""Differential route coverage, timing and paired return checks on saved geometry."""

import math

import jsonschema
import pytest
from pydantic import ValidationError
from route_coupons import coupon

from pcbphys import board, si
from pcbphys.board.report import render_html


def pair_task(tmp_path, layers=4, extra=0, *, slot=False, branch=False, ground=True):
    tracks = [
        ("USB_P", "F.Cu", [(5, 10), (18, 10), (24, 16), (40, 16)]),
        ("USB_N", "F.Cu", [(40, 16.8), (24, 16.8), (18, 10.8), (5, 10.8)]),
        ("USB_P", "B.Cu", [(40, 16), (60, 16)]),
        ("USB_N", "B.Cu", [(60 + extra, 16.8), (40, 16.8)]),
    ]
    if branch:
        tracks.append(("USB_P", "F.Cu", [(8, 10), (8, 5)]))
    vias = [("USB_P", 40, 16), ("USB_N", 40, 16.8)]
    if ground:
        vias.append(("GND", 40, 18.5))
    task = coupon(tmp_path, layers, tracks, vias=vias, slot=slot)
    task["analyses"]["path"].update(nets=["USB_P", "USB_N"], pair={"max_skew_mm": 1, "max_skew_ps": 10})
    return task


def review(task):
    report = board.solve(task)
    row = report["analyses"]["path"]
    assert row["result"] is not None, row
    return report, row["result"]["summary"]


@pytest.mark.parametrize("layers", [4, 6])
def test_45_degree_pair_skew_and_returns(tmp_path, layers):
    _, base = review(pair_task(tmp_path, layers))
    assert base["skew_mm"] == pytest.approx(0, abs=1e-6)
    assert base["skew_ps"] == pytest.approx(0, abs=0.01)
    report, s = review(pair_task(tmp_path, layers, extra=5))
    assert s["lengths"]["USB_P"]["total_length_mm"] == pytest.approx(49 + math.sqrt(72) + 1.565)
    assert s["skew_mm"] == pytest.approx(5)
    assert s["skew_ps"] == pytest.approx(28.54, rel=0.02)
    assert [c["verdict"] for c in s["skew_checks"]] == ["fail", "fail"]
    assert any(m["reason"] == "skew_exceeded" for m in report["markers"])
    assert s["windows_ok"] == 4
    assert {w["layer"] for w in s["windows"]} == {"F.Cu", "B.Cu"}
    diagonal = next(w for w in s["windows"] if w["start_mm"][1] != w["end_mm"][1])
    assert diagonal["gap_mm"] == pytest.approx(0.8 / math.sqrt(2) - 0.24)
    assert all(60 < w["z_diff_ohm"] < 140 for w in s["windows"])
    straight = next(w for w in s["windows"] if w["layer"] == "B.Cu")
    assert diagonal["z_diff_ohm"] < straight["z_diff_ohm"]
    assert 0.55 < s["coverage_fraction"] < base["coverage_fraction"] < 1
    assert s["coverage_fraction"] == pytest.approx(2 * s["coupled_length_mm"] / s["trace_length_mm"])
    (via,) = s["via_pairs"]
    assert via["status"] == "ok" and via["spacing_mm"] == pytest.approx(0.8)
    assert [v["distance_mm"] for v in via["returns"]] == pytest.approx([2.5, 1.7])
    assert any(m["reason"] == "uncoupled" and m["net"] == "USB_N" for m in report["markers"])
    html = render_html(report)
    assert "差分阻抗" in html and "5.000 mm" in html and "USB_N" in html


def test_slot_original_coordinates_and_missing_ground(tmp_path):
    report, s = review(pair_task(tmp_path, 6, slot=True, ground=False))
    assert report["status"] == "partial"
    gap = next(
        m for m in report["markers"] if m["reason"] == "reference_gap" and m["start_mm"] == [10, 10]
    )
    assert gap["reference_layer"] == "In1.Cu" and gap["end_mm"] == [12, 10]
    assert "no_direct_return" in s["via_pairs"][0]["reasons"]
    assert not any(w["start_mm"][0] < 12 and w["end_mm"][0] > 10 for w in s["windows"])


def test_branch_and_out_of_bounds_are_located(tmp_path):
    report, s = review(pair_task(tmp_path, branch=True))
    assert report["status"] == "partial"
    assert s["skew_ps"] is s["skew_mm"] is None and s["windows"]
    assert all(
        w["layer"] != "F.Cu"
        or min(w["start_mm"][0], w["end_mm"][0]) > 8
        or max(w["start_mm"][0], w["end_mm"][0]) < 8
        for w in s["windows"]
    )
    assert any(m["reason"] == "unpaired_branch" and m["at_mm"] == [8, 10] for m in report["markers"])
    outside = board.solve(pair_task(tmp_path, extra=12))
    assert outside["status"] == "abstain"
    assert any(m["reason"] == "board_edge" and m["at_mm"] == [70, 16.8] for m in outside["markers"])


def test_pair_contract_and_full_si_conversion(tmp_path):
    task = pair_task(tmp_path)
    schema = board.schema_for("request")
    jsonschema.validate(task, schema)
    req = task["analyses"]["path"]
    for bad in ({"net": "USB_P"}, {"nets": ["USB_P", "GND"]}, {"nets": ["a", "a"]}, {"crosstalk": {}}):
        with pytest.raises(ValidationError):
            board.solve({**task, "analyses": {"path": {**req, **bad}}})
    req.pop("pair")
    req.update(kind="si", signal_layer="F.Cu")
    both = board.with_routes(task)
    assert both.analyses["path.route"].nets == req["nets"]


def test_session_cannot_mutate_vias_and_skew_settings_are_fresh(tmp_path):
    task = pair_task(tmp_path, extra=5)
    session = board.RouteSession()
    first = session.solve(task)["analyses"]["path"]["result"]
    first["transitions"][0]["at_mm"][0] = 0
    first["summary"]["via_pairs"][0]["returns"][0]["at_mm"][0] = 0
    task["analyses"]["path"]["pair"].update(max_skew_mm=6, max_skew_ps=40)
    assert session.solve(task) == board.solve(task)
    assert all(c["verdict"] == "pass" for c in session.solve(task)["analyses"]["path"]["checks"])


def test_via_spacing_and_bonded_return_distance(tmp_path):
    task = pair_task(tmp_path)
    opts = task["analyses"]["path"]["pair"]
    opts["max_via_spacing_mm"] = 0.7
    report, s = review(task)
    assert s["transitions_ok"] == 0
    assert sorted(m["at_mm"] for m in report["markers"] if m["reason"] == "unpaired_via") == [
        [40, 16],
        [40, 16.8],
    ]
    opts.update(max_via_spacing_mm=1, max_return_mm=2)
    _, s = review(task)
    assert s["via_pairs"][0]["reasons"] == ["distant_return_via"]


def test_inner_pair_matches_odd_mode_and_needs_linked_references(tmp_path):
    tracks = [("P", "In2.Cu", [(8, 10), (33, 10)]), ("N", "In2.Cu", [(33, 10.5), (8, 10.5)])]
    job = coupon(tmp_path, 6, tracks, vias=[("GND", 8, 20)])
    job["analyses"]["path"].update(nets=["P", "N"], clearance_mm=4)
    report, s = review(job)
    assert report["status"] == "ok" and s["coverage_fraction"] == pytest.approx(1)
    reference = si.solve(
        {
            "format": "pcbphys.si/1",
            "name": "Inner pair",
            "reference_ohm": 50,
            "stackup": {
                "kind": "stripline",
                "height_mm": 0.75,
                "thickness_mm": 0.035,
                "er": 4.1,
                "upper_plies": [{"height_mm": 0.16, "er": 4.1}],
            },
            "loss": {"model": "lossless"},
            "sweep": {"stop_hz": 900e6, "points": 51},
            "segments": [{"length_mm": 25, "width_mm": 0.24, "gap_mm": 0.26}],
        }
    )
    assert s["windows"][0]["z_diff_ohm"] == pytest.approx(
        2 * reference["sections"][0]["z_quasistatic_ohm"][1], rel=0.02
    )
    coupon(tmp_path, 6, tracks)
    report, s = review(job)
    assert not s["windows"] and "unlinked_references" in report["analyses"]["path"]["reasons"]
