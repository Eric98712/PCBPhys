"""Actionable source coordinates, model exclusions and consolidated budget failures."""

from copy import deepcopy
from pathlib import Path

import jsonschema
import pytest
from route_coupons import coupon
from test_board_perforated_pdn import _coupon as pdn_task
from test_route_auto_via import fixture as via_task
from test_route_diff_pair import pair_task

from pcbphys import board
from pcbphys.board.report import render_html
from pcbphys.contract import digest

EX = Path(__file__).resolve().parents[1] / "examples" / "board"


def _tips(report, category):
    return [t for t in report["recommendations"] if t["category"] == category]


@pytest.mark.parametrize(
    "missing,reason", [(True, "no_direct_return"), (False, "auto_via_return_too_far")]
)
def test_same_via_marked_by_route_and_circuit_once(tmp_path, missing, reason):
    job = via_task(tmp_path, layers=4, distance=6, bends=False, missing_return=missing)
    job["analyses"]["path"]["circuit"]["auto_via_max_return_mm"] = 3.5
    report = board.solve(job)
    if missing:
        assert len([m for m in report["markers"] if m["reason"] == reason]) == 2
    (tip,) = _tips(report, "return_via")
    assert tip["at_mm"] == [125, 76] and tip["target_nets"] == ["SIG", "GND"]
    assert tip["evidence"]["reason"] == reason
    assert tip["evidence"]["max_return_mm"] == 3.5 and "≤ 3.5 mm" in tip["action"]
    assert tip["action"].count("GND") == 1
    assert tip["evidence"]["analysis"] == "path"
    assert tip["action"] in render_html(report)


def test_skew_and_reference_gap_retain_physical_intervals(tmp_path):
    job = pair_task(tmp_path, layers=6, extra=5, slot=True)
    req = job["analyses"]["path"]
    req["pair"]["max_return_mm"] = 2
    req["reference_net"] = "DGND"
    boardfile = Path(job["project"])
    boardfile.write_text(boardfile.read_text(encoding="utf8").replace("GND", "DGND"), encoding="utf8")
    report = board.solve(job)
    assert report["status"] == "partial"
    jsonschema.validate(report, board.schema_for("result"))
    assert report["result_sha256"] == digest({k: v for k, v in report.items() if k != "result_sha256"})
    (via,) = _tips(report, "return_via")
    # M4 places the same reason on both legs. Only the positive leg is too far.
    assert via["target_nets"] == ["USB_P", "DGND"] and via["at_mm"] == [40, 16]
    assert via["evidence"]["reason"] == "distant_return_via"
    assert via["evidence"]["nearest_direct_return"]["distance_mm"] == pytest.approx(2.5)
    assert "DGND" in via["action"] and "≤ 2 mm" in via["action"]
    (tip,) = _tips(report, "skew")
    e = tip["evidence"]
    assert e["shorter_net"] == "USB_P" and e["compensation_mm"] == pytest.approx(5)
    assert {c["metric"] for c in e["checks"]} == {"skew_ps", "skew_mm"}
    assert tip["at_mm"] == [50, 16] and e["layer"] == "B.Cu"
    assert "USB_P" in tip["action"] and "5 mm" in tip["action"]
    (gap,) = [t for t in _tips(report, "reference_gap") if t["at_mm"] == [11, 10]]
    assert gap["evidence"]["reference_layer"] == "In1.Cu"
    assert gap["evidence"]["start_mm"] == [10, 10] and gap["evidence"]["end_mm"] == [12, 10]
    assert gap["target_nets"] == ["USB_P", "DGND"]
    html = render_html(report)
    assert "改线与复核建议" in html and "跨槽" in html and tip["action"] in html
    assert "compensation_mm" in html and "<script" not in html


def test_local_peaks_are_advisory_deduplicated_and_escaped(tmp_path):
    job = coupon(
        tmp_path,
        4,
        [
            ("FB", "F.Cu", [(5, 10), (40, 10)]),
            ("<SW&>", "F.Cu", [(30, 10.4), (10, 10.4)]),
        ],
    )
    req = job["analyses"]["path"]
    req.update(net="FB", crosstalk={})
    job["analyses"]["copy"] = deepcopy(req)
    report = board.solve(job)
    (tip,) = _tips(report, "crosstalk")
    assert tip["severity"] == "warning" and report["verdict"] == "inconclusive"
    assert tip["target_nets"] == ["<SW&>", "FB"]
    assert tip["at_mm"] == [20, 10]
    e = tip["evidence"]
    assert e["start_mm"] == [10, 10] and e["end_mm"] == [30, 10]
    assert e["analyses"] == ["path", "copy"]
    assert e["peak_abs"] > 0 and e["gap_mm"] == pytest.approx(0.16)
    assert "0.16 mm" in tip["rationale"]
    html = render_html(report)
    assert "<SW&>" not in html and "&lt;SW&amp;&gt;" in html
    assert "拉大" in html and "缩短" in html


def test_channel_failure_uses_actual_pair_and_observation():
    report = board.solve_file(EX / "kicad.json")
    (xt,) = _tips(report, "crosstalk")
    assert xt["target_nets"] == ["AGG", "VIC"]
    assert xt["at_mm"] == [125, 77] and xt["severity"] == "error"
    assert xt["evidence"]["gap_mm"] == pytest.approx(0.6)
    assert xt["evidence"]["checks"][0]["metric"] == "max_fext_abs"
    (dc,) = _tips(report, "dc")
    assert dc["at_mm"] == pytest.approx([100, 76])
    assert dc["evidence"]["locations"][1]["object_id"] == "P0B.1"
    assert len(report["recommendations"]) == 2


def test_plane_excess_and_hole_require_different_fixes(tmp_path):
    job = pdn_task(tmp_path)
    failed = board.solve(job)
    (excess,) = failed["recommendations"]
    assert excess["category"] == "pdn" and excess["at_mm"] == [5, 5]
    assert excess["evidence"]["magnitude_mohm"] > excess["evidence"]["target_mohm"]
    assert "去耦" in excess["action"]
    job["analyses"]["rail"]["ports"][1]["at_mm"] = [13, 9]
    refused = board.solve(job)
    (port,) = refused["recommendations"]
    assert port["category"] == "pdn_port" and port["at_mm"] == [13, 9]
    assert port["target_nets"] == ["VDD_3V3", "GND"]
    assert port["evidence"]["reason"] == "port_hole_overlap"
    assert "孔洞" in port["action"] and "去耦" not in port["action"]
