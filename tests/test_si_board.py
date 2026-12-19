"""Saved zone geometry, not nominal net names, controls model eligibility."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from pcbphys.si import solve, solve_file
from pcbphys.si.board import UnsupportedBoard, extract_board

EX = Path(__file__).resolve().parents[1] / "examples/si"
BOARDS = EX / "boards"


def read(path, nets=None, margin=2.0):
    return extract_board(path, nets=nets or ["SIG"], reference_net="GND", clearance_mm=margin)


def make(tmp_path, original="step", *, change=None, extra=""):
    src = (BOARDS / (original + ".kicad_pcb")).read_text(encoding="utf8")
    if change:
        old, new = change
        assert old in src
        src = src.replace(old, new, 1)
    temp = tmp_path / "changed.kicad_pcb"
    temp.write_text(src.rstrip()[:-1] + "\n" + extra + "\n)", encoding="utf8")
    return temp


def test_step_trace_slices_and_reproducible_explicit_counterpart():
    path = BOARDS / "step.kicad_pcb"
    r = read(path)
    assert [s["length_mm"] for s in r["segments"]] == [15, 20, 15]
    assert [s["width_mm"] for s in r["segments"]] == [0.4, 0.2, 0.4]
    assert r["provenance"]["slices"][1][0]["start_mm"] == [115.0, 76.0]
    assert r["provenance"]["slices"][1][0]["end_mm"] == [135.0, 76.0]
    assert r["provenance"]["board_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    report = solve_file(EX / "step.json")
    assert report["status"] == "ok"
    assert report["sections"][1]["ideal_entrance_reflection"][0] > 0
    assert report["sections"][2]["ideal_entrance_reflection"][0] < 0
    assert (
        report["sections"][1]["nominal_entrance_echo_ps"][0] == 2 * report["sections"][0]["flight_ps"][0]
    )
    job = json.loads((EX / "step.json").read_bytes())
    job.pop("kicad")
    trial = solve({**job, "segments": r["segments"]})
    assert trial["sweep"] == report["sweep"]
    assert trial["time"] == report["time"]
    assert report["geometry"]["stackup_hint"] == {"thickness_mm": 0.035, "height_mm": 0.2, "er": 4.2}


def test_crossing_slot_abstains_even_without_the_pour_hole_outline(tmp_path):
    direct = solve_file(EX / "split.json")
    assert direct["status"] == "abstain"
    assert direct["metrics"] is None and "sweep" not in direct
    assert direct["quality"]["reasons"] == ["reference_gap"]
    assert direct["quality"]["coordinates_mm"] == pytest.approx([125, 76])
    hole = "(polygon (pts (xy 124 73) (xy 124 79) (xy 126 79) (xy 126 73)))"
    actual_hole = make(tmp_path, "split", change=(hole, ""))
    with pytest.raises(UnsupportedBoard, match="reference plane") as missing:
        read(actual_hole)
    assert missing.value.code == "reference_gap"
    stale = make(tmp_path, change=("(filled_polygon", hole + "\n(filled_polygon"))
    with pytest.raises(UnsupportedBoard, match="reference plane"):
        read(stale)


def test_pair_order_and_clearance():
    path = BOARDS / "pair.kicad_pcb"
    a = read(path, ["AGG", "VIC"])
    b = read(path, ["VIC", "AGG"])
    assert a["segments"] == b["segments"] == [{"length_mm": 50.0, "width_mm": 0.4, "gap_mm": 0.3}]
    assert a["provenance"]["slices"][0] == b["provenance"]["slices"][0][::-1]
    with pytest.raises(UnsupportedBoard, match="conductor"):
        read(path, ["AGG"])
    with pytest.raises(UnsupportedBoard, match="reference plane") as c:
        read(BOARDS / "step.kicad_pcb", margin=5.0)
    assert c.value.code == "reference_margin"


@pytest.mark.parametrize(
    ("old", "new", "code"),
    [
        ("(filled_polygon", "(saved_unknown", "missing_fill"),
        ("(end 115 76)", "(end 115 76.1)", "bend_or_branch"),
        ("(start 115 76)", "(start 115.1 76)", "noncontiguous_path"),
        ("(start 115 76)", "(start 114.9 76)", "noncontiguous_path"),
        ("(size 0.4 0.4)", "(size 0.6 0.6)", "nonideal_pad"),
        ('(width 0.2) (layer "F.Cu")', '(width 0.2) (layer "B.Cu")', "not_top_trace"),
    ],
)
def test_refuse_not_approximate_unsupported_shapes(tmp_path, old, new, code):
    path = make(tmp_path, change=(old, new))
    with pytest.raises(UnsupportedBoard) as exception:
        read(path)
    assert exception.value.code == code


@pytest.mark.parametrize(
    ("extra", "code"),
    [
        ('(via (at 126 76.7) (size 0.55) (drill 0.3) (layers "F.Cu" "B.Cu") (net 2))', "via_near_trace"),
        ('(segment (start 100 77) (end 135 77) (width 0.2) (layer "F.Cu") (net 2))', "neighbour_copper"),
        (
            '(segment (start 110 76) (end 134 76) (width 0.2) (layer "F.Cu") (net 1))',
            "noncontiguous_path",
        ),
        ('(arc (layer "F.Cu"))', "arc"),
    ],
)
def test_reject_nearby_conductors_and_branches(tmp_path, extra, code):
    path = make(tmp_path, extra=extra)
    with pytest.raises(UnsupportedBoard) as e:
        read(path)
    assert e.value.code == code


def test_saved_margins_parameters_and_conservative_gate():
    task = json.loads((EX / "step.json").read_bytes())
    task["stackup"]["er"] = 4.45
    task["kicad"]["clearance_mm"] = 0.9
    report = solve(task, base_dir=EX)
    assert report["status"] == "abstain"
    assert report["geometry"]["stackup_overrides"]["er"] == {"board": 4.2, "task": 4.45}
    assert "insufficient_reference_clearance" in report["quality"]["reasons"]


def test_keepout_on_reference_requires_explicit_review(tmp_path):
    path = make(tmp_path, extra='(zone (layer "B.Cu") (keepout (copperpour not_allowed)))')
    with pytest.raises(UnsupportedBoard, match="keepouts"):
        read(path)


def test_reverse_records_and_segmentation(tmp_path):
    original = BOARDS / "pair.kicad_pcb"
    path = make(
        tmp_path,
        "pair",
        change=("(start 100 76) (end 150 76)", "(start 150 76) (end 120 76)"),
        extra='(segment (start 120 76) (end 100 76) (width 0.4) (layer "F.Cu") (net 1))',
    )
    rr = read(path, ["AGG", "VIC"])
    assert [s["length_mm"] for s in rr["segments"]] == [20.0, 30.0]
    assert (
        sum(t["length_mm"] for t in rr["segments"])
        == read(original, ["AGG", "VIC"])["segments"][0]["length_mm"]
    )
    task = json.loads((EX / "pair.json").read_bytes())
    job = {**task, "kicad": {**task["kicad"], "path": path.name}}
    np.testing.assert_allclose(
        solve(job, base_dir=tmp_path)["sweep"]["s_real"],
        solve(task, base_dir=EX)["sweep"]["s_real"],
        atol=1e-12,
    )
