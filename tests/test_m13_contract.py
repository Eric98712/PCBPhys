"""No optimizer reward for hiding an unresolved portion of a route."""

from math import pi
from pathlib import Path

import pytest
import sexpdata
import shapely as sh
from route_coupons import coupon
from test_route_diff_pair import pair_task

from pcbphys import board, kicad
from pcbphys.board.kicad_curves import edge
from pcbphys.stackup import inspect_board


def result(job):
    return board.solve(job)["analyses"]["path"]["result"]


def test_open_stub_never_improves_short_leg(tmp_path):
    before = result(pair_task(tmp_path, extra=5))
    after = result(pair_task(tmp_path, extra=5, branch=True))
    summary = after["summary"]
    assert before["summary"]["skew_mm"] == pytest.approx(5)
    assert summary["lengths"]["USB_P"]["inventory_mm"] == pytest.approx(
        summary["lengths"]["USB_N"]["inventory_mm"]
    )
    assert summary["lengths"]["USB_P"]["path_length_mm"] is None
    assert summary["quantities"]["skew_mm"]["status"] == "abstain"
    assert summary["skew_ps"] is summary["skew_mm"] is None
    assert after["status"] == "partial" and summary["windows_ok"] > 0
    assert not after["signoff_eligible"] and "ambiguous_pairing" not in after["excluded_reasons"]
    vote = board.compare_pair(before, after, target_ohm=100)
    assert vote["skew_gain_mm"] is None and "lost_path" in vote["reasons"]


def test_removing_worst_window_cannot_improve_score(tmp_path):
    def screen(slot):
        tracks = [
            (net, "F.Cu", points)
            for net, points in (
                ("P", [(5, 10), (10.5, 10), (11.5, 10), (23, 10)]),
                ("N", [(5, 10.8), (7.5, 10.8), (8.5, 10.36), (13.5, 10.36), (14.5, 10.8), (23, 10.8)]),
            )
        ]
        job = coupon(tmp_path, 4, tracks, slot=slot)
        job["analyses"]["path"].update(nets=["P", "N"], pair={}, min_window_mm=0.01)
        return result(job)

    before, after = screen(False), screen(True)
    target = max(w["z_diff_ohm"] for w in before["summary"]["windows"])

    def error(row):
        return max(abs(w["z_diff_ohm"] - target) for w in row["summary"]["windows"])

    assert error(before) > error(after) + 1
    vote = board.compare_pair(before, after, target_ohm=target)
    assert {"new_reference_gap", "lost_coverage"} <= set(vote["reasons"])
    assert vote["impedance_gain_ohm"] is None and not vote["signoff_eligible"]
    assert board.compare_pair(before, before, target_ohm=target)["impedance_gain_ohm"] == 0


def test_stack_is_conditional_and_never_rescaled(tmp_path):
    job = pair_task(tmp_path)
    reference = result(job)
    path = Path(job["project"])
    path.write_text(
        path.read_text()
        .replace("(thickness 1.6)", "(thickness 1.688)")
        .replace("(stackup ", '(stackup (layer "F.Mask" (type "Top Solder Mask") (thickness 0.02)) ')
    )
    with pytest.raises(ValueError):
        inspect_board(path)
    row = board.solve(job)["analyses"]["path"]
    assert row["status"] == "partial" and row["verdict"] == "inconclusive"
    r = row["result"]
    assert r["basis"] == "conditional_nominal_stackup" and not r["signoff_eligible"]
    assert r["thickness_check"]["residual_um"] == 68
    assert r["thickness_check"]["mask_in_closest_total"]
    assert not r["thickness_check"]["rescaled"]
    assert r["summary"]["skew_ps"] == reference["summary"]["skew_ps"]
    for w, old in zip(r["summary"]["windows"], reference["summary"]["windows"], strict=True):
        assert w["z_diff_ohm"] == old["z_diff_ohm"] and w["basis"] == r["basis"]
    assert "different_assumptions" in board.compare_pair(reference, r, target_ohm=100)["reasons"]


def test_legacy_net_atoms_and_validation():
    load = sexpdata.loads
    table = kicad._Nets(load('(board (net 0 "") (net 1 +BATT) (net 2 GND))'))
    assert table.resolve(load("(pad (net 1 +BATT))")) == "+BATT"
    assert table.resolve(load("(zone (net 2) (net_name GND))")) == "GND"
    with pytest.raises(ValueError):
        table.resolve(load("(pad (net 1 GND))"))
    for bad in ("(net 1 42)", "(net 1 (x))", '(net 1 GND) (net 2 "GND")', "(net 0 GND)"):
        with pytest.raises(ValueError):
            kicad._Nets(load(f"(board {bad})"))


def test_rigid_transform_and_roundrect():
    def fp(scale, extra=""):
        return sexpdata.loads(
            f'(footprint "X" {extra} (transform (translate 7 8) (rotate 90) (scale {scale})))'
        )

    assert kicad.shapes.pad_position(kicad._at(fp("1 1")), (2, 3, 90)) == pytest.approx((10, 6))
    for item in (fp("2 2"), fp("1 -1"), fp("0 1"), fp("1 1", "(at 1 2)")):
        with pytest.raises(ValueError):
            kicad._at(item)

    def rect(r):
        return sh.Polygon(edge(sexpdata.loads(f"(gr_rect (start 10 5) (end 0 0) (radius {r}))")))

    assert rect(0.45).area == pytest.approx(50 - (4 - pi) * 0.45**2, abs=0.0003)
    assert not rect(0.45).covers(sh.Point(0.01, 0.01))
    for r in (-0.1, 3):
        with pytest.raises(ValueError):
            rect(r)


@pytest.mark.parametrize("rule", ["keepout_conflict", "unsupported_net_tie"])
def test_bounded_reference_is_not_a_global_return(tmp_path, rule):
    job = pair_task(tmp_path)
    path = Path(job["project"])
    if rule == "keepout_conflict":
        issue = """(zone (layer "In1.Cu") (keepout (copperpour not_allowed))
          (polygon (pts (xy 10 9) (xy 12 9) (xy 12 12) (xy 10 12))))"""
    else:
        issue = """(net 8 "TEST")
        (footprint "short" (at 11 10) (property "Reference" "J1")
          (net_tie_pad_groups "1,2")
          (pad "1" smd rect (at -0.5 0) (size 1 1) (layers "B.Cu") (net 1))
          (pad "2" smd rect (at 0.5 0) (size 1 1) (layers "B.Cu") (net 8)))"""
    path.write_text(path.read_text().rstrip()[:-1] + issue + ")")
    r = result(job)
    assert r["status"] == "partial" and rule in r["excluded_reasons"]
    assert not r["summary"]["transitions_ok"]
    assert r["summary"]["reference_conditions"][0]["reason"] == rule
    assert r["summary"]["windows"]
    assert all(
        max(w["start_mm"][0], w["end_mm"][0]) < 10 or min(w["start_mm"][0], w["end_mm"][0]) > 12
        for w in r["summary"]["windows"]
    )


def test_short_blocks_pairing_without_fabricating_ambiguity(tmp_path):
    job = pair_task(tmp_path)
    path = Path(job["project"])
    path.write_text(
        path.read_text().rstrip()[:-1]
        + '(segment (start 8 10) (end 8 10.8) (width 0.24) (layer "F.Cu") (net 2)))'
    )
    r = result(job)
    assert r["summary"]["pairing_status"] == "not_attempted"
    assert not r["summary"]["windows"] and r["summary"]["skew_mm"] is None
    assert "not_attempted" in r["excluded_reasons"] and "ambiguous_pairing" not in r["excluded_reasons"]
