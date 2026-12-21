"""Rank independent matched local waves, including staggered and simultaneous neighbors."""

import math

import pytest
from route_coupons import coupon

from pcbphys import board, coupling
from pcbphys.board.report import render_html


def study(tmp_path, layers, gap=0.16, *, slot=False, budget=64):
    tracks = [
        ("CLK", "F.Cu", [(5, 10), (32, 10), (60, 10)]),
        ("DATA_A", "F.Cu", [(28, 10.24 + gap), (18, 10.24 + gap), (8, 10.24 + gap)]),
        ("DATA_B", "F.Cu", [(15, 9.32), (30, 9.32)]),
        ("DATA_B", "F.Cu", [(45, 9.32), (50, 9.32)]),
        ("OTHER", "B.Cu", [(5, 10.3), (60, 10.3)]),
        ("SLOPE", "F.Cu", [(35, 10.5), (37, 12.5)]),
    ]
    task = coupon(tmp_path, layers, tracks, slot=slot)
    task["analyses"]["path"].update(net="CLK", crosstalk={"max_gap_mm": 1.0}, max_windows=budget)
    report = board.solve(task)
    row = report["analyses"]["path"]
    assert row["result"], row
    return report, row["result"]["summary"]["crosstalk"]


@pytest.mark.parametrize("layers", [4, 6])
def test_staggered_parallel_ranking_and_spacing(tmp_path, layers):
    report, result = study(tmp_path, layers)
    assert result["status"] == "ok", result["excluded"]
    a, b, short = result["segments"]
    assert [v["aggressor"]["net"] for v in (a, b, short)] == ["DATA_A", "DATA_B", "DATA_B"]
    assert a["peak_abs"] > b["peak_abs"] > short["peak_abs"]
    assert a["layer"] == "F.Cu" and a["length_mm"] == pytest.approx(20)
    assert a["start_mm"] == [8, 10] and a["end_mm"] == [28, 10]
    assert a["aggressor"]["start_mm"] == pytest.approx([8, 10.4])
    assert len(a["aggressor"]["line_ids"]) == 2 and a["gap_mm"] == pytest.approx(0.16)
    assert a["omitted_parallel_nets"] == ["DATA_B"]
    assert short["omitted_parallel_nets"] == []
    model = coupling.solve(
        {
            "format": "pcbphys.coupling/1",
            "name": "Reference",
            "stackup": {"kind": "microstrip", "height_mm": 0.16, "thickness_mm": 0.035, "er": 4.1},
            "sections": [{"kind": "pair", "length_mm": 20, "gap_mm": 0.16, "widths_mm": [0.24, 0.24]}],
            "reference_ohm": 50,
            "sweep": {"stop_hz": 900e6, "points": 51},
        }
    )
    for key in ("next", "fext"):
        av, bv, sv = (v[key]["peak_abs"] for v in (a, b, short))
        assert av == pytest.approx(model["metrics"][key]["peak_abs"], rel=0.02)
        assert result["aggregate"][key]["sum_abs"] == pytest.approx(av + bv + sv)
        assert result["aggregate"][key]["rss_abs"] == pytest.approx(math.hypot(av, bv + sv))
    _, distant = study(tmp_path, layers, gap=0.85)
    far = next(v for v in distant["segments"] if v["aggressor"]["net"] == "DATA_A")
    assert far["peak_abs"] < 0.5 * a["peak_abs"]
    assert distant["segments"][0]["aggressor"]["net"] == "DATA_B"
    assert distant["segments"][0]["peak_abs"] == pytest.approx(b["peak_abs"], rel=0.01)
    assert "RSS" in render_html(report) and "DATA_A" in render_html(report)


def test_cut_and_budget_exclude_unresolved_contributions(tmp_path):
    report, result = study(tmp_path, 4, slot=True, budget=1)
    assert result["status"] == "partial" and len(result["segments"]) == 1
    assert result["aggregate"]["worst"]["sum_abs"] == result["segments"][0]["peak_abs"]
    reasons = {m["reason"] for m in report["markers"] if m["kind"] == "route_crosstalk"}
    assert {"reference_margin", "window_budget_exceeded"} <= reasons


def test_three_simultaneous_nets_and_explicit_opt_in(tmp_path):
    job = coupon(
        tmp_path,
        4,
        [
            ("V", "F.Cu", [(5, 10), (60, 10)]),
            ("A", "F.Cu", [(8, 10.4), (30, 10.4)]),
            ("B", "F.Cu", [(15, 9.36), (37, 9.36)]),
            ("C", "F.Cu", [(20, 10.98), (42, 10.98)]),
        ],
    )
    req = job["analyses"]["path"]
    req.update(net="V")
    original = board.solve(job)["analyses"]["path"]["result"]
    assert "crosstalk" not in original["summary"]
    assert {"pair", "nets", "crosstalk"}.isdisjoint(original["specification"])
    req.update(crosstalk={})
    updated = board.solve(job)["analyses"]["path"]["result"]
    assert updated["runs"] == original["runs"]
    study = updated["summary"]["crosstalk"]
    assert study["status"] == "ok"
    assert [v["aggressor"]["net"] for v in study["segments"]] == ["A", "B", "C"]
    assert study["aggregate"]["worst"]["rss_abs"] < study["aggregate"]["worst"]["sum_abs"]


def test_victim_follows_inner_layer_and_reverse_diagonal(tmp_path):
    job = coupon(
        tmp_path,
        6,
        [
            ("V", "In1.Cu", [(5, 10), (15, 10), (29, 24)]),
            ("A", "In1.Cu", [(27, 22.6), (18, 13.6)]),
            ("B", "In1.Cu", [(6, 9.5), (12, 9.5)]),
        ],
        vias=[("GND", 8, 20)],
    )
    job["analyses"]["path"].update(net="V", crosstalk={})
    result = board.solve(job)["analyses"]["path"]["result"]["summary"]["crosstalk"]
    assert result["status"] == "ok", result["excluded"]
    a, b = result["segments"]
    assert a["aggressor"]["net"] == "A" and b["aggressor"]["net"] == "B"
    assert a["layer"] == "In1.Cu" and a["length_mm"] == pytest.approx(9 * math.sqrt(2))
    assert a["gap_mm"] == pytest.approx(0.6 / math.sqrt(2) - 0.24)
    assert a["aggressor"]["end_mm"] == pytest.approx([27, 22.6])
