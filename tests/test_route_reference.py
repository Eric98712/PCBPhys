"""Farther copper can explain an adjacent gap, never promote it to an SI channel."""

from __future__ import annotations

import json
from math import dist
from pathlib import Path
from types import SimpleNamespace

import pytest
import shapely as sh
from shapely.affinity import rotate

from pcbphys import board, physics
from pcbphys.board import route_windows
from pcbphys.board.report import render_html
from pcbphys.board.route_layout import Routing
from pcbphys.board.route_reference import _projection, _subtract, distant_reference
from pcbphys.jlceda.layout import Feature, Layout

EX = Path(__file__).resolve().parents[1] / "examples/board/assembly"


def make(features, *, signal=0, angle=0.0, clearance=0.4):
    def turn(g):
        return rotate(g, angle, origin=(-2.3, 6.3))

    axis = turn(sh.LineString([(0, 0), (10, 0)]))
    layers = {i: [] for i in range(6)}
    for i, (k, net, geom) in enumerate(features):
        shape = turn(geom)
        layers[k].append(Feature(f"F{i}", "FILL", net, shape, shape))
    layers[signal].append(Feature("trace", "LINE", "X", axis.buffer(0.1), axis, 0.1))
    eye = Layout(turn(sh.box(-12, -12, 22, 12)), layers, {}, {})
    stack = {"layers": [{"id": i, "z_mm": 0.2 * i, "thickness_um": 35.0} for i in range(6)]}
    s = Routing(eye, stack, "test", False)
    req = SimpleNamespace(net="X", reference_net="GND", clearance_mm=clearance)
    t = {"layer": signal, "reference_layers": s.adjacent(signal), "width_mm": 0.2, "line_ids": ["trace"]}
    t["reference_projection"] = _projection(s, req, t, axis)
    return s, req, t, axis


def check(observations):
    for row in observations:
        assert 0 <= row["corridor_mm"] <= row["unobstructed_mm"] + 1e-10 <= row["projected_mm"] + 2e-10
        for k in ("projected", "unobstructed", "corridor"):
            assert sum(x["length_mm"] for x in row[k]) == pytest.approx(row[k + "_mm"])
            for x in row[k]:
                assert dist(x["start_mm"], x["end_mm"]) == pytest.approx(x["length_mm"])


def test_intersecting_and_nested_cuts_across_multiple_gaps():
    spans = [[0, 3], [4, 6], [7, 10], [11, 12]]
    cuts = [[0.5, 0.8], [0.6, 0.7], [2, 5], [4, 5], [5, 7], [7, 9], [10, 11], [12, 14]]
    assert _subtract(spans, cuts) == [[0, 0.5], [0.8, 2], [9, 10], [11, 12]]
    assert _subtract(spans, [[0, 12]]) == []
    assert _subtract(spans, []) == spans


@pytest.mark.parametrize("angle", [0, 25.7, 45, 89.9, 177.1, 270])
def test_partial_layers_disjoint_nearest_first_and_overlapping_blockers(angle):
    s, req, t, axis = make(
        [
            (1, "GND", sh.box(-3, -5, 1, 5)),
            (2, "GND", sh.box(-3, -5, 6, 5)),
            (3, "GND", sh.box(-3, -5, 18, 5)),
            (4, "GND", sh.box(-3, -5, 18, 5)),
            (1, "PWR", sh.box(2, -5, 4, 5)),
            (1, "PWR", sh.box(3, -5, 5, 5)),
            (2, "X", sh.box(7, -5, 9, 5)),
        ],
        angle=angle,
    )
    assert t["reference_projection"]["common_mm"] == pytest.approx(1)
    a, b = distant_reference(s, req, t, axis)
    check([a, b])
    assert [a["reference_layer"], b["reference_layer"]] == [2, 3]
    assert [a["projected_mm"], b["projected_mm"]] == pytest.approx([5, 4])
    assert [a["unobstructed_mm"], b["unobstructed_mm"]] == pytest.approx([2, 2])
    assert a["projected"][0]["offset_mm"] == pytest.approx([1, 6])
    assert b["projected"][0]["offset_mm"] == pytest.approx([6, 10])
    assert {v["object_id"] for v in a["intervening_copper"]} == {"F4", "F5"}
    assert b["intermediate_layers"] == [1, 2]
    assert b["intervening_copper"][0]["object_id"] == "F6"
    assert not a["corridor"] and not b["corridor"]


def test_opposite_sides_are_independent_on_an_inner_layer():
    plane = sh.box(-9, -10, 20, 10)
    s, req, t, axis = make([(0, "GND", plane), (5, "GND", plane)], signal=3, clearance=2)
    above, below = distant_reference(s, req, t, axis)
    check([above, below])
    assert above["intermediate_layers"] == [2, 1] and below["intermediate_layers"] == [4]
    assert above["face_gap_mm"] == pytest.approx(0.565)
    assert above["clearance_mm"] == pytest.approx(2.825)
    assert below["face_gap_mm"] == pytest.approx(0.365)
    assert below["clearance_mm"] == 2
    assert above["corridor_mm"] == below["corridor_mm"] == pytest.approx(10)
    assert t["reference_projection"]["common_mm"] == 0


@pytest.mark.parametrize("layer,net", [(0, "X"), (1, "X"), (1, "GND"), (2, "PWR")])
def test_nearby_metal_can_block_margin_without_blocking_the_centreline(layer, net):
    s, req, t, axis = make([(2, "GND", sh.box(-7, -7, 17, 7)), (layer, net, sh.box(-1, 1, 11, 1.4))])
    (row,) = distant_reference(s, req, t, axis)
    check([row])
    assert row["unobstructed_mm"] == row["projected_mm"] == 10
    assert row["corridor_mm"] == 0 and not row["intervening_copper"]


def test_round_pad_and_trace_have_radius_even_if_their_centres_miss():
    s, req, t, axis = make([(2, "GND", sh.box(-7, -7, 17, 7))])
    for kind, geom in [("VIA", sh.Point(2, 0.3)), ("LINE", sh.LineString([(5, 0.3), (7, 0.3)]))]:
        s.layout.layers[1].append(Feature(kind, kind, "PWR", geom.buffer(0.5), geom, 0.5))
    (row,) = distant_reference(s, req, t, axis)
    assert {x["kind"] for x in row["intervening_copper"]} == {"VIA", "LINE"}
    assert 6.398 < row["unobstructed_mm"] <= 6.4
    assert row["projected_mm"] == 10


def test_no_projection_into_wrong_net_or_full_adjacent_plane():
    plane = sh.box(-4, -4, 14, 4)
    assert not distant_reference(*make([(1, "GND", plane), (2, "GND", plane)]))
    assert not distant_reference(*make([(2, "PWR", plane)]))
    assert not distant_reference(*make([]))


def test_saved_four_layer_data_and_reused_geometry(tmp_path):
    d = json.loads((EX / "tree.json").read_bytes())
    p = tmp_path / "Tree.epcb2"
    lines = (EX / "Tree.epcb2").read_bytes().splitlines(keepends=True)
    p.write_bytes(b"".join(line for line in lines if b"face080000000002" not in line))
    session = board.RouteSession()
    result = session.solve(d, base_dir=tmp_path)
    r = result["analyses"]["path"]["result"]
    assert r["circuit"]["metrics"] is None
    assert not r["summary"]["whole_route_si_evaluated"]
    assert all(w["layer"] == 2 for w in r["summary"]["windows"])
    rows = r["summary"]["distant_reference"]
    assert rows and all(a["intermediate_layers"] == [15] for a in rows)
    assert all(a["reference_layer"] == 16 and a["signal_layer"] == 1 for a in rows)
    assert all(a["face_gap_mm"] == pytest.approx(0.335) for a in rows)
    assert sum(a["corridor_mm"] for a in rows) > 0
    html = render_html(result)
    assert "查看隔层参考铜" in html and "1 → 15 → 16" in html
    payload = physics.evaluate({"id": "f", "task": d}, root=tmp_path)
    assert payload["result"]["analyses"]["path"]["route"]["distant_reference"] == rows
    rows.clear()
    assert session.solve(d, base_dir=tmp_path) == board.solve(d, base_dir=tmp_path)
    p.write_bytes(b"".join(lines))
    fresh = session.solve(d, base_dir=tmp_path)
    assert not fresh["analyses"]["path"]["result"]["summary"]["distant_reference"]


def test_saved_six_layer_data_never_promotes_an_isolated_farther_fill(tmp_path):
    d = json.loads((EX / "via-route.json").read_bytes())
    raw = (EX / d["project"]).read_text(encoding="utf-8")
    one, two = (raw.index(f'(zone (net 2) (net_name "GND") (layer "In{i}.Cu")') for i in (1, 2))
    boardfile = tmp_path / "six.kicad_pcb"
    boardfile.write_text(raw[:one] + raw[two:], encoding="utf-8")
    d["project"] = boardfile.name
    r = board.solve(d, base_dir=tmp_path)["analyses"]["path"]["result"]
    assert "missing_reference" in r["excluded_reasons"]
    assert not r["circuit"]["metrics"]
    assert all(w["layer"] == "B.Cu" for w in r["summary"]["windows"])
    (row,) = r["summary"]["distant_reference"]
    assert row["reference_layer"] == "In2.Cu" and row["signal_layer"] == "F.Cu"
    assert row["intermediate_layers"] == ["In1.Cu"] and row["face_gap_mm"] == pytest.approx(0.375)
    assert 0 < row["corridor_mm"] < row["unobstructed_mm"] <= 15


def test_distant_overlay_errors_leave_the_normal_channel_intact(monkeypatch):
    task = EX / "tree.json"
    base = board.solve_file(task)["analyses"]["path"]

    def fail(*a):
        raise sh.errors.GEOSException("injected failure of optional geometry")

    monkeypatch.setattr(route_windows, "distant_reference", fail)
    out = board.solve_file(task)
    row = out["analyses"]["path"]
    assert row["status"] == base["status"] == "ok"
    assert row["result"]["circuit"] == base["result"]["circuit"]
    assert row["result"]["summary"]["distant_unavailable_runs"]
    assert not row["result"]["summary"]["distant_reference"]
    assert "隔层投影未能完成" in render_html(out)
