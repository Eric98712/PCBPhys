"""CAD invariants on synthetic boards only. No external corpus is required."""

import itertools
from math import cos, dist, pi, radians, sin
from pathlib import Path

import pytest
import sexpdata
import shapely as sh
from route_coupons import coupon
from test_board_components import chip
from test_board_kicad_layout import LINE, PADS, PLANE, channel, dc, evaluate, inspect, pcb

from pcbphys import board
from pcbphys.board.components import parse_capacitance_nf, parse_resistance_ohm
from pcbphys.board.kicad_curves import SAG_MM, arc
from pcbphys.board.kicad_layout import Snapshot
from pcbphys.board.route_graph import runs, topology
from pcbphys.jlceda.geometry import Exclusion
from pcbphys.stackup import parse_root


@pytest.mark.parametrize("depth", [-0.01, 0, 0.000002, 0.0005, 0.0011, 0.03])
def test_keepout_depth_and_saved_metal(depth):
    y = 18 - depth
    zone = f"""(zone (layer "In1.Cu") (keepout (copperpour not_allowed))
    (polygon (pts (xy 2 {y}) (xy 20 {y}) (xy 20 19) (xy 2 19))))"""
    layout = inspect(pcb(PLANE + zone))
    assert layout.layers["In1.Cu"][0].geom.area == 22 * 17
    if depth > 0.001:
        with pytest.raises(Exclusion, match="keepout_conflict"):
            layout.require({"GND"})
    else:
        layout.require({"GND"})
        assert [n["reason"] for n in layout.geometry_notes] == (
            ["keepout_boundary"] if depth > 0 else []
        )


def test_thin_rule_and_real_track_intrusion_survive():
    strip = """(zone (layer "In1.Cu") (keepout (copperpour not_allowed))
       (polygon (pts (xy 3 4) (xy 7 4) (xy 7 4.001) (xy 3 4.001))))"""
    track = """(zone (layer "F.Cu") (keepout (tracks not_allowed))
       (polygon (pts (xy 3 5.1999) (xy 7 5.1999) (xy 7 6) (xy 3 6))))"""
    layout = inspect(pcb(PLANE + LINE + strip + track))
    for net in ("GND", "SIG"):
        with pytest.raises(Exclusion, match="keepout_conflict"):
            layout.require({net})


def _route(tmp_path, tracks, vias=()):
    task = coupon(tmp_path, 4, tracks, vias=vias)
    task["analyses"]["path"]["net"] = "SIG"
    return task


def _graph(task):
    raw = Path(task["project"]).read_bytes()
    return topology(Snapshot(parse_root(raw), "a" * 64).routing, "SIG")


@pytest.mark.parametrize("reverse", [True, False])
def test_short_join_preserves_bends_length_and_ids(tmp_path, reverse):
    points = [(4, 6), (12, 6), (12.08, 6.08), (20, 6.08)]
    if reverse:
        points.reverse()
    g = _graph(_route(tmp_path, [("SIG", "F.Cu", points)]))
    assert g["issues"] == []
    assert len(list(runs(g))) == 3
    assert g["trace_length_mm"] == pytest.approx(sum(dist(a, b) for a, b in itertools.pairwise(points)))
    assert {e["object_id"] for e in g["edges"].values()} == {"L1", "L2", "L3"}


@pytest.mark.parametrize("mode", ["other_layer", "foreign", "gap", "tee", "hairpin", "parallel"])
def test_short_join_must_be_unique_and_local(tmp_path, mode):
    tracks = [
        ("SIG", "F.Cu", [(4, 6), (12, 6)]),
        ("SIG", "F.Cu", [(12.1, 6.1), (20, 6.1)]),
    ]
    if mode == "parallel":
        tracks[1] = ("SIG", "F.Cu", [(10, 6.1), (20, 6.1)])
    else:
        if mode == "hairpin":
            tracks[1] = ("SIG", "F.Cu", [(12.1, 6.1), (4, 6.1)])
        tracks.append(
            (
                "OTHER" if mode == "foreign" else "SIG",
                "B.Cu" if mode == "other_layer" else "F.Cu",
                [(12.01 if mode == "gap" else 12, 6), (12.1, 6.1)],
            )
        )
    if mode == "tee":
        tracks.append(("SIG", "F.Cu", [(12.05, 6.05), (12.05, 4)]))
    g = _graph(_route(tmp_path, tracks))
    reasons = {m["reason"] for m in g["issues"]}
    assert "side_contact" in reasons
    if mode == "foreign":
        assert "foreign_contact" in reasons
    if mode == "tee":
        assert any(n["kind"] == "branch" for n in g["nodes"].values())


@pytest.mark.parametrize("mode", ["splice", "bend", "short", "tee", "shift", "offset", "step"])
def test_via_samples_only_the_true_straight_run(tmp_path, mode):
    tracks = [
        ("SIG", "F.Cu", [(5, 16), (40, 16)]),
        ("SIG", "B.Cu", [(40.02 if mode == "shift" else 40, 16), (40.08, 16)]),
    ]
    if mode != "short":
        tracks.append(("SIG", "B.Cu", [(52, 20 if mode == "bend" else 16), (40.08, 16)]))
    if mode == "tee":
        tracks.append(("SIG", "B.Cu", [(40.08, 16), (40.08, 10)]))
    task = _route(tmp_path, tracks, [("SIG", 40, 16), ("GND", 40, 18.5)])
    if mode == "offset":
        task["analyses"]["path"]["probe_offset_mm"] = 0.1
    if mode == "step":
        path = Path(task["project"])
        raw = path.read_text(encoding="utf8")
        path.write_text(
            raw.replace("(end 40.08 16) (width 0.24) ", "(end 40.08 16) (width 0.2) ", 1),
            encoding="utf8",
        )
    result = board.solve(task)["analyses"]["path"]["result"]
    (via,) = result["transitions"]
    if mode == "splice":
        assert via["status"] == "ok"
        assert len(result["runs"]) == 2
        assert {p["line_id"] for p in via["reference_probes"]} == {"L1", "L3"}
        assert not result["topology"]["issues"]
    elif mode == "shift":
        assert "off_centre_contact" in via["reasons"]
    else:
        assert "probe_outside_arm" in via["reasons"]
        if mode == "bend":
            assert "off_centre_contact" not in via["reasons"]


def test_pad_internal_splice_and_distinct_contacts(tmp_path):
    stub = LINE.replace("21 5", "3.1 5")
    main = LINE.replace("3 5", "3.1 5").replace("wire", "next")
    for extra in ("", LINE.replace("3 5", "3.1 5").replace("21 5", "3.1 12").replace("wire", "tee")):
        report = evaluate(tmp_path, pcb(PADS + PLANE + stub + main + extra), path=channel("route"))
        g = report["analyses"]["path"]["result"]["topology"]
        assert ("ambiguous_pad_tap" in {m["reason"] for m in g["issues"]}) == bool(extra)
        assert any(n["kind"] == "branch" for n in g["nodes"].values()) == bool(extra)


_DOT = '(segment (start 9 12) (end 9 12) (width .22) (layer "F.Cu") (net 3) (uuid "dot"))'
_HOLE = '(via (at 9 12) (size .5) (drill .2) (layers "F.Cu" "B.Cu") (net 3))'
_LAND = """(footprint "land" (at 9 12) (property "Reference" "X")
   (pad "1" smd rect (at 0 0) (size .5 .5) (layers "F.Cu") (net 3)))"""


@pytest.mark.parametrize("land", [_HOLE, _LAND])
def test_zero_length_proven_redundant(land):
    layout = inspect(pcb(land + _DOT))
    layout.require({"OTHER"})
    (note,) = layout.geometry_notes
    assert note["reason"] == "redundant_track" and note["object_id"] == "dot"
    assert not any(f.kind == "LINE" for f in layout.layers["F.Cu"])


@pytest.mark.parametrize(
    "land",
    [
        "",
        _HOLE.replace("net 3", "net 2"),
        _LAND.replace("F.Cu", "B.Cu"),
        _LAND.replace("9 12", "9.2 12"),
        _HOLE.replace(".5", ".21"),
    ],
)
def test_zero_length_unconfirmed_is_a_local_obstacle(tmp_path, land):
    bad = channel("route") | {"net": "OTHER"}
    r = evaluate(tmp_path, pcb(PADS + LINE + land + _DOT), ok=dc(), blocked=bad)
    assert r["analyses"]["ok"]["status"] == "ok"
    assert r["analyses"]["blocked"]["reasons"] == ["invalid_track"]
    assert r["discovery"]["geometry"]["net_exclusions"]["OTHER"][0]["at_mm"] == [9, 12]
    near = evaluate(tmp_path, pcb(PADS + LINE + _DOT.replace("9 12", "9 5")), rail=dc())
    assert near["analyses"]["rail"]["reasons"] == ["invalid_track"]


@pytest.mark.parametrize("angle", [90, -90, 180, -230, 315])
def test_legacy_arc_signed_sweep_and_sag(angle):
    line, length = arc(sexpdata.loads(f"(gr_arc (start 4 6) (end 6 6) (angle {angle}))"))
    assert length == pytest.approx(abs(radians(angle)) * 2)
    assert line.coords[0] == (6, 6)
    for i in (0.5, 1):
        t = radians(angle) * i
        assert line.coords[round(i * (len(line.coords) - 1))] == pytest.approx(
            (4 + 2 * cos(t), 6 + 2 * sin(t))
        )
    assert 2 - line.distance(sh.Point(4, 6)) <= SAG_MM
    if angle == -90:
        assert length == pytest.approx(pi)
        assert line.coords[-1] == pytest.approx((4, 4))


@pytest.mark.parametrize("extra", ["(angle 0)", "(angle 360)", "(angle -400)", "(angle 90) (mid 1 1)"])
def test_legacy_ambiguous_arc_rejected(extra):
    with pytest.raises(ValueError):
        arc(sexpdata.loads(f"(gr_arc (start 0 0) (end 1 0) {extra})"))


@pytest.mark.parametrize(
    ("value", "nf"),
    [
        ("u1", 100),
        ("4u7", 4700),
        ("100n", 100),
        ("0.1µF/50V", 100),
        ("C_100n_0402", 100),
        ("1M", None),
        ("100nf/10uF", None),
        ("1u/0V", None),
        ("R_100n_0402", None),
        ("u1 DNP", None),
    ],
)
def test_capacitor_labels(value, nf):
    assert parse_capacitance_nf(value) == nf


@pytest.mark.parametrize(
    ("value", "ohm"),
    [
        ("8.06k±1%", 8060),
        ("R_10k_0402", 10000),
        ("1m 1%", 0.001),
        ("1M 1%", 1e6),
        ("4.7k/1%", None),
        ("4.7k 1", None),
        ("4k7±100%", None),
        ("C_10k_0402", None),
        ("10k DNP", None),
    ],
)
def test_resistor_labels(value, ohm):
    result = parse_resistance_ohm(value)
    if ohm is None:
        assert result is None
    else:
        assert result == pytest.approx(ohm)


def test_connector_filter_array_and_population(tmp_path):
    parts = "".join(chip(ref, "u1", "C_0402", [1, 2]) for ref in ("CN1", "CE2", "CO3", "C4"))
    parts += chip("RN1", "10k 1%", "R_0402", [1, 2, 3])
    parts += chip("R2", "R_10k_0603", "R_0402", [1, 2])
    parts += chip("C5", "4u7", "C_0402", [1, 2]).replace("(at 15", "(attr smd dnp) (at 15")
    rows = {p["reference"]: p for p in evaluate(tmp_path, pcb(parts))["discovery"]["components"]}
    assert set(rows) == {"C4", "C5", "RN1", "R2"}
    assert rows["C4"]["c_nf"] == 100
    for ref, why in [
        ("RN1", "expected_two_terminals"),
        ("R2", "conflicting_package"),
        ("C5", "do_not_populate"),
    ]:
        assert rows[ref]["status"] == "unresolved" and why in rows[ref]["reasons"]


def test_rotated_text_is_local_but_still_blocks_copper(tmp_path):
    text = """(gr_text "ABCD" (at 10 13 90) (layer "F.Cu")
              (effects (font (size 1 .8) (thickness .12))))"""
    good = evaluate(tmp_path, pcb(PADS + LINE + text), rail=dc())
    assert good["analyses"]["rail"]["status"] == "ok"
    (obstacle,) = good["discovery"]["geometry"]["bounded_obstacles"]
    x, y, u, v = obstacle["bounds_mm"]
    assert 1 < u - x < 3 < v - y < 8
    near = evaluate(tmp_path, pcb(PADS + LINE + text.replace("10 13", "10 7")), rail=dc())
    assert near["analyses"]["rail"]["reasons"] == ["copper_graphic"]
    for unknown in (text.replace("ABCD", "${REFERENCE}"), text.replace("font", 'font (face "custom")')):
        (obstacle,) = inspect(pcb(unknown)).blockers.values()
        assert obstacle["reason"] == "unresolved_graphic_layer"
        assert obstacle["bounds_mm"] == [0, 0, 24, 20]


def test_footprint_text_uses_transformed_anchor_and_saved_angle():
    fp = """(footprint "mark" (at 12 10 90) (property "Reference" "LOGO")
              (fp_text user "A1B2" (at 3 0 90) (layer "B.Cu")
               (effects (font (size 1 1) (thickness .14)) (justify mirror left))))"""
    (obstacle,) = inspect(pcb(fp)).blockers.values()
    assert obstacle["at_mm"] == pytest.approx([12, 7])
    x, y, u, v = obstacle["bounds_mm"]
    assert u - x < 3 and v - y > 8


def test_split_via_cannot_probe_past_a_mid_record_tee(tmp_path):
    tracks = [
        ("SIG", "F.Cu", [(5, 16), (40, 16)]),
        ("SIG", "B.Cu", [(40, 16), (40.08, 16), (56, 16)]),
        ("SIG", "B.Cu", [(40.47, 16), (40.47, 21)]),
    ]
    task = _route(tmp_path, tracks, [("SIG", 40, 16), ("GND", 40, 18.5)])
    result = board.solve(task)["analyses"]["path"]["result"]
    (via,) = result["transitions"]
    assert "probe_outside_arm" in via["reasons"]
    assert all(p["signal_layer"] != "B.Cu" for p in via["reference_probes"])
    assert any(n["kind"] == "branch" for n in result["topology"]["nodes"].values())
