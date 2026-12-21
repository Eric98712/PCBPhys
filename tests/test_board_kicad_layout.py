"""Engineering board entry. Every small PCB mutation below is in a temporary file."""

from __future__ import annotations

import math
from pathlib import Path

import jsonschema
import numpy as np
import pytest
import shapely as sh

from pcbphys import board
from pcbphys.board.kicad_curves import SAG_MM, arc
from pcbphys.board.kicad_layout import Snapshot
from pcbphys.board.report import render_html
from pcbphys.report_schema import report_schema
from pcbphys.stackup import parse_root

ROOT = Path(__file__).parents[1]
BASIC = (ROOT / "examples/multilayer/boards/surface-6.kicad_pcb").read_text(encoding="utf8")
HEADER = BASIC[: BASIC.index("(net 0")]
EDGE = '(gr_rect (start 0 0) (end 24 20) (layer "Edge.Cuts"))'
NETS = '(net 0 "") (net 1 "SIG") (net 2 "GND") (net 3 "OTHER")'
LINE = '(segment (start 3 5) (end 21 5) (width 0.4) (layer "F.Cu") (net 1) (uuid "wire"))'
PADS = """(footprint "probe" (layer "F.Cu") (at 0 0) (property "Reference" "P")
    (pad "1" smd circle (at 3 5) (size .4 .4) (layers "F.Cu" "F.Mask") (net 1))
    (pad "2" smd circle (at 21 5) (size .4 .4) (layers "F.Cu" "F.Mask") (net 1)))"""
PLANE = """(zone (net 2) (layer "In1.Cu") (fill yes)
    (polygon (pts (xy 1 1) (xy 23 1) (xy 23 18) (xy 1 18)))
    (filled_polygon (layer "In1.Cu") (pts (xy 1 1) (xy 23 1) (xy 23 18) (xy 1 18))))"""
EXTRA = """(footprint "fixture" (layer "B.Cu") (at 12 14 90) (property "Reference" "A")
    (pad "MP" smd rect (at -1 0 90) (size 1 .8) (layers "F.Cu") (uuid "u") (net 3))
    (pad "MP" smd rect (at 1 0 90) (size 1 .8) (layers "B.Cu") (uuid "u") (net 2))
    (pad "" smd rect (at 0 1) (size .5 .5) (layers "B.Paste"))
    (pad "" np_thru_hole circle (at 0 2) (size .8 .8) (drill .8) (layers "F&B.Cu" "*.Mask"))
    (pad "" smd rect (at 0 3) (size .5 .5) (layers "F.Cu")))
    (arc (start 4 12) (mid 6 10) (end 8 12) (layer "F.Cu") (width .2) (net 3) (uuid "turn"))
    (generated (type tuning_pattern) (layer "F.Cu") (members "turn"))
    (zone (layer "F.Cu") (keepout (tracks not_allowed) (copperpour not_allowed))
      (polygon (pts (xy 9 14) (xy 10 14) (xy 10 15) (xy 9 15))))"""
SLOT = """(footprint "test" (layer "F.Cu") (at 10 10) (property "Reference" "J")
    (pad "1" thru_hole oval (at 0 0 30) (size 3 2) (drill oval 2 1)
       (layers "*.Cu" "*.Mask") (net 1))
    (pad "2" connect oval (at 0 0 30) (size 3 2) (layers "B.Cu" "B.Mask") (net 1)))"""


def pcb(objects=LINE + PADS + PLANE, edges=EDGE):
    return (HEADER + NETS + edges + objects + ")").encode()


def inspect(raw):
    return Snapshot(parse_root(raw), "a" * 64).layout


def dc(start="P.1", end="P.2", **kwargs):
    return {
        "kind": "dc",
        "plating_um": 20,
        "contacts": [{"id": "source", "pad_id": start}, {"id": "sink", "pad_id": end}],
        "ports": [{"id": "I", "positive": "source", "negative": "sink"}],
        "cases": [{"id": "unit", "currents_a": {"I": 1}}],
        **kwargs,
    }


def channel(kind):
    data = {
        "kind": kind,
        "reference_net": "GND",
        "reference_ohm": 50,
        "loss": {"model": "lossless"},
        "settings": {"extent_h": 96},
        "clearance_mm": 1.4,
    }
    if kind != "eye":
        data["sweep"] = {"stop_hz": 1e8, "points": 51}
    else:
        data.update(edge={"rise_ps": 180, "incident_v": 1}, bitrate_bps=1e9)
    if kind == "route":
        data.update(net="SIG")
    else:
        data.update(nets=["SIG"], signal_layer="F.Cu")
    return data


def evaluate(tmp_path, raw, **analyses):
    path = tmp_path / "source.kicad_pcb"
    path.write_bytes(raw)
    result = board.solve(
        {
            "format": "pcbphys.board/1",
            "project": path.name,
            "source": "Synthetic six-layer test",
            "name": "engineering",
            "analyses": analyses,
        },
        base_dir=tmp_path,
    )
    assert raw == path.read_bytes()
    return result


@pytest.mark.parametrize("native", [False, True])
def test_six_layer_import_and_physical_identity(tmp_path, native_core, native):
    from contextlib import nullcontext

    with native_core.activate() if native else nullcontext():
        raw = pcb(LINE + PADS + PLANE + EXTRA)
        r = evaluate(tmp_path, raw, link=dc(), unknown=dc("A.MP"), si=channel("si"), eye=channel("eye"))
        a = r["analyses"]
        assert [a[n]["status"] for n in ("link", "si", "eye")] == ["ok"] * 3
        assert a["unknown"]["reasons"] == ["ambiguous_pad"]
        pins = a["unknown"]["markers"][0]["choices"]
        inv = r["discovery"]["geometry"]
        assert pins == inv["physical_pads"]["A.MP"]
        assert len({p["pad_id"] for p in pins}) == 2
        assert {p["net"] for p in pins} == {"OTHER", "GND"}
        assert {tuple(p["at_mm"]) for p in pins} == {(12, 13), (12, 15)}
        assert inv["apertures_without_copper"] == inv["arc_tracks"] == inv["mechanical_holes"] == 1
        assert inv["saved_fills"] == inv["keepouts"] == len(inv["mechanical_fill_cuts"]) == 1
        assert set(a["link"]["mapping"]["copper_ids_by_net"]) == {"SIG"}
        assert a["link"]["result"]["provenance"]["kicad_sha256"] == r["board"]["board_sha256"]
        assert a["si"]["result"]["geometry"]["board_sha256"] == r["board"]["board_sha256"]
        assert a["eye"]["result"]["geometry"]["board_sha256"] == r["board"]["board_sha256"]
        assert "A.MP" in render_html(r)
        jsonschema.validate(r, board.schema_for("result"))
        original = evaluate(tmp_path, pcb(), link=dc(), si=channel("si"))
        for key, metric in [("link", "z_ohm"), ("si", "metrics")]:
            assert original["analyses"][key]["result"][metric] == a[key]["result"][metric]


def test_pin_selectors_survive_record_reordering(tmp_path):
    p = PADS.replace('"1" smd', '"MP" smd').replace('"2" smd', '"MP" smd')
    raw = pcb(LINE + p)
    rows = evaluate(tmp_path, raw)["discovery"]["geometry"]["physical_pads"]["P.MP"]
    assert all(x["pad_id"].startswith("P.MP#") for x in rows)
    a, b = [p["pad_id"] for p in rows]
    alter = p.splitlines()
    swapped = "\n".join([alter[0], alter[2][:-1], alter[1] + ")"])
    r = evaluate(tmp_path, pcb(LINE + swapped), test=dc(a, b))
    route = r["analyses"]["test"]
    assert route["status"] == "ok"
    assert route["mapping"]["terminals"]["source"]["at_mm"] == pytest.approx([3, 5])


@pytest.mark.parametrize("native", [False, True])
def test_plated_slot_exact_series_resistance_and_kernel_boundary(tmp_path, native_core, native):
    from contextlib import nullcontext

    raw = pcb(SLOT)
    with native_core.activate() if native else nullcontext():
        req = dc("J.1", "J.2")
        mag = {k: v for k, v in req.items() if k != "cases"}
        mag["kind"] = "magnetic"
        result = evaluate(tmp_path, raw, link=req, shell={**req, "via_model": "shell"}, mag=mag)
        a = result["analyses"]
        row = a["link"]
        assert row["status"] == "ok", row["detail"]
        assert row["mapping"]["plated_slot_ids"] == ["J.1"]
        r = row["result"]
        jsonschema.validate(r, report_schema())
        spec = r["specification"]
        slot = spec["vias"][0]
        np.testing.assert_allclose(slot["slot_vector_mm"], [math.sqrt(0.75), -0.5])
        area_mm2 = math.pi * 0.02 * 1.02 + 2 * 0.02 * 1
        height_mm = spec["layers"][-1]["z_mm"] - spec["layers"][0]["z_mm"]
        assert r["z_ohm"][0][0] == pytest.approx(1.724e-8 * 1000 * height_mm / area_mm2, rel=1e-8)
        assert len(r["links"]) == 5
        for n in ("mag", "shell"):
            assert a[n]["reasons"] == ["slot_model"] and a[n]["markers"][0]["at_mm"] == [10, 10]


@pytest.mark.parametrize(
    "extra,reason",
    [
        ('(segment (start 10 4) (end 10 6) (width .2) (layer "F.Cu") (net 0))', "copper_short"),
        (
            '(footprint "F" (at 10 5) (property "Reference" "Y") (pad "" np_thru_hole circle (at 0 0) (size 1 1) (drill 1) (layers "*.Cu")))',
            "mechanical_hole",
        ),
        (
            '(footprint "F" (at 10 5) (property "Reference" "Y") (pad "" smd rect (at 0 0) (size 1 1) (layers "F.Cu")))',
            "copper_short",
        ),
        (
            '(footprint "F" (at 10 5) (property "Reference" "Y") (pad "9" smd roundrect (at 0 0) (size 1 1) (roundrect_rratio .1) (chamfer top_left) (layers "F.Cu") (net 3)))',
            "unsupported_chamfer",
        ),
        ('(arc (start 9 4) (mid 10 5) (end 11 4) (layer "F.Cu") (width .2) (net 3))', "copper_short"),
        (
            '(zone (layer "F.Cu") (net 3) (polygon (pts (xy 9 4) (xy 10 4) (xy 10 6) (xy 9 6))))',
            "missing_saved_fill",
        ),
        (
            '(zone (layer "F.Cu") (keepout (tracks not_allowed)) (polygon (pts (xy 9 4) (xy 10 4) (xy 10 6) (xy 9 6))))',
            "keepout_conflict",
        ),
    ],
)
def test_cannot_discard_obstacles(tmp_path, extra, reason):
    a = evaluate(tmp_path, pcb(PADS + LINE + extra), test=dc())["analyses"]["test"]
    assert a["status"] == "abstain" and a["reasons"] == [reason]
    assert a["markers"][0]["at_mm"] and a["markers"][0]["layer"] == "F.Cu"


def test_missing_zone_as_a_bounded_foreign_obstacle(tmp_path):
    z = '(zone (layer "F.Cu") (net 3) (polygon (pts (xy 9 8) (xy 10 8) (xy 10 9) (xy 9 9))))'
    raw = pcb(PADS + LINE + PLANE + z)
    r = evaluate(tmp_path, raw, dc=dc(), channel=channel("si"))
    assert r["status"] == "ok"
    assert r["discovery"]["geometry"]["bounded_obstacles"][0]["reason"] == "missing_saved_fill"
    for bad in (z.replace(" 8)", " 6)"), z.replace("(net 3)", "(net 1)")):
        a = evaluate(tmp_path, pcb(PADS + LINE + PLANE + bad), test=channel("si"))["analyses"]["test"]
        assert a["status"] == "abstain" and a["reasons"] == ["missing_saved_fill"]


def test_unbounded_and_unsupported_copper_is_never_assumed_empty(tmp_path):
    for extra in [
        '(gr_text "x" (layer "F.Cu"))',
        '(via blind (at 22 12) (layers "F.Cu" "In1.Cu") (net 2))',
        '(generated (type tuning_pattern) (layer "B.Cu") (members "missing"))',
    ]:
        r = evaluate(tmp_path, pcb(LINE + PADS + extra), test=dc())
        assert r["status"] == "abstain" and r["analyses"]["test"]["result"] is None


@pytest.mark.parametrize(
    "mid,end,expected",
    [("0 1", "-1 0", math.pi), ("0 -1", "0 1", 1.5 * math.pi), ("0 1", "0 -1", 1.5 * math.pi)],
)
def test_arcs_major_minor_and_sag(mid, end, expected):
    raw = pcb(f"(arc (start 1 0) (mid {mid}) (end {end}))")
    axis, length = arc(parse_root(raw)[-1])
    assert length == pytest.approx(expected)
    assert axis.distance(sh.Point(0, 0)) >= 1 - SAG_MM - 1e-12
    assert axis.length <= length and axis.length > length * 0.999


def test_arc_is_neither_a_chord_nor_an_si_solution(tmp_path):
    curved = '(arc (start 3 5) (mid 12 14) (end 21 5) (width .4) (layer "F.Cu") (net 1) (uuid "bend"))'
    raw = pcb(curved + PADS + PLANE)
    a = evaluate(tmp_path, raw, route=channel("route"), si=channel("si"), dc=dc(auto_mesh=True))
    route = a["analyses"]["route"]
    assert route["status"] == "abstain" and "curved_trace" in route["reasons"]
    s = route["result"]["summary"]
    assert s["trace_length_mm"] == pytest.approx(9 * math.pi)
    assert s["arc_count"] == 1 and s["uncovered_mm"] == s["trace_length_mm"]
    assert s["coverage_fraction"] == 0 and s["projected_reference_fraction"] is None
    assert "bend" in render_html(a)
    assert a["analyses"]["si"]["reasons"] == ["arc"]
    raw_dc = a["analyses"]["dc"]
    assert raw_dc["result"] is not None, raw_dc["detail"]
    assert raw_dc["result"]["z_ohm"][0][0] > 0.03


def test_edge_arcs_cutouts_and_endpoint_tolerance(tmp_path):
    edges = """(gr_line (start 0 0) (end 24 0) (layer "Edge.Cuts"))
    (gr_line (start 24 0) (end 24 18) (layer "Edge.Cuts"))
    (gr_arc (start 24 18) (mid 23.414214 19.414214) (end 22 20) (layer "Edge.Cuts"))
    (gr_line (start 22 20) (end 0 20) (layer "Edge.Cuts"))
    (gr_line (start 0 20) (end 0 .00004) (layer "Edge.Cuts"))
    (gr_circle (center 10 12) (end 11 12) (layer "Edge.Cuts"))"""
    g = inspect(pcb(LINE + PADS, edges))
    assert len(g.outline.interiors) == 1 and g.joins[0]["gap_mm"] == pytest.approx(0.00004)
    assert g.outline.area == pytest.approx(476, abs=0.001)
    assert not g.outline.covers(sh.Point(10, 12))
    r = evaluate(tmp_path, pcb(LINE + PADS, edges.replace(" 12)", " 5)")), test=dc())
    assert r["analyses"]["test"]["reasons"] == ["board_edge"]
    bad = edges.replace(".00004", ".0004")
    assert evaluate(tmp_path, pcb(LINE + PADS, bad), test=dc())["analyses"]["test"]["reasons"] == [
        "invalid_outline"
    ]


def test_custom_flash_rotates_and_preserves_anchor(tmp_path):
    custom = """(footprint "chip" (at 8 12 90) (property "Reference" "M")
    (pad "1" smd custom (at 1 0 90) (size .4 .4) (layers "F.Cu") (net 3)
     (options (clearance outline) (anchor rect)) (primitives
      (gr_poly (pts (xy 0 -.2) (xy 1 -.2) (xy 1 .2) (xy 0 .2)) (width 0) (fill yes)))))"""
    g = inspect(pcb(custom))
    assert g.pads["M.1"].geom.bounds == pytest.approx([7.8, 10, 8.2, 11.2])
    bad = custom.replace("(width 0)", "(width -1)")
    assert evaluate(tmp_path, pcb(bad + PADS + LINE), test=dc())["analyses"]["test"]["reasons"] == [
        "unsupported_pad"
    ]


def test_npth_punches_the_plane_and_blocks_the_reference(tmp_path):
    hole = '(footprint "F" (at 12 6) (property "Reference" "Y") (pad "" np_thru_hole circle (at 0 0) (size .6 .6) (drill .6) (layers "F&B.Cu")))'
    raw = pcb(PADS + LINE + PLANE + hole)
    g = inspect(raw)
    fill = next(f for f in g.layers["In1.Cu"] if f.kind == "FILL")
    assert not fill.geom.covers(sh.Point(12, 6))
    assert len(fill.geom.interiors) == 1
    r = evaluate(tmp_path, raw, test=channel("si"), dc=dc())
    assert r["analyses"]["test"]["reasons"] == ["mechanical_hole"]
    assert r["analyses"]["dc"]["status"] == "ok"


def test_reused_footprint_references_and_blank_number_do_not_merge(tmp_path):
    # A repeated reference and pad UUID must still select distinct physical terminals.
    unit = """(footprint "probe" (layer "F.Cu") (at X 5) (property "Reference" "X1")
        (pad "" smd circle (at 0 0) (size .4 .4) (layers "F.Cu" "F.Mask") (net 1) (uuid "pin")))"""
    a, b = (unit.replace("at X", f"at {x}") for x in (3, 21))
    row = evaluate(tmp_path, pcb(LINE + a + b), rail=dc("X1.", "X1.any"))["analyses"]["rail"]
    assert row["reasons"] == ["ambiguous_pad"]
    choices = row["markers"][0]["choices"]
    ids = [p["pad_id"] for p in choices]
    assert ids[0] != ids[1] and all(x.startswith("X1.#pin-") for x in ids)
    assert [p["at_mm"] for p in choices] == [[3, 5], [21, 5]]
    result = evaluate(tmp_path, pcb(LINE + b + a), rail=dc(*ids))
    assert result["analyses"]["rail"]["status"] == "ok"
    assert result["analyses"]["rail"]["mapping"]["terminals"]["source"]["at_mm"] == pytest.approx([3, 5])
    same = evaluate(tmp_path, pcb(LINE + a + a), rail=dc())
    assert same["discovery"]["geometry"]["reason"] == "ambiguous_pad_id"


@pytest.mark.parametrize(
    "angle,center", [(0, [10, 10.4]), (90, [10.4, 10]), (180, [10, 9.6]), (-90, [9.6, 10])]
)
def test_bore_offset_in_absolute_pad_axes(angle, center):
    item = f"""(footprint "conn" (at 10 10 90) (property "Reference" "X")
        (pad "1" thru_hole oval (at 0 0 {angle}) (size 1.5 2.2) (drill .75 (offset 0 .4))
          (layers "*.Cu" "*.Mask") (net 1)))"""
    g = inspect(pcb(item))
    assert g.holes["X.1"].xy == [10, 10]
    assert g.anchors["X.1"]["land_at_mm"] == pytest.approx(center)
    assert g.pads["X.1"].geom.centroid.coords[0] == pytest.approx(center)


@pytest.mark.parametrize(
    "item,reason",
    [
        ('(via blind (at 10 Y) (size .6) (drill .2) (layers "F.Cu" "In1.Cu") (net 3))', "via_span"),
        (
            '(footprint "T" (at 10 Y) (property "Reference" "B") (pad "" thru_hole circle (at 0 0) (size 1 1) (drill 1) (layers "*.Cu")))',
            "unresolved_plated_hole",
        ),
        (
            '(footprint "T" (at 10 Y) (property "Reference" "B") (pad "1" thru_hole roundrect (at 0 0) (size 1.5 1.5) (drill .6) (roundrect_rratio 0) (chamfer top_left) (layers "*.Cu") (net 3)))',
            "unsupported_chamfer",
        ),
        (
            '(gr_line (start 9 Y) (end 11 Y) (stroke (width .2) (type solid)) (layer "F.Cu"))',
            "copper_graphic",
        ),
        (
            '(footprint "A" (at 10 Y 90) (property "Reference" "G") (fp_circle (center 0 0) (end .1 0) (stroke (width .15)) (layer "F.Cu")))',
            "copper_graphic",
        ),
        (
            '(footprint "T" (at 10 Y) (property "Reference" "T") (pad "1" smd custom (at 0 0) (size .1 .1) (layers "F.Cu") (net 3) (options (anchor circle)) (primitives (gr_circle (center 1 0) (end 1.2 0) (width 0) (fill yes)))))',
            "disconnected_custom_pad",
        ),
        (
            '(zone (layer "F.Cu") (net 3) (polygon (pts (xy 9 Y) (xy 11 10) (xy 9 10) (xy 11 Y))))',
            "ambiguous_zone",
        ),
    ],
)
def test_bounded_foreign_obstacle_near_and_far(tmp_path, item, reason):
    far = pcb(LINE + PADS + item.replace(" Y", " 8"))
    near = pcb(LINE + PADS + item.replace(" Y", " 5"))
    ok = evaluate(tmp_path, far, rail=dc())
    assert ok["status"] == "ok"
    assert ok["discovery"]["geometry"]["bounded_obstacles"][0]["reason"] == reason
    bad = evaluate(tmp_path, near, rail=dc())["analyses"]["rail"]
    assert bad["result"] is None and bad["reasons"] == [reason]
    assert bad["markers"][0]["layer"] == "F.Cu"


def test_unknown_glyph_blocks_only_its_layer_and_escapes_identifier(tmp_path):
    txt = '(gr_text "unknown" (at 20 15) (layer "B.Cu" knockout) (uuid "<b>unsafe</b>"))'
    r = evaluate(tmp_path, pcb(PADS + LINE + PLANE + txt), rail=dc(), trace=channel("si"))
    assert r["status"] == "ok"
    assert "&lt;b&gt;unsafe&lt;/b&gt;" in render_html(r)
    inv = r["discovery"]["geometry"]["bounded_obstacles"]
    assert inv[0]["bounds_mm"] == [0, 0, 24, 20]
    r = evaluate(
        tmp_path,
        pcb(PADS + LINE + PLANE + txt.replace("B.Cu", "In1.Cu")),
        rail=dc(),
        trace=channel("si"),
    )
    assert r["analyses"]["rail"]["status"] == "ok"
    assert r["analyses"]["trace"]["reasons"] == ["unresolved_graphic_layer"]


def test_local_net_tie_members_are_not_silently_joined(tmp_path):
    tie = """(footprint "short" (at 14 11) (property "Reference" "P")
       (net_tie_pad_groups "1,2")
       (pad "1" smd rect (at 0 0) (size 1 1) (layers "B.Cu") (net 2) (uuid "tie1"))
       (pad "2" smd rect (at 1 0) (size 1 1) (layers "B.Cu") (net 3) (uuid "tie2")))"""
    original = PADS.replace("(at 3 5)", '(at 3 5) (uuid "source")').replace(
        "(at 21 5)", '(at 21 5) (uuid "load")'
    )
    raw = pcb(original + LINE + tie)
    r = evaluate(tmp_path, raw, good=dc("P.1#source", "P.2#load"), bad=dc("P.1#tie1", "P.2#tie2"))
    assert r["discovery"]["geometry"]["net_ties"] == [
        {"reference": "P", "members": ["P.1#tie1", "P.2#tie2"], "nets": ["GND", "OTHER"]}
    ]
    assert r["analyses"]["good"]["status"] == "ok"
    assert r["analyses"]["bad"]["reasons"] == ["unsupported_net_tie"]


def test_curved_zone_rule_and_absolute_footprint_keepout(tmp_path):
    zone = """(zone (layer "F.Cu") (keepout (tracks not_allowed))
    (polygon (pts (arc (start 9 6) (mid 10 5) (end 11 6)) (xy 11 7) (xy 9 7))))"""
    fp = f'(footprint "keep" (at 15 12 90) (property "Reference" "K") {zone})'
    r = evaluate(tmp_path, pcb(PADS + LINE + fp), rail=dc())
    assert r["analyses"]["rail"]["reasons"] == ["keepout_conflict"]
    assert r["discovery"]["geometry"]["keepouts"] == 1


def test_fills_outside_design_and_intersected_hole_are_not_planes(tmp_path):
    wrong = PLANE.replace("(xy 23 1)", "(xy 22 1)", 1)
    hole = '(footprint "F" (at 1 8) (property "Reference" "Y") (pad "" np_thru_hole circle (at 0 0) (size .6 .6) (drill .6) (layers "*.Cu")))'
    for zone, reason in [(wrong, "unresolved_copper"), (PLANE + hole, "mechanical_hole_boundary")]:
        result = evaluate(tmp_path, pcb(PADS + LINE + zone), rail=dc(), trace=channel("si"))
        assert result["analyses"]["rail"]["status"] == "ok"
        assert result["analyses"]["trace"]["reasons"] == [reason]
        assert result["discovery"]["geometry"]["saved_fills"] == 0


def test_snapshot_does_not_reparse_an_invalid_outline(tmp_path, monkeypatch):
    import pcbphys.board.kicad_layout as layout

    old = layout.KiLayout
    visited = []

    def spy(root):
        visited.append(1)
        return old(root)

    monkeypatch.setattr(layout, "KiLayout", spy)
    result = evaluate(tmp_path, pcb(LINE + PADS, edges=""), a=dc(), b=dc(), c=channel("route"))
    assert visited == [1]
    assert result["discovery"]["geometry"]["reason"] == "missing_outline"
    assert all(x["reasons"] == ["missing_outline"] for x in result["analyses"].values())
    again = evaluate(tmp_path, pcb(), a=dc())
    assert visited == [1, 1] and again["status"] == "ok"


def test_same_net_arc_near_tangency_is_not_positive_connectivity_evidence(tmp_path):
    bend = '(arc (start 9 6.29995) (mid 10 5.29995) (end 11 6.29995) (layer "F.Cu") (width .2) (net 1) (uuid "turn"))'
    result = evaluate(tmp_path, pcb(PADS + LINE + bend), rail=dc())
    assert result["analyses"]["rail"]["reasons"] == ["uncertain_arc_contact"]
    err = result["discovery"]["geometry"]["net_exclusions"]["SIG"][0]
    assert err["object_id"] == "turn" and err["layer"] == "F.Cu"
    assert "uncertain_arc_contact" in render_html(result)


def test_mixed_trace_uses_full_length_and_only_real_straight_windows(tmp_path):
    head = LINE.replace("(end 21 5)", "(end 14 5)")
    bend = '(arc (start 14 5) (mid 17.5 8.5) (end 21 5) (width .4) (layer "F.Cu") (net 1) (uuid "turn"))'
    result = evaluate(tmp_path, pcb(head + bend + PADS + PLANE), route=channel("route"))
    row = result["analyses"]["route"]
    assert row["status"] == "partial" and "curved_trace" in row["reasons"]
    graph = row["result"]["topology"]
    assert graph["line_count"] == graph["arc_count"] == graph["component_count"] == 1
    assert graph["centreline_component_count"] == 1
    assert graph["arc_length_mm"] == pytest.approx(3.5 * math.pi)
    summary = row["result"]["summary"]
    assert summary["trace_length_mm"] == pytest.approx(11 + 3.5 * math.pi)
    assert summary["uncovered_mm"] >= graph["arc_length_mm"]
    assert 0 < summary["coverage_fraction"] < 11 / summary["trace_length_mm"]
    assert summary["projected_reference_fraction"] is None
    assert "turn" in render_html(result)
    jsonschema.validate(result, board.schema_for("result"))


def test_inspect_returns_selectable_pad_ids_and_reports_missing_stackup(tmp_path):
    raw = pcb(PADS + LINE + EXTRA + PLANE)
    report = evaluate(tmp_path, raw)
    data = report["discovery"]["geometry"]
    assert [p["pad_id"] for p in data["terminals_by_net"]["SIG"]] == ["P.1", "P.2"]
    assert len(data["terminals_by_net"]["GND"]) == 1
    assert "" not in data["terminals_by_net"]
    assert len(data["stackup"]["layers"]) == 6 and report["verdict"] == "not_evaluated"
    assert "P.1" in render_html(report)
    missing = evaluate(tmp_path, raw.replace(b"(stackup", b"(absent_stackup"))
    assert missing["discovery"]["geometry"]["stackup"]["reason"] == "missing_stackup"
    assert "叠层不可用" in render_html(missing)
    blocked = evaluate(tmp_path, pcb(edges=""))
    assert blocked["status"] == "partial" and blocked["verdict"] == "not_evaluated"
    regular = evaluate(tmp_path, raw, rail=dc())
    assert "terminals_by_net" not in regular["discovery"]["geometry"]


def test_callers_cannot_mutate_cached_ki_inventory(tmp_path):
    p = tmp_path / "shared.kicad_pcb"
    p.write_bytes(pcb(PADS + LINE + PLANE + EXTRA))
    spec = {
        "format": "pcbphys.board/1",
        "project": p.name,
        "name": "repeated",
        "source": "synthetic",
        "analyses": {"link": channel("route")},
    }
    session = board.RouteSession()
    a = session.solve(spec, base_dir=tmp_path)
    a["discovery"]["geometry"]["physical_pads"]["A.MP"][0]["at_mm"][0] = 0
    b = session.solve(spec, base_dir=tmp_path)
    assert b["discovery"]["geometry"]["physical_pads"]["A.MP"][0]["at_mm"][0] == 12
    assert b["result_sha256"] == a["result_sha256"]


def test_six_layer_import_parity_against_standalone_reader():
    """Removing an unexcited plane may change the mesh but never the active copper."""
    from pcbphys.board.dc import dc_run
    from pcbphys.evaluate import solve as solve_dc
    from pcbphys.geometry import prepare
    from pcbphys.schema import Job

    folder = ROOT / "examples/board"
    # The published regression uses four levels. Reproduce the smaller
    # two- and three-level comparisons at matched depth in both importers.
    task = board.load_task(folder / "magnetic-six.json").model_dump()
    task["analyses"]["trace"]["settings"]["levels"] = 2
    job = board.BoardTask.model_validate(task)
    req = job.analyses["trace"].dc_request()
    standalone = Job(
        format="pcbphys.dc/1",
        name="trace",
        layers="from_board",
        kicad={"path": job.project, "plating_um": req.plating_um, "via_model": req.via_model},
        contacts=[{"id": t.id, "pad": t.pad_id, "mode": t.mode} for t in req.contacts],
        ports=req.ports,
        cases=req.cases,
        settings=req.settings,
    )
    full = prepare(standalone, folder)
    active = full.job.model_copy(
        update={
            "copper": [x for x in full.job.copper if x.net == "SIG"],
            "vias": [x for x in full.job.vias if x.net == "SIG"],
        }
    )
    saved = board._read(job, folder / job.project)[0]
    run, mapping = dc_run(job, req, saved, folder, "trace", magnetic=True)
    selected = run.board.job
    assert set(mapping["copper_ids_by_net"]) == {"SIG"}
    assert selected.layers == full.job.layers and selected.contacts == full.job.contacts
    assert len(full.job.vias) == 2 and len(active.vias) == len(selected.vias) == 1
    assert active.vias[0].model_dump(exclude={"id"}) == selected.vias[0].model_dump(exclude={"id"})
    for lid, sheet in full.sheets.items():
        metal = run.board.sheets[lid].copper
        assert set(metal) == {"SIG"} and sheet.copper["SIG"].equals(metal["SIG"])
    np.testing.assert_allclose(solve_dc(active).report["z_ohm"], run.report["z_ohm"], rtol=1e-11)
    original = board.solve(job, base_dir=folder)["analyses"]["trace"]["result"]
    refined = job.model_dump()
    refined["analyses"]["trace"]["settings"].update(levels=3, max_nodes=800000)
    fine = board.solve(refined, base_dir=folder)["analyses"]["trace"]["result"]
    assert fine["quality"]["passed"] and len(fine["dc_quality"]["levels"]) == 3
    # Dormant-plane, three-level reference reproduced with the standalone
    # all-net import. Compare the new geometry at matching discretisation depth.
    assert abs(fine["partial_nh"][0][0] - 32.46899745557) < 0.001
    assert abs(fine["partial_nh"][0][0] - original["partial_nh"][0][0]) < 0.003


@pytest.mark.parametrize(
    "record",
    [
        '(via (at 9 Y) (size .6) (drill .3) (layers "F.Cu" "B.Cu") (net 3) (remove_unused_layers yes) (keep_end_layers yes) (zone_layer_connections "In2.Cu"))',
        '(footprint "conn" (at 9 Y) (property "Reference" "K") (pad "1" thru_hole oval (at 0 0) (size 1 .6) (drill .3) (layers "*.Cu") (net 3) (remove_unused_layers yes)))',
    ],
)
def test_unused_layer_removal_never_invents_lands_or_bypasses_clearance(tmp_path, record):
    far = record.replace(" Y", " 13")
    ok = evaluate(tmp_path, pcb(PADS + LINE + PLANE + far), dc=dc(), link=channel("si"))
    inv = ok["discovery"]["geometry"]
    barrier = inv["bounded_obstacles"][0]
    assert barrier["reason"] == "pruned_lands" and len(barrier["layers"]) == 6
    assert inv["plated_holes"] == 0 and ok["status"] == "ok"
    for change in (record.replace(" Y", " 5"), far.replace("(net 3)", "(net 1)")):
        result = evaluate(tmp_path, pcb(PADS + LINE + PLANE + change), dc=dc(), link=channel("si"))
        assert all(
            a["reasons"] == ["pruned_lands"] and a["result"] is None for a in result["analyses"].values()
        )
    unknown = far.replace("(remove_unused_layers yes)", "(remove_unused_layers yes) (backdrill 1)")
    rejected = evaluate(tmp_path, pcb(PADS + LINE + unknown), dc=dc())
    assert rejected["status"] == "abstain"
    assert "backdrill" in rejected["discovery"]["geometry"]["unavailable"]


def test_profile_displays_exact_endpoint_gap_without_assuming_closure(tmp_path):
    edges = """(gr_line (start 0 0) (end 24 0) (layer "Edge.Cuts"))
        (gr_line (start 24 0) (end 24 20) (layer "Edge.Cuts"))
        (gr_line (start 24 20) (end 0 20) (layer "Edge.Cuts"))
        (gr_line (start 0 20) (end .000904 .000006) (layer "Edge.Cuts"))"""
    report = evaluate(tmp_path, pcb(PADS + LINE, edges), dc=dc())
    mark = report["discovery"]["geometry"]["marker"]
    assert mark["layer"] == "Edge.Cuts" and mark["candidates_in_tolerance"] == 0
    assert mark["at_mm"] == [0, 0] and mark["nearest_endpoint_mm"] == [0.000904, 0.000006]
    assert mark["gap_mm"] == pytest.approx(math.hypot(0.000904, 0.000006))
    assert mark["gap_mm"] > mark["join_limit_mm"]
    assert report["analyses"]["dc"]["reasons"] == ["invalid_outline"]
    assert "0.90402 µm" in render_html(report)
