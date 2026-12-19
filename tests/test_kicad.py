"""Offline tests for the KiCad board reader, including failure rather than guessed copper."""

import json
from math import cos, pi, radians, sin
from pathlib import Path

import pytest
from shapely import Point, Polygon, union_all

from pcbphys.geometry import prepare
from pcbphys.kicad import read_kicad
from pcbphys.schema import load_job

FIXTURE = Path(__file__).parents[1] / "examples" / "kicad" / "dc_via.kicad_pcb"
LAYERS = ["F.Cu", "B.Cu"]
TABLE = '(layers (0 "F.Cu" signal) (31 "B.Cu" signal))'
SEGMENT = '(segment (start 1 2) (end 4 6) (width 1) (layer "F.Cu") (net 1))'
VIA = '(via (at 4 6) (size 1.2) (drill 0.5) (layers "F.Cu" "B.Cu") (net 1))'
ZONE = '(zone (net 1) (net_name "BUS") (layer "F.Cu") (fill yes) {body})'
FILL = '(filled_polygon (layer "F.Cu") (pts (xy 0 0) (xy 10 0) (xy 10 10) (xy 0 10)))'


def _read(tmp_path, objects, *, table=TABLE, nets='(net 0 "") (net 1 "BUS")', plating=25, layers=LAYERS):
    path = tmp_path / "test.kicad_pcb"
    path.write_text(f"(kicad_pcb (version 20240108) {table} {nets} {objects})", encoding="utf-8")
    return read_kicad(path, layers=layers, plating_um=plating)


def _polygon(entry):
    return Polygon(entry["outline_mm"], entry["holes_mm"])


def _footprint(pad, side="F.Cu"):
    return f'''(footprint "Test:Pad" (layer "{side}") (at 10 20 90)
        (property "Reference" "J7") {pad})'''


def test_dc_fixture_has_continuous_copper_and_uncut_via_lands():
    before = FIXTURE.read_bytes()
    data = read_kicad(FIXTURE, layers=LAYERS, plating_um=20)
    assert FIXTURE.read_bytes() == before
    json.dumps(data, allow_nan=False)
    assert data["warnings"] == []
    assert set(data["pads"]) == {"J1.1", "J2.1"}
    assert len(data["copper"]) == 6
    assert data["vias"] == [
        {
            "id": "V1",
            "at_mm": [20, 10],
            "net": "VBUS",
            "drill_mm": 0.5,
            "plating_um": 20,
            "layers": LAYERS,
        }
    ]
    assert {row["net"] for row in data["copper"]} == {"VBUS"}
    for layer, ref, x in [("F.Cu", "J1.1", 10), ("B.Cu", "J2.1", 30)]:
        pad = data["pads"][ref]
        assert pad["layer"] == layer
        assert _polygon(pad).bounds == (x - 1, 9, x + 1, 11)
        lands = [_polygon(row) for row in data["copper"] if row["layer"] == layer]
        assert len(lands) == 3
        assert isinstance(union_all(lands), Polygon)
        annulus = min(lands, key=lambda land: land.area)
        assert annulus.contains(Point(20, 10))
        assert annulus.area == pytest.approx(pi * 0.6**2, rel=5e-4)


def test_job_resolves_relative_path_contacts_and_punches_once():
    job = load_job(FIXTURE.with_suffix(".json"))
    board = prepare(job, FIXTURE.parent)
    assert board.spans == {"V1": LAYERS}
    areas = []
    for layer, contact, probe in [("F.Cu", "input", "S+"), ("B.Cu", "output", "S-")]:
        sheet = board.sheets[layer]
        assert set(sheet.areas) == {contact}
        assert set(sheet.probes) == {probe}
        shape = sheet.copper["VBUS"]
        assert len(shape.interiors) == 1
        # Bore radius 0.25 mm plus plating 0.025 mm, cut at the *outer* wall.
        assert Polygon(shape.interiors[0]).bounds == pytest.approx((19.725, 9.725, 20.275, 10.275))
        areas.append(shape.area)
    assert areas[0] == pytest.approx(areas[1])


def test_segment_has_full_width_and_two_round_caps(tmp_path):
    data = _read(tmp_path, SEGMENT)
    shape = _polygon(data["copper"][0])
    assert shape.area == pytest.approx(5 + pi * 0.5**2, abs=0.0004)
    assert shape.contains(Point(0.706, 1.608))  # 0.49 mm before the start
    assert not shape.contains(Point(0.694, 1.592))
    assert any("Edge.Cuts" in warning for warning in data["warnings"])


@pytest.mark.parametrize("side", LAYERS)
@pytest.mark.parametrize(
    ("shape", "size", "extra", "area"),
    [
        ("rect", "4 2", "", 8),
        ("circle", "2 2", "", pi),
        ("oval", "4 2", "", 4 + pi),
        ("roundrect", "4 2", "(roundrect_rratio 0.25)", 8 - (4 - pi) * 0.5**2),
        ("roundrect", "4 2", "(roundrect_rratio 0.5)", 4 + pi),
    ],
)
def test_board_pad_centers_and_absolute_orientation(tmp_path, side, shape, size, extra, area):
    pad = f'''(pad "3" smd {shape} (at 2 3 -30) (size {size}) {extra}
        (layers "{side}" "F.Mask") (net "电源/1"))'''
    data = _read(tmp_path, _footprint(pad, side), nets="")
    land = data["pads"]["J7.3"]
    assert land["net"] == "电源/1"
    assert land["layer"] == side
    geom = _polygon(land)
    assert (geom.centroid.x, geom.centroid.y) == pytest.approx((13, 18))
    assert geom.area == pytest.approx(area, rel=5e-4)
    if shape != "circle":
        a = radians(30)
        assert geom.contains(Point(13 + 1.8 * cos(a), 18 + 1.8 * sin(a)))
        assert not geom.contains(Point(13 + 1.8 * cos(a), 18 - 1.8 * sin(a)))


def test_number_like_quoted_net_is_a_name_not_a_code(tmp_path):
    data = _read(tmp_path, SEGMENT.replace("(net 1)", '(net "123")'), nets="")
    assert data["copper"][0]["net"] == "123"


def test_legacy_reference_and_round_plated_pad(tmp_path):
    fp = _footprint("""(pad "A" thru_hole circle (at 2 3 90) (size 2 2) (drill 0.9)
        (layers "*.Cu" "*.Mask") (remove_unused_layers no) (net 1 "BUS"))""")
    fp = fp.replace('(property "Reference" "J7")', '(fp_text reference "J7" (layer "F.SilkS"))')
    data = _read(tmp_path, fp)
    assert data["pads"] == {}
    assert data["vias"] == [
        {
            "id": "PTH:J7.A",
            "net": "BUS",
            "at_mm": [13, 18],
            "drill_mm": 0.9,
            "plating_um": 25,
            "layers": LAYERS,
        }
    ]
    assert [row["layer"] for row in data["copper"]] == LAYERS
    assert all(_polygon(row).contains(Point(13, 18)) for row in data["copper"])


def test_saved_zone_preserves_hole_and_ignores_outline(tmp_path):
    body = """(polygon (pts (xy -5 -5) (xy 15 -5) (xy 15 15) (xy -5 15)))
        (filled_areas_thickness no)
        (filled_polygon (layer "F.Cu") (pts
            (xy 0 0) (xy 10 0) (xy 10 10) (xy 0 10) (xy 0 5) (xy 3 5)
            (xy 3 7) (xy 7 7) (xy 7 3) (xy 3 3) (xy 3 5) (xy 0 5)))"""
    result = _read(tmp_path, ZONE.format(body=body))
    (entry,) = result["copper"]
    assert len(entry["holes_mm"]) == 1
    shape = _polygon(entry)
    assert shape.area == pytest.approx(84)
    assert not shape.contains(Point(5, 5))
    assert shape.contains(Point(2, 5))
    assert any("filled_polygon" in warning for warning in result["warnings"])


def test_multilayer_zone_requires_real_fills_on_each_layer(tmp_path):
    obj = ZONE.replace('(layer "F.Cu")', '(layers "F&B.Cu")')
    with pytest.raises(ValueError, match="filled_polygon"):
        _read(tmp_path, obj.format(body=FILL))
    result = _read(tmp_path, obj.format(body=FILL + FILL.replace("F.Cu", "B.Cu")))
    assert [row["layer"] for row in result["copper"]] == LAYERS


def test_edge_lines_can_be_unordered_but_must_contain_copper(tmp_path):
    lines = "".join(
        f'(gr_line (start {a}) (end {b}) (layer "Edge.Cuts"))'
        for a, b in [
            ("0 8", "8 8"),
            ("0 0", "8 0"),
            ("0 0", "0 8"),
            ("8 8", "8 0"),
        ]
    )
    assert _read(tmp_path, lines + SEGMENT)["warnings"] == []
    with pytest.raises(ValueError, match="Edge.Cuts"):
        _read(tmp_path, lines + SEGMENT.replace("1 2", "0 2"))


@pytest.mark.parametrize(
    "extra",
    [
        '(arc (start 0 0) (mid 1 1) (end 0 2) (width 1) (layer "F.Cu") (net 1))',
        '(gr_text "copper" (layer "F.Cu"))',
        _footprint('(fp_line (start 0 0) (end 2 2) (layer "B.Cu"))'),
        (
            '(gr_rect (start 0 0) (end 8 8) (layer "Edge.Cuts"))'
            '(gr_rect (start 2 2) (end 3 3) (layer "Edge.Cuts"))'
        ),
        '(gr_circle (center 0 0) (end 10 10) (layer "Edge.Cuts"))',
        '(gr_line (start 0 0) (end 3 1) (layer "Edge.Cuts"))',
        VIA.replace("(via", "(via micro"),
        VIA.replace("(via", "(via blind"),
        VIA.replace("(via", "(via (remove_unused_layers yes)"),
        VIA.replace("(via", "(via (padstack (mode custom))"),
        VIA.replace("B.Cu", "In1.Cu"),
        VIA.replace("0.5", "1.16"),
        SEGMENT.replace("(net 1)", "(net 0)"),
        SEGMENT.replace("(net 1)", "(net 2)"),
        SEGMENT.replace("(net 1)", '(net 1 "OTHER")'),
        SEGMENT.replace("(net 1)", "(net 1) (net 1)"),
        SEGMENT.replace("width 1", "width -1"),
        SEGMENT.replace("width 1", "width nan"),
        SEGMENT.replace("1 2", "4 6"),
        ZONE.format(body=""),
        ZONE.format(body=FILL).replace("fill yes", "fill no"),
        ZONE.format(body=FILL).replace("BUS", "OTHER"),
        ZONE.format(body=FILL).replace("xy 10 0", "xy 10 11"),
        ZONE.format(body=FILL.replace("F.Cu", "B.Cu")),
        ZONE.format(body="(filled_areas_thickness yes)" + FILL),
    ],
)
def test_unsafe_features_are_errors_even_when_other_copper_is_valid(tmp_path, extra):
    with pytest.raises(ValueError):
        _read(tmp_path, SEGMENT + extra)


@pytest.mark.parametrize(
    "bad_pad",
    [
        "smd custom (primitives (gr_poly))",
        "smd oval (drill 1)",
        "smd roundrect (roundrect_rratio 0.6)",
        "smd roundrect (chamfer top_left) (roundrect_rratio 0.1)",
        "np_thru_hole circle (drill 1)",
        "thru_hole circle (drill 1 (offset 0.1 0))",
        "thru_hole rect (drill 1)",
    ],
)
def test_unsupported_pad_shapes_or_holes_fail(tmp_path, bad_pad):
    mask = '"*.Cu"' if "thru_hole" in bad_pad else '"F.Cu"'
    pad = f'(pad "1" {bad_pad} (at 0 0) (size 2 2) (layers {mask}) (net 1))'
    with pytest.raises(ValueError):
        _read(tmp_path, _footprint(pad))


def test_duplicate_pad_selector_fails(tmp_path):
    pad = '(pad "1" smd rect (at 0 0) (size 2 2) (layers "F.Cu") (net 1))'
    with pytest.raises(ValueError, match="Duplicate"):
        _read(tmp_path, _footprint(pad + pad))


@pytest.mark.parametrize(
    "config",
    [
        {"table": TABLE.replace('(31 "B.Cu"', '(1 "In1.Cu" signal) (31 "B.Cu"')},
        {"layers": ["B.Cu", "F.Cu"]},
        {"layers": ["F.Cu", "In1.Cu", "B.Cu"]},
        {"nets": '(net 1 "BUS") (net 1 "OTHER")'},
        {"nets": '(net 1 "BUS") (net 2 "BUS")'},
        {"plating": 0},
        {"plating": float("inf")},
    ],
)
def test_reject_stack_or_net_ambiguity_and_invalid_plating(tmp_path, config):
    with pytest.raises(ValueError):
        _read(tmp_path, SEGMENT, **config)


@pytest.mark.parametrize("text", ["", "(foo)", "(kicad_pcb", "(kicad_pcb) ()", '(kicad_pcb "oops)'])
def test_bad_file_reports_value_error(tmp_path, text):
    path = tmp_path / "broken.kicad_pcb"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError):
        read_kicad(path, layers=LAYERS, plating_um=20)
