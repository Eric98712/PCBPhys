"""Saved EasyEDA assemblies: explicit pads, plated faces and local channel limits."""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path

import jsonschema
import pytest
import shapely as sh

from pcbphys import board
from pcbphys.board.report import render_html
from pcbphys.jlceda import read_board
from pcbphys.jlceda.geometry import Exclusion, solid_fill
from pcbphys.jlceda.reader import _parts, records

EX = Path(__file__).resolve().parents[1] / "examples" / "board" / "assembly"
SOURCE = EX / "Placed.epcb2"
C1 = "cb07000000000001"
C2 = "cb07000000000002"
LIB = "cc07000000000001"
REF = "face070000000002"
LINE = "face070000000012"


def task(*select):
    data = json.loads((EX / "placed.json").read_bytes())
    if select:
        data["analyses"] = {k: data["analyses"][k] for k in select}
    return data


def copy_board(tmp_path, edit):
    """Edit a test copy only. Local pad IDs repeat across documents."""
    rows = []
    doc = None
    for raw in SOURCE.read_text(encoding="utf-8").splitlines():
        head, value = _parts(raw)
        if head["type"] == "DOCHEAD":
            doc = value["uuid"]
        edit(doc, head, value, rows)
        rows.append((head, value))
    dest = tmp_path / SOURCE.name
    dest.write_text(
        "".join(json.dumps(h) + "||" + (json.dumps(d) if d else "") + "|\n" for h, d in rows),
        encoding="utf-8",
    )
    return dest


def test_physical_pad_ids_cutout_and_rotated_local_coordinates():
    pcb = read_board(SOURCE)
    assert pcb.layout is pcb.layout
    assert pcb.placement is pcb.placement
    assert len(records(SOURCE.read_bytes())[1]["PAD"]) == 1
    inventory = pcb.summary()
    assert LINE in {r["id"] for r in inventory["trace_segments"]}
    placement = inventory["placement"]
    assert placement["ambiguous_pad_ids"] == {"J1.2": ["J1.2#e2", "J1.2#e3"]}
    assert placement["pads"]["J1.2#e2"]["net"] == ""
    assert placement["pads"]["J1.1"]["at_mm"] == pytest.approx([11.43, 7.62])
    assert placement["pads"]["J2.1"]["has_hole"]
    assert pcb.layout.pads["J1.1"].geom.bounds == pytest.approx([10.16, 7.112, 12.7, 8.128])
    plane = next(x for x in pcb.layout.layers[15] if x.uid == REF)
    assert len(plane.geom.interiors) == 1
    assert not plane.geom.covers(sh.Point(31.75, 7.62))
    assert plane.geom.area == pytest.approx((2500 * 1700 - 100 * 100) * 0.0254**2)
    assert pcb.layout.holes["J2.1"].drill_mm == pytest.approx(0.3048)


def test_assembly_native_reference_and_local_extent(native_core):
    data = task()
    jsonschema.validate(data, board.schema_for("request"))
    python = board.solve(data, base_dir=EX)
    with native_core.activate():
        cpp = board.solve(data, base_dir=EX)
    for r in python, cpp:
        assert r["status"] == "ok"
        assert r["board"]["layer_order"] == [1, 15, 16, 2]
        assert r["discovery"]["skipped_records"]["unassigned"] == 2
        rail = r["analyses"]["rail"]
        assert rail["mapping"]["plated_hole_ids"] == ["J2.1"]
        src = rail["mapping"]["terminals"]["source"]
        assert (src["designator"], src["pin"], src["component_id"], src["pad_object_id"]) == (
            "J1",
            "1",
            C1,
            "e1",
        )
        assert len(rail["result"]["links"]) == 3
        assert [x["a_per_a"][0] for x in rail["result"]["links"]] == pytest.approx([1] * 3, abs=1e-8)
        si = r["analyses"]["section"]
        assert si["mapping"]["scope"] == "local_straight_window"
        assert si["mapping"]["line_ids"] == [LINE]
        assert si["result"]["sections"][0]["length_mm"] == pytest.approx(20.32 - 3)
        assert si["result"]["geometry"]["slices"][0][0]["start_mm"] == pytest.approx([25.63, 24.13])
        assert "仅计算选定" in render_html(r)
        jsonschema.validate(r, board.schema_for("result"))
    a, b = [r["analyses"]["rail"]["result"]["z_ohm"][0][0] for r in (python, cpp)]
    assert a == pytest.approx(b, rel=1e-7)


@pytest.mark.parametrize("nlayer", [4, 6])
def test_pth_face_to_face_matches_analytical_resistance(tmp_path, nlayer):
    def expand(doc, h, v, rows):
        if nlayer == 4 or h.get("id") != '["LAYER_PHYS",2]':
            return
        v["zIndex"] += 4
        for i, lid in enumerate([17, 364, 18, 365]):
            copper = lid < 20
            for kind, obj in [
                ("LAYER", {"layerId": lid, "use": True}),
                (
                    "LAYER_PHYS",
                    {
                        "zIndex": 1006 + i,
                        "thickness": 0.35 if copper else 1.5,
                        "permittivity": None if copper else 4.1,
                    },
                ),
            ]:
                rows.append(
                    ({"type": kind, "id": json.dumps([kind, lid]), "ticket": 80 + len(rows)}, obj)
                )

    copy_board(tmp_path, expand)
    data = task("rail")
    rail = data["analyses"]["rail"]
    rail.update(
        contacts=[{"id": "source", "pad_id": "J2.1"}, {"id": "load", "pad_id": "J2.1", "layer": 2}]
    )
    rail["settings"].update(adaptive_passes=0)
    row = board.solve(data, base_dir=tmp_path)["analyses"]["rail"]
    assert row["status"] == "ok", row["detail"]
    assert row["mapping"]["terminals"]["load"]["layer"] == "2"
    r = 1.724e-8 * (nlayer - 1) * 0.185e-3 / (math.pi * 25e-6 * (12 * 25.4e-6 + 25e-6))
    assert len(row["result"]["links"]) == nlayer - 1
    assert row["result"]["z_ohm"][0][0] == pytest.approx(r, rel=1e-8)


@pytest.mark.parametrize(
    ("changes", "reason"),
    [
        ({"pad_id": "J1.2"}, "ambiguous_pad"),
        ({"pad_id": "J1.2#e3"}, "missing_pad"),
        ({"pad_id": "J1.1", "layer": 2}, "wrong_pad_layer"),
        ({"pad_id": "J1.1", "radius_mm": 2.0}, "contact_outside_pad"),
        ({"pad_id": "J2.1", "radius_mm": 0.10}, "contact_outside_pad"),
    ],
)
def test_no_implicit_choice_of_terminal(changes, reason):
    j = task("rail")
    j["analyses"]["rail"]["contacts"][0].update(changes)
    r = board.solve(j, base_dir=EX)["analyses"]["rail"]
    assert r["reasons"] == [reason]
    assert r["markers"][0]["object_id"] == changes["pad_id"]


@pytest.mark.parametrize(
    ("target", "change", "reason"),
    [
        (C1, {"layerId": 2}, "unsupported_placement"),
        (C1, {"angle": 45}, "unsupported_placement"),
        (C1, {"pinSwap": True}, "unsupported_placement"),
        (C1, {"mirror": True}, "unsupported_placement"),
        (C1 + "e99", {"value": "missing"}, "missing_footprint"),
        (C1 + "e98", {"value": "J2"}, "ambiguous_component"),
        (C1 + "e98", {"layerId": 15}, "unsupported_object"),
        ("e1", {"padOffsetY": 1}, "unsupported_pad"),
        (
            "e1",
            {"hole": {"holeType": "ROUND", "width": 12, "height": 12, "offsetX": 1}},
            "unsupported_pad",
        ),
        ("e1", {"plated": False}, "unsupported_pad"),
        ("e1", {"unusedInnerLayers": [15]}, "unsupported_pad"),
        ("ACTIVE_LAYER", {"clearance": 1}, "unsupported_object"),
        ('["PRIMITIVE","ALL"]', {"subtract": True}, "unsupported_object"),
        (REF, {"isNegative": True}, "unresolved_copper"),
    ],
)
def test_reject_unresolved_physical_records(tmp_path, target, change, reason):
    def alter(doc, h, v, rows):
        if h.get("id") == target and doc != LIB:
            v.update(change)

    path = copy_board(tmp_path, alter)
    before = path.read_bytes()
    r = board.solve(task("rail"), base_dir=tmp_path)["analyses"]["rail"]
    assert r["reasons"] == [reason] and r["result"] is None
    assert path.read_bytes() == before


def test_unmatched_pad_net_and_embedded_copper_are_not_dropped(tmp_path):
    def orphan(doc, h, v, rows):
        if h["type"] == "PAD_NET" and C1 in h["id"]:
            h["id"] = json.dumps(["PAD_NET", C1, "1", "e404"])

    path = copy_board(tmp_path, orphan)
    assert read_board(path).summary()["placement"]["status"] == "unresolved"
    r = board.solve(task("rail"), base_dir=tmp_path)
    assert r["discovery"]["skipped_records"]["unresolved_placement"] == 1
    assert r["analyses"]["rail"]["reasons"] == ["unmatched_pad_net"]

    def extra(doc, h, v, rows):
        if doc == LIB and h.get("id") == "e1":
            rows.append(({"type": "LINE", "id": "e0", "ticket": 100}, {"layerId": 1}))

    copy_board(tmp_path, extra)
    row = board.solve(task("rail"), base_dir=tmp_path)["analyses"]["rail"]
    assert row["reasons"] == ["unsupported_footprint_geometry"]


def test_library_tombstone_is_document_local(tmp_path):
    def remove(doc, h, v, rows):
        if doc == LIB and h.get("id") == "e1":
            rows.append(({**h, "ticket": 150}, None))

    path = copy_board(tmp_path, remove)
    pcb = read_board(path)
    assert "e1" not in pcb.footprints[LIB]["PAD"]
    assert len(pcb.atoms["PAD"]) == 1
    assert len(pcb.footprints["cc07000000000002"]["PAD"]) == 1
    assert pcb.deleted == 0
    with pytest.raises(Exclusion, match="No embedded pad"):
        _ = pcb.layout


@pytest.mark.parametrize(("mode", "uid"), [("NC", "J1.2#e2"), ("foreign", REF)])
def test_short_screen_includes_unselected_and_unconnected_pads(tmp_path, mode, uid):
    def alter(doc, h, v, rows):
        if mode == "NC" and doc == LIB and h.get("id") == "e2":
            v.update(centerX=50, centerY=-150)
        elif mode == "foreign" and h.get("id") == REF:
            v["path"].pop()

    copy_board(tmp_path, alter)
    r = board.solve(task("rail"), base_dir=tmp_path)["analyses"]["rail"]
    assert r["reasons"] == ["copper_short"]
    assert r["markers"][0]["object_id"] == uid
    assert r["markers"][0]["at_mm"]


@pytest.mark.parametrize(
    "hole",
    [
        [0, 0, "L", 0, 10, 10, 10, 10, 0, 0, 0],
        [2, 2, "L", 2, 6, 6, 6, 6, 2, 2, 2],  # same winding
        [2, 2, "L", 6, 2, 6, 6, 2, 6],  # implicitly closed
        [0, 2, "L", 6, 2, 6, 6, 0, 6, 0, 2],  # touches exterior
        ["R", 2, 6, 4, 4, 0, 0],
    ],
)
def test_ambiguous_cutout_never_becomes_solid(hole):
    shell = [0, 0, "L", 0, 10, 10, 10, 10, 0, 0, 0]
    with pytest.raises(Exclusion, match="Ambiguous"):
        solid_fill("g", {"layerId": 15, "fillStyle": "SOLID", "width": 0, "path": [shell, hole]})


def test_local_line_is_opt_in_and_does_not_mask_exclusions(tmp_path):
    j = task("section")
    req = j["analyses"]["section"]
    j["analyses"]["whole"] = {k: v for k, v in req.items() if k not in ("port_inset_mm", "line_ids")}
    j["analyses"]["end"] = dict(req, port_inset_mm=0)
    j["analyses"]["empty"] = dict(req, port_inset_mm=11)
    j["analyses"]["wrong"] = dict(req, line_ids=["face070000000033"])
    r = board.solve(j, base_dir=EX)
    assert r["status"] == "partial"
    assert r["analyses"]["section"]["status"] == "ok"
    for key, reason in [
        ("whole", "bend_or_branch"),
        ("end", "nearby_copper"),
        ("empty", "invalid_inset"),
        ("wrong", "missing_line"),
    ]:
        row = r["analyses"][key]
        assert row["reasons"] == [reason] and row["markers"][0]["object_id"]
        assert row["result"] is None
    with pytest.raises(ValueError, match="unaccepted"):
        board.write_touchstone(r, tmp_path / "bad.s2p", analysis="whole")


def test_local_eye_reverses_only_the_selected_line():
    j = task("section")
    r = j["analyses"]["section"]
    r.pop("sweep")
    r.update(kind="eye", edge={"rise_ps": 110, "incident_v": 1}, bitrate_bps=5e9, reverse=True)
    result = board.solve(j, base_dir=EX)["analyses"]["section"]
    assert result["status"] == "ok", result["detail"]
    assert result["mapping"]["scope"] == "local_straight_window"
    geom = result["result"]["geometry"]
    assert geom["slices"][0][0]["start_mm"] == pytest.approx([42.95, 24.13])
    assert "Local straight" in geom["warnings"][-1]


@pytest.mark.parametrize(
    ("insert", "expected"),
    [("slot", "reference_gap"), ("metal", "nearby_copper"), ("pth", "nearby_copper")],
)
def test_sense_window_cannot_ignore_local_metal_or_voids(tmp_path, insert, expected):
    def edit(doc, h, v, rows):
        if insert == "slot" and h.get("id") == REF:
            v["path"].append([1200, 940, "L", 1300, 940, 1300, 960, 1200, 960, 1200, 940])
        if insert == "metal" and doc == LIB and h.get("id") == "e2":
            v.update(centerX=700, centerY=-850)
        if insert == "pth" and h.get("id") == C2:
            v["y"] = 950

    copy_board(tmp_path, edit)
    entry = board.solve(task("section"), base_dir=tmp_path)["analyses"]["section"]
    assert entry["reasons"] == [expected]
    assert entry["markers"][0]["at_mm"]
    assert entry["markers"][0]["layer"] == (15 if insert == "slot" else 1)


def test_options_are_strict_and_source_specific():
    j = task()
    for layer in [True, 1.0, 15]:
        test = copy.deepcopy(j)
        test["analyses"]["rail"]["contacts"][0]["layer"] = layer
        with pytest.raises(ValueError):
            board.BoardTask.model_validate(test)
    j["analyses"]["section"].pop("line_ids")
    with pytest.raises(ValueError, match="inset"):
        board.BoardTask.model_validate(j)
    j = task("rail")
    j.pop("thickness_unit")
    j["project"] = "other.kicad_pcb"
    j["analyses"]["rail"].pop("hole_diameter")
    j["analyses"]["rail"]["contacts"][0]["radius_mm"] = 0.2
    with pytest.raises(ValueError, match="only to EasyEDA"):
        board.BoardTask.model_validate(j)


def test_automatic_window_uses_only_clear_span_and_reports_source(tmp_path):
    # Use a short piece of nearby copper to exclude one end of a long line.
    def foreign(doc, h, v, rows):
        if h.get("id") == LINE:
            rows.append(
                (
                    {"type": "LINE", "id": "blocker", "ticket": 60},
                    dict(v, startX=960, endX=1060, startY=953, endY=953, netName="GND"),
                )
            )

    path = copy_board(tmp_path, foreign)
    original = path.read_bytes()
    j = task("section")
    req = j["analyses"]["section"]
    req.pop("line_ids")
    req.pop("port_inset_mm")
    req["auto_window"] = True
    j["analyses"]["rev"] = dict(req, reverse=True)
    j["analyses"]["long"] = dict(req, min_window_mm=80)
    report = board.solve(j, base_dir=tmp_path)
    assert report["status"] == "partial"
    straight = report["analyses"]["section"]
    mapping = straight["mapping"]
    assert straight["status"] == "ok", straight
    assert mapping["scope"] == "local_straight_window" and mapping["selection"] == "longest_clear"
    assert mapping["line_ids"] == [LINE]
    assert mapping["min_window_mm"] == req["clearance_mm"]
    assert mapping["analyzed_length_mm"] == pytest.approx(straight["result"]["sections"][0]["length_mm"])
    assert mapping["source_line_length_mm"] == pytest.approx(20.32)
    assert mapping["trim_from_line_end_mm"] > mapping["trim_from_line_start_mm"] + 2.6
    forward = straight["result"]["geometry"]["slices"][0][0]
    back = report["analyses"]["rev"]["result"]["geometry"]["slices"][0][0]
    assert forward["start_mm"] == back["end_mm"] and forward["end_mm"] == back["start_mm"]
    assert forward["start_mm"][0] > 1060 * 0.0254 + 1.1
    long = report["analyses"]["long"]
    assert long["reasons"] == ["no_clear_window"] and long["result"] is None
    assert "自动选取" in render_html(report)
    assert path.read_bytes() == original


def test_auto_window_excludes_reference_gap_and_requires_clear_margin(tmp_path):
    # Sever the reference lengthwise. No point of SPI_CLK has clearance.
    def slot(doc, h, v, rows):
        if h.get("id") == REF:
            v["path"].append([300, 810, "L", 2410, 810, 2410, 1010, 300, 1010, 300, 810])

    copy_board(tmp_path, slot)
    j = task("section")
    req = j["analyses"]["section"]
    req.pop("line_ids")
    req.pop("port_inset_mm")
    req.update(auto_window=True)
    item = board.solve(j, base_dir=tmp_path)["analyses"]["section"]
    assert item["reasons"] == ["no_clear_window"]
    assert item["result"] is None
    req.update(clearance_mm=0.5)
    item = board.solve(j, base_dir=EX)["analyses"]["section"]
    assert item["reasons"] == ["insufficient_reference_clearance"]


@pytest.mark.parametrize(
    "change",
    [
        {"auto_window": True, "line_ids": [LINE]},
        {"auto_window": True, "nets": ["S1", "S2"]},
        {"auto_window": True, "port_inset_mm": 0.1},
        {"min_window_mm": 1},
    ],
)
def test_auto_selection_cannot_silently_change_requested_scope(change):
    j = task("section")
    req = j["analyses"]["section"]
    req.pop("line_ids")
    req.pop("port_inset_mm")
    req.update(change)
    with pytest.raises(ValueError):
        board.BoardTask.model_validate(j)


def test_automatic_retry_and_explicit_opt_out_are_traceable():
    j = task("rail")
    rail = j["analyses"]["rail"]
    rail["settings"] = {"max_edge_mm": 2, "levels": 2}
    rail["contacts"][0]["radius_mm"] = 0.02
    j["analyses"]["off"] = dict(rail, settings=dict(rail["settings"], adaptive_passes=0))
    j["analyses"]["single"] = dict(rail, settings=dict(rail["settings"], levels=1))
    report = board.solve(j, base_dir=EX)
    accepted = report["analyses"]["rail"]
    assert accepted["status"] == "ok"
    assert accepted["mapping"]["initial_mesh"]["status"] == "abstain"
    assert accepted["result"]["specification"]["settings"]["adaptive_passes"] == 6
    assert accepted["result"]["quality"]["flux_indicator"]["passed"]
    assert accepted["mapping"]["terminals"]["source"]["at_mm"] == pytest.approx([11.43, 7.62])
    for key, reason in [("off", "large_interior_flux_jumps"), ("single", "mesh_refinement_missing")]:
        item = report["analyses"][key]
        assert item["status"] == "abstain" and reason in item["reasons"]
        assert "initial_mesh" not in item["mapping"]
    assert "网格未收敛" in render_html(report)
    off = report["analyses"]["off"]
    mark = next(m for m in off["markers"] if m["kind"] == "mesh_resolution")
    assert mark["reason"] == "large_interior_flux_jumps"
    assert mark["layer"] == "1" and mark["port"] == "rail"
    assert mark["start_mm"] != mark["end_mm"]


@pytest.mark.parametrize("passes", [None, 0, 3])
def test_resource_refusal_is_distinct_from_a_geometry_error(native_core, passes):
    j = task("rail")
    settings = j["analyses"]["rail"]["settings"]
    settings.update(adaptive_passes=0)
    initial = board.solve(j, base_dir=EX)["analyses"]["rail"]["result"]
    total = initial["quality"]["levels"][-1]["mesh_nodes"]
    settings.update(adaptive_passes=passes, max_nodes=total - 1)
    j["analyses"]["small"] = copy.deepcopy(j["analyses"]["rail"])
    j["analyses"]["small"]["settings"]["max_nodes"] = 8
    python = board.solve(j, base_dir=EX)
    with native_core.activate():
        cpp = board.solve(j, base_dir=EX)
    for report in (python, cpp):
        for row in report["analyses"].values():
            assert row["status"] == "abstain" and row["result"] is None
            assert row["reasons"] == ["mesh_budget_exceeded"]
            assert row["verdict"] == "inconclusive" and row["markers"] == []
        data = report["analyses"]["rail"]["mapping"]["mesh_budget"]
        assert data["required_sheet_nodes"] == sum(data["sheet_nodes_by_layer"].values()) == total
        assert data["max_nodes"] == total - 1
        assert "required_sheet_nodes" not in report["analyses"]["small"]["mapping"]["mesh_budget"]
        assert f"{total:,} 个铜层节点" in render_html(report)


def test_unresolved_via_current_links_to_actual_hole():
    from pcbphys.board.analysis import _dc_mesh_markers

    result = board.solve(task("rail"), base_dir=EX)["analyses"]["rail"]["result"]
    assert not list(_dc_mesh_markers(result))
    # Simulate one branch falling outside the check independently of the
    # three equal barrel currents of this single-via example.
    change = result["quality"]["levels"][-1]["changes"]["link_a_per_a"]
    change.update(passed=False, worst_margin_index=[1, 0], change_at_index=0.2, limit_at_index=0.01)
    (marker,) = _dc_mesh_markers(result)
    assert marker["reason"] == "via_current_not_converged"
    assert marker["object_id"] == "J2.1" and marker["layers"] == ["15", "16"]
    assert marker["at_mm"] == read_board(SOURCE).layout.holes["J2.1"].xy
    assert marker["change_a_per_a"] > marker["limit_a_per_a"]
