"""M7. Drive a real saved-fill pair through board.solve, including the M5 component inventory."""

import json
from pathlib import Path

import jsonschema
import numpy as np
import pytest
import shapely as sh

from pcbphys import board, planes
from pcbphys.board.report import render_html


def _pts(points):
    return "(pts " + " ".join(f"(xy {x} {y})" for x, y in points) + ")"


def _fill(layer, net, shell, holes=()):
    # KiCad stores holes in a fractured polygon, walking each bridge twice.
    vertices = [shell[0]]
    for x, y in holes:
        ring = list(sh.Point(x, y).buffer(0.55, quad_segs=4).exterior.coords)
        i = ring.index((x, y - 0.55))
        vertices.extend([(x, shell[0][1]), *ring[i:-1], *ring[: i + 1], (x, shell[0][1])])
    vertices.extend(shell[1:])
    return f"""(zone (net {net}) (layer "{layer}") (polygon {_pts(shell)})
        (filled_polygon (layer "{layer}") {_pts(vertices)}))"""


def _cap(ref, package, value, x, y, net=2, *, dnp=False):
    return f"""(footprint "C_{package}" (layer "F.Cu") (at {x} {y})
        (property "Reference" "{ref}") (property "Value" "{value}") (attr smd {"dnp" if dnp else ""})
        (pad "1" smd rect (at -0.5 0) (size 0.5 0.6) (layers "F.Cu") (net 1))
        (pad "2" smd rect (at 0.5 0) (size 0.5 0.6) (layers "F.Cu") (net {net})))"""


def _coupon(tmp_path, *, extra="", gap=0.15):
    path = tmp_path / "islands.kicad_pcb"
    rows = [
        f"""(kicad_pcb (version 20240108)
        (layers (0 "F.Cu" signal) (1 "In1.Cu" power) (2 "In2.Cu" power)
                (31 "B.Cu" signal) (44 "Edge.Cuts" user))
        (setup (stackup
            (layer "F.Cu" (type "copper") (thickness 0.035))
            (layer "dielectric 1" (type "prepreg") (thickness 0.3) (epsilon_r 4.1))
            (layer "In1.Cu" (type "copper") (thickness 0.035))
            (layer "dielectric 2" (type "core") (thickness {gap}) (epsilon_r 4.2) (loss_tangent 0.017))
            (layer "In2.Cu" (type "copper") (thickness 0.018))
            (layer "dielectric 3" (type "prepreg") (thickness 0.3) (epsilon_r 4.1))
            (layer "B.Cu" (type "copper") (thickness 0.035))))
        (gr_rect (start 0 0) (end 37 22) (layer "Edge.Cuts"))
        (gr_rect (start 19 13) (end 20 17) (layer "Edge.Cuts"))
        (net 0 "") (net 1 "GND") (net 2 "VDD_3V3") (net 3 "VDD_1V8")
        (footprint "MountingHole" (layer "F.Cu") (at 6 17) (property "Reference" "H1")
            (pad "" np_thru_hole circle (at 0 0) (size 2 2) (drill 2) (layers "*.Cu" "*.Mask")))
        (footprint "Testpoint" (layer "F.Cu") (at 5 5) (property "Reference" "U1")
            (pad "1" smd rect (at 0 0) (size 1 1) (layers "F.Cu") (net 2)))""",
        _cap("C1", "0402", "100nF", 7, 6),
        _cap("C2", "0603", "10uF", 8, 14),
        extra,
    ]
    for layer, net, y, shell in [
        ("In1.Cu", 1, 9, [(1, 1), (36, 1), (36, 21), (1, 21)]),
        ("In2.Cu", 2, 12, [(0.5, 2), (25, 2), (25, 10), (22, 13), (22, 20), (0.5, 20)]),
    ]:
        holes = [(x, y) for x in (10, 13, 16)]
        rows.append(_fill(layer, net, shell, holes))
        rows.extend(
            f'(via (at {x} {v}) (size 0.5) (drill 0.25) (layers "F.Cu" "B.Cu") (net {3 - net}))'
            for x, v in holes
        )
    rows.append(_fill("In2.Cu", 3, [(27, 2), (35, 2), (35, 10), (27, 10)]))
    rows.append(_fill("In2.Cu", 2, [(27, 12), (35, 12), (35, 20), (27, 20)]))
    path.write_text("\n".join(rows + [")"]), encoding="utf8")
    return {
        "format": "pcbphys.board/1",
        "name": "Four-layer projected island",
        "project": str(path),
        "source": "Saved synthetic KiCad copper and dielectric, 20 C",
        "analyses": {
            "rail": {
                "kind": "pdn",
                "power_net": "VDD_3V3",
                "return_net": "GND",
                "power_layer": "In2.Cu",
                "return_layer": "In1.Cu",
                "rho_ohm_m": 1.724e-8,
                "ports": [
                    {"id": "load", "pad_id": "U1.1"},
                    {"id": "reg", "at_mm": [22, 5], "size_mm": [1, 1]},
                ],
                "shunts": [
                    {
                        "id": "supply",
                        "kind": "source",
                        "port": "reg",
                        "r_mohm": 12,
                        "l_nh": 8,
                        "source": "Illustrative source-off RL",
                    }
                ],
                "probes": [{"id": "Z", "drive": "load", "observe": "load", "target_mohm": 100}],
                "sweep": {"start_hz": 1e6, "stop_hz": 10e6, "points_per_decade": 32},
                "settings": {"max_edge_mm": 0.6, "mesh_rtol": 0.02},
            }
        },
    }


def _solve(job):
    result = board.solve(job)
    row = result["analyses"]["rail"]
    assert row["status"] == "ok", (row["reasons"], row["detail"])
    planes.verify(row["result"])
    return row


def test_saved_fills_and_projected_decoupling(tmp_path):
    task = _coupon(tmp_path)
    before = Path(task["project"]).read_bytes()
    jsonschema.validate(task, board.schema_for("request"))
    bare = _solve(task)
    assert bare["mapping"]["component_count"] == 2
    assert bare["markers"][0]["object_id"] == "U1.1"
    result = bare["result"]
    assert result["model"] == "polygon_fem_block_krylov"
    pdn = result["task"]["pdn"]
    assert len(pdn["ports"]) == 2 and len(pdn["shunts"]) == 1
    plane = pdn["plane"]
    assert plane["copper_um"] == [18, 35] and plane["tan_delta"] == 0.017
    assert len(plane["holes_mm"]) == 8
    area = sh.Polygon(plane["outline_mm"], plane["holes_mm"])
    assert area.bounds == (1, 2, 25, 20)
    # Clipped L shape minus chamfer, slot, mounting drill and six ideal circular clearances.
    expected_area = 24 * 18 - 3 * 7 - 3 * 3 / 2 - 4 - np.pi * (1 + 6 * 0.55**2)
    assert area.area == pytest.approx(expected_area, rel=0.01)
    assert not area.covers(sh.Point(24, 17))
    for xy in [(6, 17), (19.5, 15), (10, 9), (13, 12)]:
        assert not area.covers(sh.Point(xy))
    for mesh in result["quality"]["meshes"]:
        assert mesh["area_mm2"] == pytest.approx(area.area, rel=0.01)

    task["analyses"]["rail"]["auto_decoupling"] = True
    loaded = _solve(board.BoardTask.model_validate(task))
    auto = loaded["result"]
    model = auto["task"]["pdn"]
    assert model["plane"] == plane
    assert [s["c_nf"] for s in model["shunts"][1:]] == [100, 10000]
    assert [p["at_mm"] for p in model["ports"][2:]] == [[7, 6], [8, 14]]
    assert auto["quality"]["mesh_change_relative"] <= 0.02
    assert result["verdict"] == "fail" and auto["verdict"] == "pass"
    provenance = loaded["mapping"]["provenance"]
    assert [c["reference"] for c in provenance["attached"]] == ["C1", "C2"]
    assert all(c["source"] == "estimated_package_default" for c in provenance["attached"])
    assert not provenance["excluded"]
    f = np.geomspace(1e6, 10e6, 21)

    def curve(r):
        return np.interp(f, r["frequency_hz"], r["probes"][0]["curve"]["abs_mohm"])

    assert np.all(curve(auto) < 0.5 * curve(result))
    assert Path(task["project"]).read_bytes() == before


@pytest.mark.parametrize(
    ("xy", "reason"),
    [
        ([13, 9], "port_hole_overlap"),
        ([13.95, 9], "port_hole_overlap"),  # The centre is on copper but the patch crosses the rim.
        ([13, 12], "port_hole_overlap"),
        ([6, 17], "port_hole_overlap"),
        ([19.5, 15], "port_hole_overlap"),
        ([29, 15], "disconnected_ports"),
        ([30, 5], "port_outside_overlap"),
        ([24, 17], "port_outside_overlap"),
    ],
)
def test_invalid_port_abstains(tmp_path, xy, reason):
    job = _coupon(tmp_path)
    job["analyses"]["rail"]["ports"][1]["at_mm"] = xy
    row = board.solve(job)["analyses"]["rail"]
    assert row["status"] == "abstain" and row["reasons"] == [reason], row["detail"]
    assert row["markers"][0]["at_mm"] == xy and not row["result"]


def test_draft_and_solve_keep_islands_and_supplies_separate(tmp_path):
    task = _coupon(
        tmp_path,
        extra="".join(
            [
                _cap("C3", "0805", "1uF", 30, 17),
                _cap("C4", "1206", "4.7uF", 30, 5, net=3),
                _cap("C5", "0603", "10uF", 15, 5, dnp=True),
                _cap("C6", "0402", "?", 18, 5),
                _cap("C7", "0402", "100nF", 19.5, 15),
            ]
        ),
    )
    draft = board.draft_task(task["project"])
    jsonschema.validate(draft, board.schema_for("request"))
    assert board.solve(draft)["analyses"] == {}
    pairs = draft["review"]["pdn_pairs"]
    assert all(r["return_layer"] == "In1.Cu" and r["return_net"] == "GND" for r in pairs)
    assert {(p["power_net"], p["component"]): p["decoupling"] for p in pairs} == {
        ("VDD_3V3", 1): ["C1", "C2"],
        ("VDD_3V3", 2): ["C3"],
        ("VDD_1V8", 1): ["C4"],
    }
    req = task["analyses"]["rail"]
    req["auto_decoupling"] = True
    result = board.solve(task)
    jsonschema.validate(result, board.schema_for("result"))
    assert result["provenance"]["auto_decoupling"]["rail"] == {
        "estimated_package_default": ["C1", "C2"],
        "excluded_unresolved": ["C5", "C6"],
    }
    row = result["analyses"]["rail"]
    assert row["status"] == "ok", row["detail"]
    info = row["mapping"]["provenance"]
    assert [s["reference"] for s in info["attached"]] == ["C1", "C2"]
    assert {s["reference"]: s["reasons"] for s in info["excluded"]} == {
        "C3": ["outside_selected_overlap"],
        "C5": ["do_not_populate"],
        "C6": ["invalid_value"],
        "C7": ["outside_selected_overlap"],
    }
    html = render_html(result)
    assert "C5" in html and "do_not_populate" in html and "ESR/ESL" in html
    req["ports"] = [{"id": "load", "at_mm": [32, 15], "size_mm": [1, 1]}]
    del req["shunts"]
    small = _solve(task)
    assert small["mapping"]["component"] == 2
    assert small["mapping"]["area_mm2"] == pytest.approx(64, rel=0.01)
    assert [s["id"] for s in small["result"]["task"]["pdn"]["shunts"]] == ["C3"]
    req["power_net"] = "VDD_1V8"
    req["ports"][0]["at_mm"] = [32, 6]
    other = _solve(task)
    assert [s["id"] for s in other["result"]["task"]["pdn"]["shunts"]] == ["C4"]


def test_manual_shunt_and_shared_pad_are_not_duplicated(tmp_path):
    task = _coupon(tmp_path)
    rail = task["analyses"]["rail"]
    rail["auto_decoupling"] = True
    rail["ports"].append({"id": "placed", "pad_id": "C1.2"})
    rail["shunts"].append(
        {
            "id": "C2",
            "port": "reg",
            "kind": "decap",
            "r_mohm": 14,
            "l_nh": 1.0,
            "c_nf": 5000,
            "source": "Effective C",
        }
    )
    row = _solve(task)
    model = row["result"]["task"]["pdn"]
    assert len(model["ports"]) == 3
    assert [(s["id"], s["port"]) for s in model["shunts"]] == [
        ("supply", "reg"),
        ("C2", "reg"),
        ("C1", "placed"),
    ]
    assert row["mapping"]["provenance"]["excluded"][0]["reasons"] == ["explicit_shunt"]


def test_requested_midpoint_and_missing_loss_are_explicit(tmp_path):
    task = _coupon(tmp_path)
    path = Path(task["project"])
    path.write_text(path.read_text(encoding="utf8").replace("(loss_tangent 0.017)", ""), encoding="utf8")
    rail = task["analyses"]["rail"]
    rail["ports"][0] = {"id": "load", "at_mm": [7, 6], "size_mm": [0.6, 0.6]}
    rail["auto_decoupling"] = True
    row = _solve(task)
    model = row["result"]["task"]["pdn"]
    assert len(model["ports"]) == 3 and model["shunts"][1]["port"] == "load"
    assert row["mapping"]["provenance"]["tan_delta_source"] == "missing_assumed_lossless"
    assert model["plane"]["tan_delta"] == 0
    rail["tan_delta"] = 0.015
    assert _solve(task)["result"]["task"]["pdn"]["plane"]["tan_delta"] == 0.015


def test_missing_fill_foreign_copper_and_thin_overlap_abstain(tmp_path):
    task = _coupon(tmp_path, extra='(gr_rect (start 9 2.08) (end 9.4 7) (layer "Edge.Cuts"))')
    assert board.solve(task)["analyses"]["rail"]["reasons"] == ["thin_gap"]
    task = _coupon(tmp_path, gap=1.1)
    assert board.solve(task)["analyses"]["rail"]["reasons"] == ["thin_gap"]
    task = _coupon(tmp_path)
    req = task["analyses"]["rail"]
    req["return_layer"] = "F.Cu"
    assert board.solve(task)["analyses"]["rail"]["reasons"] == ["nonadjacent_pair"]
    req["return_layer"] = "B.Cu"
    assert board.solve(task)["analyses"]["rail"]["reasons"] == ["missing_fill"]
    task = _coupon(
        tmp_path, extra='(via (at 7 11) (size 0.6) (drill 0.3) (layers "F.Cu" "B.Cu") (net 1))'
    )
    assert board.solve(task)["analyses"]["rail"]["reasons"] == ["copper_short"]


def test_easyeda_saved_cutout_perforated_reference_and_placed_decap(tmp_path):
    source = Path(__file__).parents[1] / "examples/board/assembly/Placed.epcb2"
    path = tmp_path / source.name
    pcb, libraries = source.read_text(encoding="utf8").split(
        '{"type":"DOCHEAD"}||{"docType":"FOOTPRINT"', 1
    )
    rows = [pcb.rstrip()]

    def add(kind, uid, **data):
        header = {"type": kind, "id": uid, "ticket": len(rows) + 60}
        rows.append(f"{json.dumps(header)}||{json.dumps(data)}|")

    add(
        "FILL",
        "power",
        layerId=16,
        netName="+3V3",
        fillStyle="SOLID",
        width=0,
        path=[["R", 300, 700, 1300, 550, 0, 0]],
    )
    add("POLY", "slot", layerId=11, polyType="BOARD_CUTOUT", path=["R", 1000, 600, 60, 200, 0, 0])
    add("COMPONENT", "part", x=750, y=475, layerId=1, angle=90)
    for key, value in [("Footprint", "lib"), ("Designator", "C9"), ("Value", "4.7u")]:
        add("ATTR", key, layerId=3, parentId="part", key=key, value=value)
    for i, net in enumerate(["GND", "+3V3"], 1):
        add("PAD_NET", json.dumps(["PAD_NET", "part", str(i), f"e{i}"]), padNet=net)
    rows.append('{"type":"DOCHEAD"}||{"docType":"FOOTPRINT"' + libraries.rstrip())
    add("DOCHEAD", "doc", docType="FOOTPRINT", uuid="lib", client="library")
    add("META", "META", title="C0603")
    for i, x in enumerate([-30, 30], 1):
        add(
            "PAD",
            f"e{i}",
            num=str(i),
            layerId=1,
            centerX=x,
            centerY=0,
            padAngle=0,
            defaultPad={"padType": "RECT", "width": 24, "height": 30},
        )
    path.write_text("\n".join(rows) + "\n", encoding="utf8")
    draft = board.draft_task(path, thickness_unit="0.1mm")
    (pair,) = draft["review"]["pdn_pairs"]
    assert pair["holes"] == 2 and pair["decoupling"] == ["C9"]
    req = {
        "kind": "pdn",
        "power_net": "+3V3",
        "return_net": "GND",
        "power_layer": 16,
        "return_layer": 15,
        "rho_ohm_m": 1.724e-8,
        "ports": [{"id": "load", "pad_id": "J1.1"}],
        "probes": [{"id": "Z", "drive": "load", "observe": "load", "target_mohm": 100}],
        "sweep": {"start_hz": 1e6, "stop_hz": 10e6},
    }
    draft["analyses"] = {"rail": req}
    bare = _solve(draft)
    assert bare["mapping"]["holes"] == 2
    req["auto_decoupling"] = True
    loaded = _solve(draft)["result"]["task"]["pdn"]
    assert loaded["plane"]["tan_delta"] == 0.016
    assert loaded["plane"]["dielectric_mm"] == 0.15
    assert loaded["shunts"][0]["id"] == "C9"
    assert loaded["ports"][1]["at_mm"] == pytest.approx([750 * 0.0254, 475 * 0.0254])


def test_native_polygon_board_matches_reference(tmp_path, native_core):
    job = _coupon(tmp_path)
    job["analyses"]["rail"]["auto_decoupling"] = True
    expected = _solve(job)["result"]
    with native_core.activate():
        actual = _solve(job)["result"]
    assert actual["backend"] == native_core.identity
    assert actual["probes"][0]["peak_mohm"] == pytest.approx(
        expected["probes"][0]["peak_mohm"], rel=0.02
    )
