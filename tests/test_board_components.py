"""Passive inventories and editable route drafts, using only temporary board copies."""

import json
from pathlib import Path

import jsonschema
import pytest
from route_coupons import coupon

from pcbphys import board
from pcbphys.board.__main__ import main
from pcbphys.board.components import parse_capacitance_nf, parse_package, parse_resistance_ohm
from pcbphys.pdn.schema import Shunt


@pytest.mark.parametrize(
    ("value", "nf"),
    [
        ("100nF", 100),
        ("0.1uF", 100),
        ("104", 100),
        ("10µF", 10000),
        ("4.7u", 4700),
        ("10uF", 10000),
        ("22 pF", 0.022),
        ("0nF", None),
        ("10", None),
        ("104X", None),
        ("100nF/16V", None),
        ("1MF", None),
        ("-1u", None),
        ("DNP", None),
    ],
)
def test_capacitance(value, nf):
    result = parse_capacitance_nf(value)
    if nf is None:
        assert result is None
    else:
        assert result == pytest.approx(nf)


@pytest.mark.parametrize(
    ("value", "ohm"),
    [
        ("22R", 22),
        ("33Ω", 33),
        ("4.7k", 4700),
        ("0R01", 0.01),
        ("10mR", 0.01),
        ("10mΩ", 0.01),
        ("1M", 1e6),
        ("4K7", 4700),
        ("0R", 0),
        ("", None),
        ("22R?", None),
        ("nan", None),
        ("10mF", None),
        ("-1", None),
        ("4.7k 1%", None),
    ],
)
def test_resistance(value, ohm):
    assert parse_resistance_ohm(value) == ohm


@pytest.mark.parametrize(
    ("footprint", "package"),
    [
        ("Capacitor_SMD:C_0402_1005Metric", "0402"),
        ("R0603", "0603"),
        ("C0805", "0805"),
        ("R_1206_3216Metric_Pad1.42x1.75mm_HandSolder", "1206"),
        ("C_0603Metric", None),
        ("C_0201_0603_Metric", None),
        ("C_0402_0603", None),
        ("part10402", None),
        ("Custom", None),
    ],
)
def test_package(footprint, package):
    assert parse_package(footprint) == package


def chip(ref, value, package, nets, x=15):
    pads = "".join(
        f'(pad "{i}" smd rect (at {i - 1.5} 0 90) (size 0.5 0.5) (layers "F.Cu") (net {net}))'
        for i, net in enumerate(nets, 1)
    )
    return f"""(footprint "{package}" (layer "F.Cu") (at {x} 30 90)
        (property "Reference" "{ref}") (property "Value" "{value}") {pads})"""


def append(path, objects):
    path.write_text(path.read_text(encoding="utf8").rstrip()[:-1] + objects + ")", encoding="utf8")


def test_read_only_passives_and_unresolved_reasons(tmp_path):
    task = coupon(tmp_path, 4, [("SPI_CLK", "F.Cu", [(5, 5), (50, 5)])])
    path = Path(task["project"])
    objects = [
        '(net 3 "VDD") (net 4 "N$1") (net 5 "ISENSE")',
        chip("R1", "22R", "R_0603", [2, 4], 5),
        chip("R2", "0R01", "R_1206", [3, 5], 10),
        chip("R3", "4.7k", "R_0805", [3, 2], 15),
        chip("C1", "104", "C_0402", [1, 3], 20),
        chip("C2", "0.1uF", "C_0603", [2, 1], 25),
        chip("C3", "bad", "C_0402", [3, 1], 30),
        chip("R4", "10mR", "custom", [3, 5], 35),
        chip("C4", "10uF", "C_0805", [3, 1, 4], 40),
        chip("C5", "1u", "C_0805", [3, 0], 45),
        chip("C6", "1u", "C_0805", [3, 1], 50).replace("(at 50", "(attr smd dnp) (at 50"),
        chip("R5", "???", "R_0603", [2, 4], 55),
        chip("R6", "0R", "R_0402", [2, 4], 60),
    ]
    append(path, "\n".join(objects))
    before = path.read_bytes()
    task["analyses"] = {}
    report = board.solve(task)
    assert report["verdict"] == "not_evaluated"
    discovery = report["discovery"]
    rows = {r["reference"]: r for r in discovery["components"]}
    assert rows["R1"]["role"] == "series_termination_candidate" and rows["R1"]["r_ohm"] == 22
    assert rows["R2"]["role"] == "current_sense_candidate" and rows["R2"]["r_ohm"] == 0.01
    assert rows["R3"]["role"] == rows["R6"]["role"] == "resistor"
    assert rows["C2"]["role"] == "capacitor"
    for ref, reason in [
        ("C3", "invalid_value"),
        ("R4", "unknown_package"),
        ("C4", "expected_two_terminals"),
        ("C5", "unassigned_net"),
        ("C6", "do_not_populate"),
        ("R5", "invalid_value"),
    ]:
        item = rows[ref]
        assert item["status"] == "unresolved" and reason in item["reasons"]
        assert {"parasitics", "r_ohm", "c_nf", "role"}.isdisjoint(item)
    (shunt,) = discovery["shunts"]
    assert Shunt.model_validate(shunt).c_nf == 100
    c = rows["C1"]
    assert c["role"] == "decoupling_candidate" and c["power_net"] == "VDD"
    assert c["pads"][0] == {"pad_id": "C1.1", "net": "GND", "at_mm": [20, 30.5]}
    assert c["pads"][1]["at_mm"] == [20, 29.5]
    assert c["parasitics"]["source"] == shunt["source"] == "estimated_package_default"
    assert c["parasitics"]["uncertainty"] and shunt["r_mohm"] > 0 and shunt["l_nh"] > 0
    assert path.read_bytes() == before


def test_legacy_value_and_package_specific_estimates(tmp_path):
    task = coupon(tmp_path, 4, [("VDD3V3", "F.Cu", [(5, 5), (50, 5)])])
    path = Path(task["project"])
    sizes = ["0402", "0603", "0805", "1206"]
    parts = "".join(
        chip(f"C{i}", "0.1uF", f"C_{size}", [2, 1], 10 * i) for i, size in enumerate(sizes, 1)
    )
    append(
        path,
        parts.replace('property "Value"', "fp_text value").replace(
            'property "Reference"', "fp_text reference"
        ),
    )
    caps = board.draft_task(path)["review"]["decoupling"]
    assert [c["package"] for c in caps] == sizes
    shunts = [Shunt.model_validate(c["shunt"]) for c in caps]
    assert all(s.c_nf == 100 and s.source == "estimated_package_default" for s in shunts)
    assert len({(s.r_mohm, s.l_nh) for s in shunts}) == len(sizes)


def review_board(directory):
    tracks = [
        ("USB_DM", "F.Cu", [(55, 10.6), (5, 10.6)]),
        ("USB_DP", "F.Cu", [(5, 10), (55, 10)]),
        ("SPI_CLK", "F.Cu", [(5, 20), (60, 20)]),
        ("NEIGHBOR_A", "F.Cu", [(10, 21.1), (35, 21.1)]),
        ("NEIGHBOR_B", "F.Cu", [(52, 18.85), (28, 18.85)]),
    ]
    path = Path(coupon(directory, 4, tracks)["project"])
    append(path, '(net 7 "+3V3")' + chip("C1", "100nF", "Capacitor_SMD:C_0402_1005Metric", [7, 1]))
    return path


def test_four_layer_cli_draft_schema_and_solve(tmp_path):
    design = tmp_path / "design"
    design.mkdir()
    path = review_board(design)
    original = path.read_bytes()
    output = tmp_path / "review.json"
    assert main(["--draft", str(path), "-o", str(output)]) == 0
    task = json.loads(output.read_bytes())
    assert task == board.draft_task(path)
    jsonschema.validate(task, board.schema_for("request"))
    assert task["format"] == "pcbphys.board/1" and "sign-off" in task["source"]
    assert "currents_a" not in json.dumps(task)
    review = task["review"]
    assert review["supplies_needing_current"] == ["+3V3"]
    assert review["layer_order"] == ["F.Cu", "In1.Cu", "In2.Cu", "B.Cu"]
    (cap,) = review["decoupling"]
    assert cap["at_mm"] == [15, 30] and cap["package"] == "0402" and cap["uncertainty"]
    assert cap["shunt"]["id"] == "C1" and cap["shunt"]["c_nf"] == 100
    pair, clock = task["analyses"].values()
    assert pair["nets"] == ["USB_DP", "USB_DM"] and pair["pair"] == {"max_skew_mm": 1, "max_skew_ps": 10}
    assert clock["net"] == "SPI_CLK" and clock["crosstalk"]["max_gap_mm"] == 1
    assert all(r["kind"] == "route" and r["sweep"]["stop_hz"] < 1e9 for r in (pair, clock))
    report = board.solve(task)
    jsonschema.validate(report, board.schema_for("result"))
    assert path.read_bytes() == original and report["board"]["board_sha256"] == review["board_sha256"]
    assert report["discovery"]["shunts"] == [cap["shunt"]]
    diff, single = (r["result"]["summary"] for r in report["analyses"].values())
    assert diff["windows_ok"] and diff["coverage_fraction"] == pytest.approx(1, rel=0.01)
    assert len(diff["skew_checks"]) == 2 and all(c["verdict"] == "pass" for c in diff["skew_checks"])
    xt = single["crosstalk"]
    assert xt["status"] == "ok" and single["windows_ok"]
    assert {s["aggressor"]["net"] for s in xt["segments"]} == {"NEIGHBOR_A", "NEIGHBOR_B"}
    assert xt["aggregate"]["worst"]["sum_abs"] == pytest.approx(0.0271, rel=0.02)
    assert diff["windows"][0]["z_diff_ohm"] == pytest.approx(103.7, rel=0.02)
    assert single["covered_mm"] == pytest.approx(55, rel=0.01)
    assert report["status"] == "ok", report["markers"]
    assert report["verdict"] == "pass"
    assert main(["--draft", str(path), "-o", str(design / "unsafe.json")]) == 2
    assert not (design / "unsafe.json").exists()


def test_draft_pair_names_stack_and_missing_reference(tmp_path):
    tracks = [
        (n, "F.Cu", [(5, i), (40, i)])
        for i, n in enumerate(["ETH_TXN", "ETH_TXP", "REFCLK_P", "REFCLK_N", "SDIO_D0", "USB_VBUS"], 5)
    ]
    path = Path(coupon(tmp_path, 6, tracks)["project"])
    task = board.draft_task(path)
    rows = list(task["analyses"].values())
    assert [r["nets"] for r in rows if "nets" in r] == [["ETH_TXP", "ETH_TXN"], ["REFCLK_P", "REFCLK_N"]]
    assert rows[-1]["net"] == "SDIO_D0" and len(rows) == 3
    assert task["review"]["supplies_needing_current"] == ["USB_VBUS"]
    path.write_text(path.read_text(encoding="utf8").replace("GND", "UNKNOWN"), encoding="utf8")
    deferred = board.draft_task(path)
    assert not deferred["analyses"]
    assert len(deferred["review"]["deferred_routes"]) == 3
    assert all(
        r["reason"] == "missing_or_ambiguous_return" for r in deferred["review"]["deferred_routes"]
    )


def test_draft_limit_and_unresolved_parts_remain_visible(tmp_path):
    tracks = [(f"DATA{i}", "F.Cu", [(5, 2 + i), (50, 2 + i)]) for i in range(34)]
    path = Path(coupon(tmp_path, 4, tracks)["project"])
    append(path, '(net 36 "VCC3V3") (net 37 "SDIO_CMD")' + chip("C7", "?", "C0603", [36, 1], 60))
    task = board.draft_task(path)
    jsonschema.validate(task, board.schema_for("request"))
    review = task["review"]
    assert review["unresolved_components"] == [{"reference": "C7", "reasons": ["invalid_value"]}]
    assert review["supplies_needing_current"] == ["VCC3V3"] and not review["decoupling"]
    assert len(task["analyses"]) == 32
    assert sorted(r["reason"] for r in review["deferred_routes"]) == [
        "analysis_limit",
        "analysis_limit",
        "missing_trace",
    ]


def test_easyeda_embedded_footprint_and_rotated_assignment(tmp_path):
    source = Path(__file__).parents[1] / "examples/board/Mixed.epcb2"
    path = tmp_path / source.name
    # Polarity must survive even when names have no P/N suffix and sort in reverse order.
    content = source.read_text(encoding="utf8").replace("USB_D+", "LANE_Z").replace("USB_D-", "LANE_A")
    rows = [content.rstrip()]

    def add(kind, uid, **data):
        header = {"type": kind, "id": uid, "ticket": len(rows) + 60}
        rows.append(f"{json.dumps(header)}||{json.dumps(data)}|")

    add("COMPONENT", "part", x=500, y=250, layerId=1, angle=90)
    for key, value in [("Footprint", "lib"), ("Designator", "C9"), ("Value", "4.7u")]:
        add("ATTR", key, layerId=3, parentId="part", key=key, value=value)
    for i, net in enumerate(["GND", "+3V3"], 1):
        add("PAD_NET", json.dumps(["PAD_NET", "part", str(i), f"e{i}"]), padNet=net)
    add("COMPONENT", "sense", x=700, y=250, layerId=1, angle=0, attrs={"Resistance": "10mR"})
    for key, value in [("Footprint", "rlib"), ("Designator", "R1")]:
        add("ATTR", "r" + key, layerId=3, parentId="sense", key=key, value=value)
    for i, net in enumerate(["ADC_SENSE", "+3V3"], 1):
        add("PAD_NET", json.dumps(["PAD_NET", "sense", str(i), f"e{i}"]), padNet=net)
    for fid, title in [("lib", "C0603"), ("rlib", "R1206")]:
        add("DOCHEAD", "doc", docType="FOOTPRINT", uuid=fid, client="library")
        add("META", "META", title=title)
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
    before = path.read_bytes()
    with pytest.raises(ValueError, match="thickness_unit"):
        board.draft_task(path)
    task = board.draft_task(path, thickness_unit="0.1mm")
    jsonschema.validate(task, board.schema_for("request"))
    assert task["review"]["y_axis"] == "up"
    pair, clock = task["analyses"].values()
    assert pair["nets"] == ["LANE_Z", "LANE_A"] and clock["clearance_mm"] == pytest.approx(0.75)
    (cap,) = task["review"]["decoupling"]
    assert cap["shunt"]["c_nf"] == 4700 and cap["package"] == "0603"
    assert cap["at_mm"] == pytest.approx([12.7, 6.35])
    report = board.solve(task)
    row, resistor = report["discovery"]["components"]
    assert resistor["role"] == "current_sense_candidate" and resistor["r_ohm"] == 0.01
    assert row["pads"][0]["at_mm"] == pytest.approx([12.7, 5.588])
    assert [p["net"] for p in row["pads"]] == ["GND", "+3V3"]
    assert all(r["result"] for r in report["analyses"].values())
    assert path.read_bytes() == before
    # Unsupported transforms cannot quietly produce a shunt at a guessed location.
    path.write_text(
        path.read_text(encoding="utf8").replace('"angle": 90', '"angle": 45'), encoding="utf8"
    )
    pending = board.draft_task(path, thickness_unit="0.1mm")["review"]
    assert not pending["decoupling"]
    assert "unresolved_placement" in pending["unresolved_components"][0]["reasons"]
