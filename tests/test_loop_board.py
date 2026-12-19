"""Native copper, layer connectivity, source location and deliberate refusals."""

from hashlib import sha256
from pathlib import Path

import pytest

from pcbphys.contract import decode
from pcbphys.loops import solve, solve_file
from pcbphys.loops.board import extract_board
from pcbphys.loops.evaluate import verify_result
from pcbphys.loops.schema import load_job
from pcbphys.si import solve_file as si

EX = Path(__file__).resolve().parents[1] / "examples/loop"


def task(name):
    return decode((EX / (name + ".json")).read_bytes())


def changed(tmp_path, key, old, new, extra=""):
    data = task(key)
    text = (EX / data["geometry"]["path"]).read_text(encoding="utf8")
    if old:
        assert old in text
        text = text.replace(old, new, 1)
    board = tmp_path / "changed.kicad_pcb"
    board.write_text(text.rstrip()[:-1] + "\n" + extra + "\n)", encoding="utf8")
    data["geometry"]["path"] = board.name
    return data, board


def test_si_gap_stays_gated_and_local_result_names_object():
    earlier = si(EX.parent / "si/split.json")
    actual = solve_file(EX / "slot.json", fields=True)
    assert earlier["status"] == "abstain" and earlier["metrics"] is None
    assert earlier["quality"]["reasons"] == ["reference_gap"]
    assert actual["status"] == "ok"
    assert actual["geometry"]["board_sha256"] == earlier["geometry"]["board_sha256"]
    assert actual["geometry"]["trace_centre_mm"] == [125, 76]
    assert actual["geometry"]["uniform_half_window_mm"] == 10.0
    assert actual["geometry"]["aperture_corners_mm"] == [[124, 73], [126, 73], [126, 79], [124, 79]]
    assert actual["geometry"]["trace_uuids"] == ["c40440b8-2bdb-5dc3-8026-286a912e6ce7"]
    assert actual["resolved"]["width_mm"] == 0.2
    assert actual["resolved"]["height_mm"] == 0.2
    assert actual["metrics"]["aperture_path"]["negative_neck_mm"] == 3
    assert actual["metrics"]["aperture_path"]["positive_neck_mm"] == 4
    assert actual["metrics"]["quantity"] == "slot_excess_nh"
    assert 1.91 < actual["metrics"]["value_nh"] < 1.93
    assert actual["fields"] and "sweep" not in actual
    assert "constrained_window" in actual["quality"]["checks"]["tests"]
    verify_result(actual)


def test_unchanged_width_track_split_in_middle_of_aperture(tmp_path):
    original = solve_file(EX / "slot.json")
    data, _ = changed(
        tmp_path,
        "slot",
        "(end 135 76) (width 0.2)",
        "(end 125 76) (width 0.2)",
        '(segment (start 135 76) (end 125 76) (width 0.2) (layer "F.Cu") (net 1))',
    )
    actual = solve(data, base_dir=tmp_path)
    assert original["metrics"] == actual["metrics"]
    assert len(actual["geometry"]["trace_uuids"]) == 2
    assert actual["geometry"]["uniform_half_window_mm"] == 10


def test_slot_board_control_and_twin():
    full = solve_file(EX / "slot-solid.json", fields=True)
    assert full["status"] == "ok" and full["metrics"]["value_nh"] == 0.0
    assert full["metrics"]["negative_fraction"] is None and full["metrics"]["aperture_path"] is None
    assert full["fields"] is None and full["geometry"]["aperture_centre_mm"] is None
    small = solve_file(EX / "slot-short.json")
    assert small["resolved"]["aperture"] == {"along_mm": 2.0, "across_mm": 3.0, "offset_mm": 0.0}
    assert 1.15 < small["metrics"]["value_nh"] < 1.18


@pytest.mark.parametrize(
    "name,expected",
    [("via-far", [3.0]), ("via-near", [1.0]), ("via-double", [1.0, 1.0]), ("via-skew", [1.0, 2.0])],
)
def test_two_plane_native_geometry(name, expected):
    r = solve_file(EX / (name + ".json"))
    assert r["status"] == "ok"
    assert r["geometry"]["layers"] == ["In1.Cu", "In2.Cu"]
    assert r["geometry"]["signal_centre_mm"] == [125.0, 76.0]
    assert r["geometry"]["stackup"]["gaps"][1] == {"height_mm": 1.0, "er": 4.2}
    assert r["resolved"]["signal"]["radius_mm"] == 0.17
    assert 0.500 < r["resolved"]["antipad_radius_mm"] < 0.505
    assert list(r["metrics"]["return_distances_mm"].values()) == expected
    assert r["metrics"]["quantity"] == "via_section_nh"
    assert set(r["metrics"]["return_fractions"]) == {v["id"] for v in r["resolved"]["returns"]}
    assert r["metrics"]["alternative_aperture_source"]["value_nh"] < r["metrics"]["value_nh"]
    assert (
        r["geometry"]["board_sha256"]
        == sha256((EX / r["specification"]["geometry"]["path"]).read_bytes()).hexdigest()
    )


def test_tool_drill_convention_is_explicit():
    p = task("via-near")
    p["geometry"]["drill_basis"] = "tool"
    p["geometry"].pop("plating_um")
    r = solve(p, base_dir=EX)
    assert r["resolved"]["signal"]["radius_mm"] == 0.15
    assert r["metrics"]["value_nh"] > solve_file(EX / "via-near.json")["metrics"]["value_nh"]


@pytest.mark.parametrize(
    "key,old,new,reason",
    [
        ("slot", "(filled_polygon", "(not_a_fill", "missing_fill"),
        ("slot", "(xy 124 73) (xy 124 79)", "(xy 123 73) (xy 123 79)", "fill_mismatch"),
        ("slot", "(xy 155 70.074)", "(xy 154.8 70.074)", "fill_mismatch"),
        ("slot", "(thickness 0.27)", "(thickness 1.6)", "stackup_thickness"),
        ("slot", "(epsilon_r 4.2)", "(epsilon_r 4.9)", "stackup_er"),
        ("slot", "(stackup", "(not_stackup", "missing_stackup"),
        ("slot", '(width 0.2) (layer "F.Cu")', '(width 0.2) (layer "B.Cu")', "not_top_trace"),
        ("slot", "(end 135 76)", "(end 135 77)", "bend_or_branch"),
        ("slot", "(start 115 76)", "(start 117 76)", "noncontiguous_path"),
        ("slot", '(layer "Edge.Cuts")', '(layer "F.SilkS")', "missing_outline"),
        ("slot", "(fill yes (thermal_gap", "(fill no (thermal_gap", "missing_fill"),
        ("via-near", "(via (at 125 77)", "(via blind (at 125 77)", "via_span"),
        ("via-near", "(via (at 125 77)", "(via (backdrill yes) (at 125 77)", "via_padstack"),
        ("via-near", "(via (at 125 77)", "(via (at 125 76.75)", "unbonded_return"),
        ("via-near", "(connect_pads yes", "(connect_pads thru_hole_only", "plane_connection"),
        ("via-near", "(clearance 0.2)", "(clearance 0.3)", "antipad_geometry"),
        ("via-near", "(end 125 76)", "(end 124.9 76)", "via_arms"),
        ("via-near", '(layer "In1.Cu") (uuid', '(layer "In2.Cu") (uuid', "missing_fill"),
        ("via-near", '(2 "In2.Cu" power)', '(2 "In3.Cu" power)', "layer_count"),
        (
            "via-near",
            '(layer "In2.Cu" (type "copper")',
            '(layer "In1.Cu" (type "copper")',
            "ambiguous_stackup",
        ),
        (
            "via-near",
            '(zone (net 2) (net_name "GND")',
            '(zone (net 1) (net_name "SIG")',
            "reference_net",
        ),
        ("via-near", "(filled_polygon", "(stale_fill", "missing_fill"),
    ],
)
def test_reject_ambiguous_geometry(tmp_path, key, old, new, reason):
    data, p = changed(tmp_path, key, old, new)
    report = solve(data, base_dir=tmp_path, fields=True)
    assert report["status"] == "abstain"
    assert report["quality"]["reasons"] == [reason]
    assert report["metrics"] is None and report["fields"] is None
    assert report["geometry"]["board_sha256"] == sha256(p.read_bytes()).hexdigest()
    verify_result(report, accepted=False)


@pytest.mark.parametrize(
    "key,extra,why",
    [
        (
            "slot",
            '(via (at 100 75) (size 0.6) (drill 0.3) (layers "F.Cu" "B.Cu") (net 2))',
            "via_in_slot_fixture",
        ),
        (
            "slot",
            '(segment (start 110 75) (end 112 75) (width 0.4) (layer "F.Cu") (net 2))',
            "neighbour_copper",
        ),
        (
            "slot",
            '(arc (start 110 75) (end 112 75) (width 0.4) (layer "F.Cu") (net 1))',
            "unsupported_route",
        ),
        (
            "via-far",
            '(via (at 126 75) (size 0.6) (drill 0.3) (layers "F.Cu" "B.Cu") (net 1))',
            "signal_transition_count",
        ),
        (
            "via-far",
            '(segment (start 110 75) (end 112 75) (width 0.4) (layer "In1.Cu") (net 2))',
            "internal_track",
        ),
        ("via-far", '(gr_line (start 120 73) (end 121 74) (layer "In2.Cu"))', "outer_geometry"),
    ],
)
def test_must_not_drop_extra_copper(tmp_path, key, extra, why):
    data, _ = changed(tmp_path, key, "", "", extra)
    report = solve(data, base_dir=tmp_path)
    assert report["quality"]["reasons"] == [why]


def test_unreadable_boards_are_invalid(tmp_path):
    request = task("slot")
    request["geometry"]["path"] = "bad.kicad_pcb"
    for broken in ["(kicad_pcb (setup (stackup))", "(something_else)", "(kicad_pcb) ()"]:
        (tmp_path / "bad.kicad_pcb").write_text(broken)
        with pytest.raises(ValueError):
            solve(request, base_dir=tmp_path)


def test_exported_geometry_replays_same_finite_strip():
    job = load_job(EX / "slot.json")
    extracted, info = extract_board(job.geometry, EX)
    actual = solve(job, base_dir=EX)
    explicit = solve(job.model_copy(update={"geometry": extracted}))
    assert info["type"] == "kicad" and explicit["geometry"]["type"] == "explicit"
    assert actual["metrics"] == explicit["metrics"]
    assert actual["provenance"]["input_sha256"] != explicit["provenance"]["input_sha256"]
