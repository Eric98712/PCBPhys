"""Port-selected series termination on a saved four-layer KiCad board."""

from pathlib import Path

import numpy as np
import pytest
from route_coupons import coupon

from pcbphys import board


def channel(tmp_path, value="22R", *, extra_pad="", extra_part="", direct=False, slot=False, layers=4):
    tracks = (
        [("CLK_MCU", "F.Cu", [(5, 15), (55, 15)])]
        if direct
        else [
            ("CLK_MCU", "F.Cu", [(5, 15), (20, 15)]),
            ("CLK", "F.Cu", [(21, 15), (55, 15)]),
        ]
    )
    task = coupon(tmp_path, layers, tracks, slot=slot)
    path = Path(task["project"])
    parts = f"""
    (footprint "Driver" (layer "F.Cu") (at 5 15) (property "Reference" "U1")
        (pad "1" smd rect (at 0 0) (size 0.5 0.5) (layers "F.Cu") (net 2)))
    (footprint "Receiver" (layer "F.Cu") (at 55 15) (property "Reference" "U2")
        (pad "1" smd rect (at 0 0) (size 0.5 0.5) (layers "F.Cu") (net {2 if direct else 3})))
    """
    if not direct:
        parts += f"""
        (footprint "R_0402" (layer "F.Cu") (at 20.5 15)
            (property "Reference" "R1") (property "Value" "{value}")
            (pad "1" smd rect (at 0.5 0) (size 0.5 0.5) (layers "F.Cu") (net 3))
            (pad "2" smd rect (at -0.5 0) (size 0.5 0.5) (layers "F.Cu") (net 2))
            {extra_pad}) {extra_part}"""
    path.write_text(path.read_text(encoding="utf8").rstrip()[:-1] + parts + ")", encoding="utf8")
    task["analyses"]["path"].update(
        net="CLK_MCU",
        circuit={
            "model": "ideal_junction_tree",
            "ports": ["U1.1", "U2.1"],
            "source": "Ideal chip pads with nominal series resistance",
        },
    )
    return task


def waves(circuit):
    return np.asarray(circuit["sweep"]["s_real"]) + 1j * np.asarray(circuit["sweep"]["s_imag"])


@pytest.mark.parametrize(("ohms", "z0"), [(22, 50), (33, 60)])
def test_cross_net_two_port_matches_series_limit_and_is_reciprocal(tmp_path, ohms, z0):
    direct = channel(tmp_path, direct=True)
    direct["analyses"]["path"]["reference_ohm"] = z0
    baseline = board.solve(direct)["analyses"]["path"]["result"]["circuit"]
    task = channel(tmp_path, f"{ohms}R")
    req = task["analyses"]["path"]
    req["reference_ohm"] = z0
    session = board.RouteSession()
    report = session.solve(task)
    row = report["analyses"]["path"]
    assert row["status"] == "ok", row["reasons"]
    result = row["result"]
    circuit = result["circuit"]
    assert circuit["status"] == "ok", circuit["quality"]
    assert result["summary"]["trace_length_mm"] == 49
    assert result["summary"]["copper_components"] == 2
    assert result["summary"]["centreline_components"] == 1
    assert [run["net"] for run in result["runs"]] == ["CLK_MCU", "CLK"]
    assert circuit["path"] == [circuit["pad_nodes"][k] for k in ("U1.1", "R1.2", "R1.1", "U2.1")]
    (resistor,) = [l for l in circuit["links"].values() if l["kind"] == "series_resistor"]
    assert resistor["reference"] == "R1" and resistor["series_ohm"] == ohms
    assert circuit["provenance"]["series_resistor"]["at_mm"] == [20.5, 15]
    s = waves(circuit)
    for i in (0, 1):  # DC and 18 MHz
        assert abs(s[i, 1, 0]) < abs(waves(baseline)[i, 1, 0])
        assert abs(s[i, 1, 0]) == pytest.approx(2 * z0 / (2 * z0 + ohms), rel=0.01)
    assert s[0, 0, 0] == pytest.approx(ohms / (2 * z0 + ohms), rel=0.01)
    assert np.max(np.linalg.svd(s, compute_uv=False)) <= 1 + 1e-8
    np.testing.assert_allclose(s[:, 0, 1], s[:, 1, 0], atol=1e-9)
    assert circuit["quality"]["unitarity_max_abs"] is None
    out = tmp_path / "channel.s2p"
    board.write_route_touchstone(report, out, analysis="path", circuit=True)
    assert f"R1 series {ohms} ohm" in out.read_text(encoding="ascii")
    window = result["runs"][1]["windows"][0]
    assert window["result"]["geometry"]["net_names"] == ["CLK"]
    board.write_route_touchstone(report, out, analysis="path", window=window["id"])
    assert "Net CLK\n" in out.read_text(encoding="ascii")

    req["circuit"]["ports"].reverse()
    reverse = session.solve(task)["analyses"]["path"]["result"]["circuit"]
    np.testing.assert_allclose(waves(reverse), s[:, ::-1, ::-1], rtol=0.01, atol=1e-9)
    req["circuit"]["ports"] = ["U1.1", "R1.2"]
    single = session.solve(task)["analyses"]["path"]["result"]
    assert single == board.solve(task)["analyses"]["path"]["result"]
    assert single["circuit"]["quality"]["reasons"] == ["nearby_copper"]
    assert single["summary"]["trace_length_mm"] == 15
    assert "series_resistor" not in single["summary"]


@pytest.mark.parametrize(
    ("options", "reason", "at"),
    [
        ({"value": "22R?"}, "invalid_value", [21, 15]),
        (
            {"extra_pad": '(pad "3" smd rect (at 0 2) (size 0.5 0.5) (layers "F.Cu") (net 1))'},
            "expected_two_terminals",
            [21, 15],
        ),
    ],
)
def test_unresolved_series_withholds_channel_at_original_pad(tmp_path, options, reason, at):
    report = board.solve(channel(tmp_path, **options))
    row = report["analyses"]["path"]
    assert row["status"] == "abstain" and row["result"] is None
    assert row["reasons"] == ["unresolved_series_resistor"]
    (marker,) = row["markers"]
    assert marker["object_id"] == "R1" and marker["at_mm"] == at
    assert reason in marker["component_reasons"]


def test_two_matching_parts_are_not_guessed(tmp_path):
    extra = """(footprint "R_0603" (layer "F.Cu") (at 20.5 25)
        (property "Reference" "R2") (property "Value" "33R")
        (pad "1" smd rect (at -0.5 0) (size 0.5 0.5) (layers "F.Cu") (net 2))
        (pad "2" smd rect (at 0.5 0) (size 0.5 0.5) (layers "F.Cu") (net 3)))"""
    row = board.solve(channel(tmp_path, extra_part=extra))["analyses"]["path"]
    assert row["status"] == "abstain" and row["reasons"] == ["ambiguous_series_resistor"]
    assert [m["at_mm"] for m in row["markers"][0]["candidates"]] == [[20.5, 15], [20.5, 25]]


def test_series_pads_cannot_be_reused_as_loads(tmp_path):
    task = channel(tmp_path)
    task["analyses"]["path"]["circuit"]["loads"] = {"R1.2": {"kind": "open"}}
    row = board.solve(task)["analyses"]["path"]
    assert row["status"] == "abstain" and row["reasons"] == ["series_pad_conflict"]
    assert row["markers"][0]["at_mm"] == [20.5, 15]


def test_series_span_cannot_jump_a_reference_cut(tmp_path):
    task = channel(tmp_path, slot=True)
    path = Path(task["project"])
    # Separate the pads far enough that neither trace corridor touches the slot.
    text = path.read_text(encoding="utf8")
    text = text.replace("(end 20 15)", "(end 19 15)").replace("(start 21 15)", "(start 23 15)")
    text = text.replace("(at 20.5 15)", "(at 21 15)").replace("(at 0.5 0)", "(at 2 0)")
    text = text.replace("(at -0.5 0)", "(at -2 0)")
    text = text.replace("(xy 10 ", "(xy 20.5 ").replace("(xy 12 ", "(xy 21.5 ")
    path.write_text(text, encoding="utf8")
    result = board.solve(task)["analyses"]["path"]["result"]
    assert result["summary"]["reference_gaps"] == []
    assert result["circuit"]["quality"]["reasons"] == ["reference_gap"]
    assert result["circuit"]["sweep"] is None


def add_copper(task, objects):
    path = Path(task["project"])
    text = path.read_text(encoding="utf8").rstrip()[:-1]
    path.write_text(text + '(net 4 "AUX")' + objects + ")", encoding="utf8")
    return board.solve(task)["analyses"]["path"]["result"]


FAR_LINE = '(segment (start 11 15.98) (end 11 20) (width 0.16) (layer "F.Cu") (net 4))'
EDGE_VIA = '(via (at 35 16.15) (size 0.5) (drill 0.25) (layers "F.Cu" "B.Cu") (net 1))'


@pytest.mark.parametrize("layers", [4, 6])
def test_edge_via_and_orthogonal_tip_are_local_notices(tmp_path, layers):
    task = channel(tmp_path, direct=True, layers=layers)
    clean = board.solve(task)["analyses"]["path"]["result"]
    result = add_copper(task, FAR_LINE + EDGE_VIA)
    assert result["status"] == result["circuit"]["status"] == "ok"
    assert result["summary"]["covered_mm"] == pytest.approx(clean["summary"]["covered_mm"])
    assert result["summary"]["windows_ok"] == 1
    assert len(result["circuit"]["provenance"]["disturbances_by_run"]["R1"]) == 2
    notices = result["summary"]["disturbances"]
    assert {d["kind"] for d in notices} == {"LINE", "VIA"}
    assert sorted(d["at_mm"] for d in notices) == [[11, 15], [35, 15]]
    assert all(0 < d["length_mm"] < 1.3 and d["gap_mm"] > 0.75 for d in notices)
    (window,) = result["runs"][0]["windows"]
    assert len(window["result"]["geometry"]["disturbances"]) == 2


@pytest.mark.parametrize(
    "copper",
    [
        FAR_LINE.replace("11 20", "30 15.98"),
        FAR_LINE.replace("15.98", "15.45"),
        EDGE_VIA + EDGE_VIA.replace("35 ", "35.8 "),
    ],
)
def test_parallel_or_close_copper_and_via_clusters_still_block(tmp_path, copper):
    result = add_copper(channel(tmp_path, direct=True), copper)
    assert result["circuit"]["quality"]["reasons"] == ["nearby_copper"]
    assert result["summary"]["windows_ok"] == 2
    assert "disturbances" not in result["summary"]


def test_disturbance_never_restores_a_reference_slot(tmp_path):
    result = add_copper(channel(tmp_path, direct=True, slot=True), FAR_LINE)
    assert result["circuit"]["quality"]["reasons"] == ["reference_gap"]
    assert result["summary"]["reference_gaps"][0]["length_mm"] == pytest.approx(2)
    assert result["summary"]["windows_ok"] == 2
    assert "reference_margin" in result["excluded_reasons"]
