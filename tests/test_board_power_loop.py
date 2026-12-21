"""Four-layer commutation path and matched local coupling on a saved KiCad snapshot."""

from pathlib import Path

import jsonschema
import pytest
from pydantic import ValidationError
from route_coupons import coupon

from pcbphys import board
from pcbphys.board.report import render_html
from pcbphys.contract import digest


def _buck(tmp_path, length=4, *, slot=False, gap=0.16, layers=4):
    x = 25 - length
    job = coupon(
        tmp_path,
        layers,
        [
            ("VIN", "F.Cu", [(x, 15), (25, 15)]),
            ("PGND", "F.Cu", [(x, 17), (25, 17)]),
            ("SW", "F.Cu", [(25, 10), (14, 10), (5, 10)]),
            ("FB", "F.Cu", [(8, 10.24 + gap), (22, 10.24 + gap)]),
            ("ADC", "F.Cu", [(7, 24), (21, 24)]),
            ("OTHER", "F.Cu", [(7, 24.4), (21, 24.4)]),
        ],
        slot=slot,
    )
    path = Path(job["project"])
    pads = f"""
    (footprint "C_0805" (layer "F.Cu") (at {x} 16)
        (property "Reference" "CIN") (property "Value" "10uF")
        (pad "1" smd rect (at 0 -1) (size 1 0.8) (layers "F.Cu") (net 2))
        (pad "2" smd rect (at 0 1) (size 1 0.8) (layers "F.Cu") (net 3)))
    (footprint "Buck" (layer "F.Cu") (at 25 16) (property "Reference" "U1")
        (pad "1" smd rect (at 0 -1) (size 1 0.8) (layers "F.Cu") (net 2))
        (pad "2" smd rect (at 0 1) (size 1 0.8) (layers "F.Cu") (net 3))
        (pad "3" smd rect (at 0 -6) (size 1 0.8) (layers "F.Cu") (net 4)))
    (footprint "Inductor" (layer "F.Cu") (at 5 10) (property "Reference" "L1")
        (pad "1" smd rect (at 0 0) (size 1 0.8) (layers "F.Cu") (net 4)))"""
    raw = path.read_text(encoding="utf8").rstrip()[:-1].replace("(width 0.24)", "(width 0.6)", 2)
    path.write_text(raw + pads + ")", encoding="utf8")
    job["analyses"] = {
        "buck": {
            "kind": "power_loop",
            "contacts": [{"id": p, "pad_id": p} for p in ("CIN.1", "U1.1", "U1.2", "CIN.2")],
            "ports": [
                {"id": "feed", "positive": "CIN.1", "negative": "U1.1"},
                {"id": "return", "positive": "U1.2", "negative": "CIN.2"},
            ],
            "plating_um": 25,
            "max_loop_nh": 8,
            "switch_node": "SW",
            "sensitive_nets": ["FB", "ADC"],
            "sweep": {"stop_hz": 900e6, "points": 51},
        }
    }
    return job


def test_directed_loop_and_budget(tmp_path):
    compact = _buck(tmp_path)
    jsonschema.validate(compact, board.schema_for("request"))
    small = board.solve(compact)
    large = board.solve(_buck(tmp_path, length=18))
    for report, verdict in ((small, "pass"), (large, "fail")):
        row = report["analyses"]["buck"]
        assert row["status"] == "ok", (row["reasons"], row["detail"])
        assert row["verdict"] == verdict
        r = row["result"]
        assert r["provenance"]["scope"] == "pcb_copper_only"
        assert "MOSFET" in r["provenance"]["excluded_parasitics"]
        assert report["provenance"]["power_loop"]["buck"]["scope"] == "pcb_copper_only"
        assert r["result_sha256"] == digest({k: v for k, v in r.items() if k != "result_sha256"})
        assert r["port_order"] == ["feed", "return"]
        a, b = r["partial_nh"]
        assert a[1] < 0 and r["mutual_sum_nh"] == pytest.approx(2 * a[1], rel=0.01)
        assert r["loop_nh"] == pytest.approx(a[0] + b[1] + 2 * a[1], rel=0.01)
        assert r["dc_resistance_ohm"] > 0
        assert row["checks"][0]["metric"] == "loop_nh"
        jsonschema.validate(report, board.schema_for("result"))
    s, l = (b["analyses"]["buck"]["result"] for b in (small, large))
    assert l["loop_nh"] > 3 * s["loop_nh"]
    assert l["dc_resistance_ohm"] > 3 * s["dc_resistance_ohm"]
    # Ideal full-width lands leave two straight copper strips between pad edges.
    for r, length in ((s, 4), (l, 18)):
        expected = 1.724e-8 * 2 * (length - 1) / (0.6 * 35e-6)
        assert r["dc_resistance_ohm"] == pytest.approx(expected, rel=0.02)
    assert not any(a["category"] == "power_loop" for a in small["recommendations"])
    (fix,) = [a for a in large["recommendations"] if a["category"] == "power_loop"]
    assert fix["severity"] == "error" and set(fix["target_nets"]) == {"VIN", "PGND"}
    assert fix["at_mm"] == pytest.approx([7, 15])
    assert "输入电容" in fix["action"] and "热回路" in render_html(large)


def test_sw_is_the_only_aggressor_and_budget_is_optional(tmp_path):
    job = _buck(tmp_path)
    req = job["analyses"]["buck"]
    req.pop("max_loop_nh")
    req.update(max_windows=1)
    report = board.solve(job)
    assert report["verdict"] == "not_evaluated"
    screen = report["analyses"]["buck"]["result"]["crosstalk"]
    (seg,) = screen["segments"]
    assert screen["nearest_by_net"] == {"FB": seg["id"], "ADC": None}
    assert seg["net"] == "FB" and seg["aggressor"]["net"] == "SW"
    assert seg["gap_mm"] == pytest.approx(0.16) and seg["length_mm"] == pytest.approx(14)
    assert seg["peak_abs"] == max(seg["next"]["peak_abs"], seg["fext"]["peak_abs"]) > 0
    assert seg["start_mm"] == pytest.approx([8, 10.4])
    assert seg["aggressor"]["end_mm"] == pytest.approx([22, 10])
    (fix,) = report["recommendations"]
    assert fix["category"] == "crosstalk" and fix["target_nets"] == ["SW", "FB"]
    assert fix["evidence"]["gap_mm"] == seg["gap_mm"]
    assert "净距" in fix["action"] and "SW" in render_html(report)
    wider = board.solve(_buck(tmp_path, gap=0.8))
    far = wider["analyses"]["buck"]["result"]["crosstalk"]["segments"][0]
    assert far["peak_abs"] < 0.5 * seg["peak_abs"]


def test_limits_near_mesh_change_are_inconclusive(tmp_path):
    job = _buck(tmp_path)
    req = job["analyses"]["buck"]
    req.pop("switch_node")
    req.pop("sensitive_nets")
    req.update(max_loop_nh=2.6, absolute_tolerance_nh=0.05)
    result = board.solve(board.with_auto_mesh(job, max_nodes=250000))
    row = result["analyses"]["buck"]
    assert row["status"] == "ok" and row["verdict"] == "inconclusive"
    assert "crosstalk" not in row["result"] and not row["markers"]
    (review,) = result["recommendations"]
    assert review["severity"] == "info" and review["category"] == "resolution"


@pytest.mark.parametrize("start", [9, 11])
def test_closest_sw_gap_gets_the_first_window_on_six_layers(tmp_path, start):
    job = _buck(tmp_path, layers=6)
    path = Path(job["project"])
    raw = path.read_text(encoding="utf8")
    # On the opposite side of SW the ADC overlap is shorter and closer than FB.
    # One case ends exactly at the SW splice. The other straddles it.
    path.write_text(
        raw.replace("(start 7 24) (end 21 24)", f"(start {start} 9.66) (end {start + 5} 9.66)"),
        encoding="utf8",
    )
    job["analyses"]["buck"]["max_windows"] = 1
    row = board.solve(job)["analyses"]["buck"]
    assert row["reasons"] == ["window_budget_exceeded"]
    screen = row["result"]["crosstalk"]
    (closest,) = screen["segments"]
    assert closest["net"] == "ADC" and closest["gap_mm"] == pytest.approx(0.10)
    assert closest["length_mm"] == pytest.approx(5)
    assert screen["excluded"][0]["net"] == "FB"


@pytest.mark.parametrize("case", ["stack", "disconnected", "mesh"])
def test_no_values_for_invalid_or_unresolved_physical_loop(tmp_path, case):
    job = _buck(tmp_path)
    req = job["analyses"]["buck"]
    if case == "stack":
        path = Path(job["project"])
        path.write_text(path.read_text(encoding="utf8").replace("(thickness 1.14)", ""), encoding="utf8")
    elif case == "disconnected":
        req["ports"][0]["negative"] = "U1.2"
        req["ports"][1]["positive"] = "U1.1"
    else:
        req["settings"] = {"levels": 1}
    report = board.solve(job)
    row = report["analyses"]["buck"]
    assert row["status"] == "abstain" and row["verdict"] == "inconclusive"
    assert not row["checks"] and "loop_nh" not in (row["result"] or {})
    assert row["markers"][0]["at_mm"] == pytest.approx([21, 15])
    assert row["markers"][0]["location_role"] == "loop_observation_pads"
    assert row["reasons"][0] in render_html(report)


def test_exclusions_have_coordinates_and_never_claim_zero_coupling(tmp_path):
    job = _buck(tmp_path, slot=True)
    row = board.solve(job)["analyses"]["buck"]
    assert row["status"] == "abstain" and row["verdict"] == "inconclusive"
    blocked = next(m for m in row["markers"] if m["reason"] == "reference_margin")
    assert blocked["start_mm"][0] < 10 and blocked["end_mm"][0] > 12
    assert "peak_abs" not in blocked and blocked["affected_layers"] == ["In1.Cu"]
    assert row["result"]["crosstalk"]["status"] == "partial"
    job["analyses"]["buck"]["clearance_mm"] = 0.5
    row = board.solve(job)["analyses"]["buck"]
    assert "insufficient_reference_clearance" in row["reasons"]
    assert not row["result"]["crosstalk"]["segments"]


def test_missing_victim_does_not_hide_another_solved_interval(tmp_path):
    job = _buck(tmp_path)
    job["analyses"]["buck"]["sensitive_nets"] = ["VREF", "FB"]
    row = board.solve(job)["analyses"]["buck"]
    assert row["status"] == "abstain"
    assert row["markers"][0]["reason"] == "missing_line" and row["markers"][0]["net"] == "VREF"
    assert row["result"]["crosstalk"]["segments"][0]["net"] == "FB"


@pytest.mark.parametrize(
    "update",
    [
        {"switch_node": "FB"},
        {"sensitive_nets": ["FB", "FB"]},
        {"plating_um": None},
        {"sweep": {"stop_hz": 1.1e9, "points": 51}},
        {"max_loop_nh": -1},
    ],
)
def test_reject_invalid_loop_requests(tmp_path, update):
    job = _buck(tmp_path)
    job["analyses"]["buck"].update(update)
    with pytest.raises(ValidationError):
        board.BoardTask.model_validate(job)
