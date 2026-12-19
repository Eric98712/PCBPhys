"""Tests of KiCad local window selection, independent of installed KiCad bindings."""

from copy import deepcopy
from pathlib import Path

import pytest
from tools import line_windows as adapter

from pcbphys.contract import decode, digest
from pcbphys.stackup import inspect_board
from pcbphys.stream import Evaluator

BOARD = Path(__file__).resolve().parents[1] / "examples/multilayer/boards/buried-6.kicad_pcb"
FIXED = {"layer": "In2.Cu", "side_er": 3.7, "nets": ["AGG", "VIC"], "inset": 3.0}


def nm(*point):
    return [round(x * adapter.SCALE) for x in point]


def box(x1, y1, x2, y2):
    return [[nm(x1, y1), nm(x1, y2), nm(x2, y2), nm(x2, y1)]]


def mock_read():
    stack = inspect_board(BOARD)
    layers = [r["id"] for r in stack["layers"]]
    plane = [box(0, 0, 62, 21)]
    fills = {ly: {"ground": [], "all_copper": []} for ly in layers}
    for ref in ("In1.Cu", "In3.Cu"):
        fills[ref] = {"ground": deepcopy(plane), "all_copper": deepcopy(plane)}
    fills["In2.Cu"]["all_copper"] = [box(3, 9.88, 59, 10.12), box(3, 10.88, 59, 11.12)]
    raw = {
        "format": "pcbphys.native-window/1",
        "native": "fixture",
        "board_sha256": stack["board_sha256"],
        "layers": layers,
        "reference": "GND",
        "thickness_nm": 1_600_000,
        "arc_error_nm": 5000,
        "outline": plane,
        "tracks": [
            {
                "uuid": "a",
                "layer": "In2.Cu",
                "net": "AGG",
                "width": 240000,
                "a": nm(59, 10),
                "b": nm(3, 10),
            },
            {
                "uuid": "b",
                "layer": "In2.Cu",
                "net": "VIC",
                "width": 240000,
                "a": nm(3, 11),
                "b": nm(59, 11),
            },
        ],
        "blocked": [[None, nm(0.7, 0.7, 1.3, 1.3)]],
        "returns": [{"uuid": "g1", "xy": nm(1, 1), "radius": 300000}],
        "saved": fills,
        "refilled": deepcopy(fills),
    }
    return raw, stack, {".kicad_pcb": stack["board_sha256"]}


def test_fixed_window_replays_with_explicit_stack_and_limited_scope():
    raw, stack, files = mock_read()
    result = adapter.evaluate(raw, stack, files, **FIXED)
    assert result["selection"] == "fixed_inset" and not result["whole_route_evaluated"]
    assert result["eligible"] == result["evaluated"] == result["accepted"] == 1
    (row,) = result["windows"]
    assert row["reference_layers"] == ["In1.Cu", "In3.Cu"] and row["reference_via"] == "g1"
    assert row["ports"][0]["start_mm"] == [6, 10] and row["ports"][1]["end_mm"] == [56, 11]
    assert row["length_mm"] == 50.0 and row["gap_mm"] == 0.76 and row["excluded_ends_mm"] == [3.0, 3.0]
    assert row["z_quasistatic_ohm"] == pytest.approx([43.77391112, 43.45437015], rel=1e-6)
    (record,) = adapter.task_lines(result).splitlines()
    task = decode(record)
    assert task["task"] == row["task"] and "kicad" not in task["task"]
    assert task["id"] == f"local-{result['result_sha256'][:16]}-1"
    assert Evaluator().evaluate(record)["metrics"] == row["metrics"]
    assert result["result_sha256"] == digest({k: v for k, v in result.items() if k != "result_sha256"})


def test_native_font_fallback_retained_only_for_nonphysical_text():
    raw, stack, files = mock_read()
    note = "Font 'Example Mono' not found; substituting 'Courier New Bold'."
    raw.update(native_messages=[note], has_physical_text=False)
    got = adapter.evaluate(raw, stack, files, **FIXED)
    assert got["accepted"] == 1
    assert got["provenance"]["native_messages"] == [note]
    assert got["provenance"]["has_physical_text"] is False
    for physical in (True, None, 0, "no"):
        raw["has_physical_text"] = physical
        with pytest.raises(ValueError, match="Unresolved KiCad diagnostic"):
            adapter.evaluate(raw, stack, files, **FIXED)


@pytest.mark.parametrize("stop", [None, 1e9])
def test_local_unequal_pair_exposes_both_widths_and_optional_four_port_response(stop):
    raw, stack, files = mock_read()
    raw["tracks"][0]["width"] = 400000
    for state in ("saved", "refilled"):
        raw[state]["In2.Cu"]["all_copper"][0] = box(3, 9.8, 59, 10.2)
    data = adapter.evaluate(raw, stack, files, mode="coupling", stop_hz=stop, **FIXED)
    assert data["format"] == "pcbphys.native-coupling.result/1" and not data["whole_route_evaluated"]
    assert data["accepted"] == data["evaluated"] == 1
    (row,) = data["windows"]
    assert row["widths_mm"] == [0.4, 0.24] and row["gap_mm"] == 0.68
    assert row["local_interval"]["widths_mm"] == row["widths_mm"]
    assert [p["uuid"] for p in row["ports"]] == ["a", "b"]
    assert (row["metrics"]["next"] is None) == (stop is None)
    assert ("reference_ohm" in row["task"]) == (stop is not None)
    (record,) = adapter.task_lines(data).splitlines()
    assert Evaluator().evaluate(record)["metrics"] == row["metrics"]
    assert not adapter.evaluate(raw, stack, files, mode="pair", **FIXED)["windows"]


def test_local_coupling_cannot_rescue_blocked_reference():
    raw, stack, files = mock_read()
    raw["refilled"]["In3.Cu"]["ground"] = []
    result = adapter.evaluate(raw, stack, files, mode="coupling", **FIXED)
    assert not result["accepted"] and result["status"] == "abstain"
    assert result["blocked_examples"][0]["affected_layer"] == "In3.Cu"
    assert adapter.task_lines(result) == b""


@pytest.mark.parametrize("notes", [None, {}, [" "], ["Unresolved layer"], [1], ["Font 'x' not found"]])
def test_native_unclassified_diagnostics_are_not_silently_dropped(notes):
    raw, stack, files = mock_read()
    raw.update(native_messages=notes, has_physical_text=False)
    with pytest.raises(ValueError, match="KiCad diagnostic"):
        adapter.evaluate(raw, stack, files, **FIXED)


@pytest.mark.parametrize("state", ["saved", "refilled"])
@pytest.mark.parametrize("ref", ["In1.Cu", "In3.Cu"])
@pytest.mark.parametrize("kind", ["ground", "all_copper"])
def test_gap_abstains_for_fixed_but_retains_scope_of_clear_subwindow(state, ref, kind):
    raw, stack, files = mock_read()
    raw[state][ref][kind] = [box(0, 0, 24, 21), box(26, 0, 62, 21)]
    # Link each side independently, so disconnection across the cut cannot
    # eliminate the local window on its own.
    raw["returns"].append({"uuid": "g2", "xy": nm(60, 1), "radius": 300000})
    result = adapter.evaluate(raw, stack, files, **FIXED)
    assert result["status"] == "abstain" and result["blocked_candidates"] == {
        state + "_reference_gap": 1
    }
    assert not result["windows"] and not adapter.task_lines(result)
    (blocked,) = result["blocked_examples"]
    assert blocked["reason"] == state + "_reference_gap" and blocked["affected_layer"] == ref
    assert blocked["uuids"] == ["a", "b"] and 24 <= blocked["witness_mm"][0] <= 26
    auto = adapter.evaluate(raw, stack, files, **{**FIXED, "inset": None})
    assert auto["selection"] == "longest_clear_subwindow" and not auto["whole_route_evaluated"]
    (row,) = auto["windows"]
    assert row["ports"][0]["start_mm"][0] >= 26 + row["guard_mm"]
    assert row["excluded_ends_mm"][0] > 23 and row["reference_via"] == "g2"
    assert sum(row["excluded_ends_mm"]) + row["length_mm"] == pytest.approx(row["common_overlap_mm"])


@pytest.mark.parametrize("state", ["saved", "refilled"])
@pytest.mark.parametrize(
    "case", ["missing_trace", "neighbour", "unlinked_or_fragmented_reference", "reference_gap"]
)
def test_native_geometry_changes_are_not_ignored(state, case):
    raw, stack, files = mock_read()
    if case == "missing_trace":
        raw[state]["In2.Cu"]["all_copper"].pop()
    elif case == "neighbour":
        raw[state]["In2.Cu"]["all_copper"].append(box(31, 10.4, 32, 10.5))
    elif case == "reference_gap":
        raw[state]["In3.Cu"]["ground"] = []
    else:
        raw[state]["In1.Cu"]["ground"] = [box(2, 0, 62, 21)]
    r = adapter.evaluate(raw, stack, files, **FIXED)
    assert r["status"] == "abstain" and r["accepted"] == 0
    assert any(k.endswith(case) for k in r["blocked_candidates"])


@pytest.mark.parametrize(
    "kind", ["hole", "pad", "reference", "unlinked", "branch", "plane_track", "edge"]
)
def test_guard_must_be_clear(kind):
    raw, stack, files = mock_read()
    if kind in {"pad", "hole", "reference"}:
        ly = {"pad": "In2.Cu", "hole": None, "reference": "In1.Cu"}[kind]
        raw["blocked"].append([ly, nm(40, 11.6, 41, 11.7)])
    elif kind == "unlinked":
        raw["returns"] = []
    elif kind in {"branch", "plane_track"}:
        layer = "In2.Cu" if kind == "branch" else "In3.Cu"
        raw["tracks"].append(
            {
                "uuid": "c",
                "layer": layer,
                "net": "VDD",
                "a": nm(32, 10),
                "b": nm(33, 18),
                "width": 200000,
            }
        )
    else:
        raw["outline"] = [box(0, 0, 62, 12)]
    assert adapter.evaluate(raw, stack, files, **FIXED)["status"] == "abstain"


@pytest.mark.parametrize(
    "change,reason",
    [
        ({"side_er": None}, "unknown_side_dielectric"),
        ({"inset": 1.4}, "invalid_fixed_window"),
        ({"inset": 29}, "invalid_fixed_window"),
        ({"nets": ["missing"]}, "no_matching_straight_tracks"),
        ({"nets": [], "uuids": ["x", "b"]}, "no_matching_straight_tracks"),
        ({"minimum": 61}, "no_matching_straight_tracks"),
        ({"nets": ["AGG"]}, "obstacle"),
    ],
)
def test_unresolved_requests_are_not_automatically_replaced(change, reason):
    r = adapter.evaluate(*mock_read(), **{**FIXED, **change})
    assert r["status"] == "abstain" and reason in r["blocked_candidates"]


@pytest.mark.parametrize(
    "opts",
    [
        {"layer": "In8.Cu"},
        {"nets": ["AGG", "AGG"]},
        {"nets": ["GND"]},
        {"nets": [""]},
        {"uuids": ["a", "a"]},
        {"nets": ["AGG"], "uuids": ["a"]},
        {"mode": "single", "nets": ["AGG", "VIC"]},
        {"mode": "pair", "nets": ["AGG"]},
        {"minimum": float("nan")},
        {"inset": float("inf")},
        {"inset": 0},
        {"side_er": 3.7},
        {"layer": "B.Cu", "side_er": 4},
        {"limit": 0},
        {"stop_hz": float("inf")},
    ],
)
def test_invalid_filters(opts):
    with pytest.raises(ValueError):
        adapter.evaluate(*mock_read(), **opts)


@pytest.mark.parametrize(
    "key", ["board_sha256", "layers", "thickness_nm", "arc_error_nm", "tracks", "outline", "format"]
)
def test_snapshot_mismatch_is_an_input_failure(key):
    raw, stack, files = mock_read()
    if key == "layers":
        raw["layers"].reverse()
    elif key == "tracks":
        raw["tracks"] *= 2
    else:
        raw[key] = {
            "board_sha256": "0" * 64,
            "thickness_nm": 1590000,
            "arc_error_nm": 300000,
            "outline": [],
            "format": "other",
        }[key]
    with pytest.raises(ValueError):
        adapter.evaluate(raw, stack, files, **FIXED)


def test_two_uuid_order_and_wrong_width():
    raw, stack, files = mock_read()
    opts = {**FIXED, "nets": [], "uuids": ["b", "a"]}
    row = adapter.evaluate(raw, stack, files, **opts)["windows"][0]
    assert [p["net"] for p in row["ports"]] == ["VIC", "AGG"]
    raw["tracks"][1]["width"] += 100
    r = adapter.evaluate(raw, stack, files, **opts)
    assert r["blocked_candidates"] == {"not_parallel_equal_width": 1}


def test_air_and_bottom_mirroring_with_one_reference():
    raw, stack, files = mock_read()
    for state in ("saved", "refilled"):
        raw[state]["B.Cu"] = {"ground": [], "all_copper": [box(3, 9.88, 59, 10.12)]}
        raw[state]["In4.Cu"] = raw[state]["In3.Cu"]
    raw["tracks"] = raw["tracks"][:1]
    raw["tracks"][0]["layer"] = "B.Cu"
    raw["returns"] = []
    r = adapter.evaluate(raw, stack, files, layer="B.Cu", nets=["AGG"])
    assert r["status"] == "ok"
    row = r["windows"][0]
    assert row["reference_layers"] == ["In4.Cu"] and row["reference_via"] is None
    assert row["stackup"]["kind"] == "microstrip" and row["stackup"]["height_mm"] == 0.16
    assert row["gap_mm"] is None and row["differential_ohm"] is None


def test_cli_protects_outputs_and_does_not_export_rejections(tmp_path, monkeypatch):
    monkeypatch.setattr(adapter, "capture", lambda *args: mock_read())
    base = [
        "example.kicad_pcb",
        "--kicad-python",
        "KiCad",
        "--reference",
        "GND",
        "--layer",
        "In2.Cu",
        "--net",
        "AGG",
        "--net",
        "VIC",
        "--inset-mm",
        "3",
    ]
    report = tmp_path / "data.json"
    lines = tmp_path / "local.jsonl"
    assert adapter.main([*base, "-o", str(report), "--tasks-out", str(lines)]) == 3
    assert decode(report.read_bytes())["status"] == "abstain" and not lines.exists()
    assert adapter.main([*base, "-o", str(report)]) == 2
    assert adapter.main([*base, "-o", str(lines)]) == 2
    report = tmp_path / "new.json"
    assert adapter.main([*base, "-o", str(report), "--tasks-out", str(lines), "--side-er", "3.7"]) == 0
    original = lines.read_bytes()
    assert original == adapter.task_lines(decode(report.read_bytes()))
    assert adapter.main([*base, "--tasks-out", str(lines)]) == 2
    assert lines.read_bytes() == original


@pytest.mark.parametrize("path", sorted(BOARD.parent.glob("*.kicad_pcb")), ids=lambda p: p.stem)
def test_compact_top_level_scan_matches_full_reader(path):
    assert adapter._stack_only(path) == inspect_board(path)


@pytest.mark.parametrize(
    "extra",
    [
        b'(property "setup" "(setup (stackup)) (layers) (general)")',
        b"(stuff (setup (stackup)) (general (thickness 8)) (layers))",
        b'(text "quoted \\" () ; ")',
        b'(text "abc\\\\")',
        b"; (general (thickness 8))\n",
    ],
)
def test_embedded_parentheses_quotes_and_comments_cannot_override_top_level(tmp_path, extra):
    file = tmp_path / "quoted.kicad_pcb"
    file.write_bytes(b"\xef\xbb\xbf" + BOARD.read_bytes().rstrip()[:-1] + b"\n" + extra + b"\n)")
    assert adapter._stack_only(file) == inspect_board(file)


@pytest.mark.parametrize(
    "tail", [b"", b"(setup (stackup)))", b"(general (thickness 1.6)))", b") (kicad_pcb)"]
)
def test_compact_scan_refuses_bad_top_level(tmp_path, tail):
    file = tmp_path / "invalid.kicad_pcb"
    file.write_bytes(BOARD.read_bytes().rstrip()[:-1] + tail)
    with pytest.raises(ValueError):
        adapter._stack_only(file)


@pytest.mark.parametrize("inset", [None, 3.0])
def test_early_rejection_is_conservative(inset):
    import random

    rng = random.Random(817)
    raw, stack, _ = mock_read()
    for number in range(45):
        raw["blocked"] = [[None, nm(0.7, 0.7, 1.3, 1.3)]]
        raw["tracks"] = raw["tracks"][:2]
        for i in range(1 + number % 17):
            x, y = rng.uniform(0, 62), rng.uniform(7, 14)
            raw["blocked"].append([None, nm(x, y, x + 0.4, y + 0.4)])
            raw["tracks"].append(
                {
                    "uuid": str(i),
                    "net": "N",
                    "layer": "In2.Cu",
                    "a": nm(x, y),
                    "b": nm(x + rng.uniform(-20, 20), rng.uniform(5, 16)),
                    "width": 200000,
                }
            )
        index = adapter.WindowIndex(raw, stack)
        refs, field = index._stack("In2.Cu", 3.7)
        args = index.tracks[:2], refs, field, 2.0, inset
        # Detailed witness generation disables the cheap centreline filter.
        assert index.select(*args) == index.select(*args, detail={})


def test_omitted_launch_cannot_mask_or_move_a_fixed_window_defect():
    raw, stack, files = mock_read()
    raw["blocked"] += [["In2.Cu", nm(3, 10, 3.4, 10.3)], ["In1.Cu", nm(58.5, 10, 59, 10.5)]]
    assert adapter.evaluate(raw, stack, files, **FIXED)["status"] == "ok"
    raw["blocked"].append(["In3.Cu", nm(22, 9, 23, 10.5)])
    (example,) = adapter.evaluate(raw, stack, files, **FIXED)["blocked_examples"]
    assert example["affected_layer"] == "In3.Cu" and example["reason"] == "reference_obstructed"
    assert 22 <= example["witness_mm"][0] <= 23
