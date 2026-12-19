"""Signal taps, reference transfer and per-gap barrel inductance are separate outputs."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from jsonschema import Draft202012Validator
from pydantic import ValidationError

from pcbphys.cli import main
from pcbphys.contract import digest
from pcbphys.loops import compare, solve
from pcbphys.loops.evaluate import verify_result
from pcbphys.stream import Evaluator, Request, result_schema
from pcbphys.stream.result import RESULT as STREAM
from pcbphys.transition import RESULT, TransitionTask, screen

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/multilayer"


def job(name):
    return json.loads((EX / (name + ".json")).read_bytes())


def task(name="hop-6"):
    return job("transition-" + name)


def mutant(tmp_path, edit, name="hop-6"):
    t = task(name)
    path = EX / t["kicad"]["path"]
    text = path.read_text(encoding="utf8")
    after = edit(text)
    assert after != text
    (tmp_path / "mutant.kicad_pcb").write_text(after, encoding="utf8")
    t["kicad"]["path"] = "mutant.kicad_pcb"
    return screen(t, base_dir=tmp_path)


@pytest.mark.parametrize("variant", ["near", "far", "double"])
def test_end_to_end_has_no_residual_unconnected_copper(variant):
    r = screen(task("barrel-6-" + variant), base_dir=EX)
    assert r["status"] == "ok"
    assert r["metrics"] == {
        "count": 1,
        "stub_count": 0,
        "longest_stub_mm": 0.0,
        "max_nearest_return_mm": 3.0 if variant == "far" else 1.0,
    }
    marker = r["markers"][0]
    assert marker["layers"] == ["F.Cu", "B.Cu"] and not marker["stubs"]
    assert [p["reference_layer"] for p in marker["reference_probes"]] == ["In1.Cu", "In4.Cu"]
    assert len(marker["direct_returns"]) == (2 if variant == "double" else 1)
    assert all(
        d["distance_mm"] == r["metrics"]["max_nearest_return_mm"] for d in marker["direct_returns"]
    )


def test_middle_tap_has_both_upper_and_lower_residuals_and_one_shared_plane():
    r = screen(task(), base_dir=EX)
    assert r["metrics"] == {
        "count": 3,
        "stub_count": 4,
        "longest_stub_mm": 0.8375,
        "max_nearest_return_mm": 1.0,
    }
    marker = next(m for m in r["markers"] if m["at_mm"] == [125.0, 76.0])
    assert marker["layers"] == ["In1.Cu", "In3.Cu"]
    assert [p["reference_layer"] for p in marker["reference_probes"]] == [
        "F.Cu",
        "In2.Cu",
        "In2.Cu",
        "In4.Cu",
    ]
    assert [v["centre_span_mm"] for v in marker["stubs"]] == [0.195, 0.82]
    assert [v["to_outer_face_mm"] for v in marker["stubs"]] == [0.2125, 0.8375]
    assert marker["stubs"][0]["quarter_wave_cases_ghz"] == pytest.approx(
        [299.792458 / (4 * 0.2125 * np.sqrt(4.1))] * 2
    )
    low, high = marker["stubs"][1]["quarter_wave_cases_ghz"]
    assert 0 < low < high
    assert marker["direct_returns"][0]["at_mm"] == [125.0, 77.0]
    assert r["hardware_validation"] == "not_established"
    stamp = r.pop("result_sha256")
    assert stamp == digest(r)


def test_missing_er_does_not_fabricate_a_frequency(tmp_path):
    r = mutant(tmp_path, lambda s: s.replace("(epsilon_r 4.1)", ""))
    assert r["status"] == "ok"
    assert r["metrics"]["stub_count"] == 4
    assert all(v["quarter_wave_cases_ghz"] is None for m in r["markers"] for v in m["stubs"])


@pytest.mark.parametrize(
    ("name", "reason"), [("hop-6-mixed", "reference_net_change"), ("buried-6", "reference_unresolved")]
)
def test_missing_or_different_return_cannot_be_ranked(name, reason):
    r = screen(task(name), base_dir=EX)
    assert r["status"] == "abstain" and r["metrics"] is None
    assert r["quality"]["reasons"] == [reason]
    assert r["markers"][0]["stubs"] and r["markers"][0]["direct_returns"] == []
    if "mixed" in name:
        assert any(p["nets"] == ["VDD"] for p in r["markers"][0]["reference_probes"])
    wrong = {
        **r,
        "metrics": {
            "count": 3,
            "stub_count": 4,
            "longest_stub_mm": 0.8375,
            "max_nearest_return_mm": 1.0,
        },
    }
    with pytest.raises(ValidationError):
        RESULT.validate_python(wrong)


@pytest.mark.parametrize(
    ("edit", "reason"),
    [
        (lambda s: s.replace("(via ", "(via blind ", 1), "unsupported_conductor"),
        (lambda s: s.replace("(via ", "(via (backdrill 0.2) ", 1), "unsupported_conductor"),
        (lambda s: s.replace("(via ", "(via (remove_unused_layers yes) ", 1), "unsupported_conductor"),
        (
            lambda s: s.replace('(layers "F.Cu" "B.Cu")', '(layers "F.Cu" "In1.Cu")', 1),
            "unsupported_conductor",
        ),
        (lambda s: s.replace("(start 110 76)", "(start 110.1 76)", 1), "off_centre_contact"),
        (
            lambda s: (
                s[:-3]
                + '\n(segment (start 110 76) (end 110 75) (width 0.2) (layer "F.Cu") (net 1))\n)\n'
            ),
            "ambiguous_arms",
        ),
        (
            lambda s: "\n".join(
                line for line in s.splitlines() if not ("(via " in line and "(net 2)" in line)
            ),
            "no_direct_return",
        ),
    ],
)
def test_do_not_guess_unsupported_vias_or_signal_branches(tmp_path, edit, reason):
    r = mutant(tmp_path, edit)
    assert r["status"] == "abstain" and r["metrics"] is None
    assert reason in r["quality"]["reasons"]


def test_no_via_and_too_far_probe_are_refusals():
    t = task()
    t["kicad"]["probe_offset_mm"] = 2.0
    assert "probe_outside_arm" in screen(t, base_dir=EX)["quality"]["reasons"]
    t["kicad"].update(net="AGG", path="boards/surface-6.kicad_pcb")
    assert screen(t, base_dir=EX)["quality"]["reasons"] == ["no_signal_via"]
    t["kicad"]["net"] = "GND"
    with pytest.raises(ValidationError):
        screen(t, base_dir=EX)


@pytest.mark.parametrize(("i", "height"), [(1, 0.18), (2, 0.30), (3, 0.59)])
def test_local_section_value_ranking_and_current_sharing(i, height):
    values = []
    for variant in ["far", "near", "double"]:
        t = job(f"barrel-6-{variant}-{i}")
        r = solve(t, base_dir=EX)
        assert r["status"] == "ok"
        assert r["geometry"]["layers"] == [f"In{i}.Cu", f"In{i + 1}.Cu"]
        assert r["resolved"]["height_mm"] == height
        assert r["metrics"]["value_nh"] == pytest.approx(height * r["metrics"]["section_nh_per_mm"])
        shares = list(r["metrics"]["return_fractions"].values())
        assert shares == pytest.approx([0.5, 0.5] if variant == "double" else [1.0])
        values.append(r["metrics"]["value_nh"])
    assert values[0] > values[1] > values[2] > 0


@pytest.mark.parametrize(
    ("pair", "reason"),
    [
        (None, "ambiguous_reference_pair"),
        (["In1.Cu", "In3.Cu"], "reference_span"),
        (["B.Cu", "F.Cu"], "reference_span"),
        (["In3.Cu", "In2.Cu"], "reference_span"),
        (["In5.Cu", "In6.Cu"], "reference_span"),
    ],
)
def test_no_implicit_or_reversed_pair(pair, reason):
    t = job("barrel-6-near-2")
    t["geometry"]["reference_layers"] = pair
    r = solve(t, base_dir=EX)
    assert r["quality"]["reasons"] == [reason] and r["metrics"] is None


def test_comparing_different_reference_pairs_and_inconsistent_er_is_blocked():
    a = job("barrel-6-double-1")
    b = job("barrel-6-far-2")
    b["er"] = a["er"]
    assert solve(b, base_dir=EX)["quality"]["reasons"] == ["stackup_er"]
    cfg = {"format": "pcbphys.loop.compare/1", "margin_nh": 0.001}
    with pytest.raises(ValueError, match="reference_layers"):
        compare(a, b, cfg, base_dirs=(EX, EX))


def test_rehashing_a_different_layer_pair_does_not_validate_the_report():
    r = solve(job("barrel-6-near-2"), base_dir=EX)
    verify_result(r)
    r["geometry"]["layers"] = ["In1.Cu", "In2.Cu"]
    r["result_sha256"] = digest({k: v for k, v in r.items() if k != "result_sha256"})
    with pytest.raises(ValueError, match="selected reference layers"):
        verify_result(r)


@pytest.mark.parametrize(("name", "code"), [("hop-6", 0), ("hop-6-mixed", 3)])
def test_cli_and_schema_agree(tmp_path, name, code):
    path = EX / ("transition-" + name + ".json")
    target = tmp_path / "r.json"
    assert main(["transition", str(path), "-o", str(target)]) == code
    r = json.loads(target.read_bytes())
    assert r == screen(task(name), base_dir=EX)
    for key, schema, obj in (
        ("task", TransitionTask.model_json_schema(), task(name)),
        ("result", RESULT.json_schema(), r),
    ):
        Draft202012Validator.check_schema(schema)
        Draft202012Validator(schema).validate(obj)
        assert schema == json.loads((ROOT / f"docs/transition.{key}.schema.json").read_bytes())
        assert (
            main(["transition-schema", *(["--result"] if key == "result" else []), "-o", str(target)])
            == 0
        )
        assert schema == json.loads(target.read_bytes())


def test_screen_cache_tracks_board_and_rejects_external_paths(tmp_path):
    t = task()
    t["kicad"]["path"] = "input.kicad_pcb"
    path = tmp_path / t["kicad"]["path"]
    path.write_bytes((EX / "boards/hop-6.kicad_pcb").read_bytes())
    engine = Evaluator(tmp_path)
    req = {"id": "one", "task": t}
    first = engine.evaluate(req)
    assert engine.evaluate(req) == first and engine.hits == 1
    assert first["status"] == "ok"
    path.write_bytes((EX / "boards/hop-6-mixed.kicad_pcb").read_bytes())
    rejected = engine.evaluate(req)
    assert rejected["status"] == "abstain" and engine.misses == 2
    assert first["evaluation_sha256"] != rejected["evaluation_sha256"]
    for r in [first, rejected]:
        STREAM.validate_python(r)
        Draft202012Validator(result_schema()).validate(r)
    t["kicad"]["path"] = "../input.kicad_pcb"
    assert engine.evaluate(req)["status"] == "invalid"


def test_all_mixed_examples_have_declared_types():
    files = sorted(EX.glob("*.json"))
    assert len(files) >= 28
    for path in files:
        data = {"id": path.stem, "task": json.loads(path.read_bytes())}
        req = Request.model_validate(data)
        assert req.task.format == data["task"]["format"]
