"""Versioned CLI/Python contract and abstention tests."""

from pathlib import Path

import jsonschema
import pytest
from pydantic import ValidationError

from pcbphys.cli import main
from pcbphys.contract import decode, digest
from pcbphys.loops import solve, solve_file
from pcbphys.loops.evaluate import _slot_level, clear_cache, verify_result
from pcbphys.loops.schema import BatchSpec, CompareSpec, LoopJob, schema_for
from pcbphys.loops.variants import batch, compare

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/loop"


def raw(name):
    return decode((EX / (name + ".json")).read_bytes())


@pytest.mark.parametrize("category", ["task", "result", "batch", "compare", "observe"])
def test_contract_files(category):
    schema = schema_for(category)
    jsonschema.Draft202012Validator.check_schema(schema)
    assert schema == decode((ROOT / f"docs/loop.{category}.schema.json").read_bytes())
    validator = jsonschema.Draft202012Validator(schema)
    for p in sorted(EX.glob("*.json")):
        data = decode(p.read_bytes())
        key = {
            "pcbphys.loop/1": "task",
            "pcbphys.loop.batch/1": "batch",
            "pcbphys.loop.compare/1": "compare",
            "pcbphys.loop.observe/1": "observe",
        }[data["format"]]
        if key == category:
            validator.validate(data)
        elif key == "task" and category == "result":
            report = solve_file(p)
            validator.validate(report)
            verify_result(report, accepted=report["status"] == "ok")


@pytest.mark.parametrize(
    "field,value",
    [
        ("format", "pcbphys.si/1"),
        ("name", " blank"),
        ("source", ""),
        ("reference_ohm", True),
        ("reference_ohm", "50"),
        ("test_frequency_hz", 0),
        ("test_frequency_hz", float("nan")),
        ("er", 0.9),
        ("settings", {"slot_order": 11}),
        ("settings", {"relative_change": 0.06}),
        ("settings", {"via_order": 4}),
        ("typo", 1),
        (
            "geometry",
            {
                "kind": "via_board",
                "net": "GND",
                "reference_net": "SIG",
                "path": "a",
                "drill_basis": "finished",
            },
        ),
        (
            "geometry",
            {"kind": "via_board", "net": "A", "reference_net": "A", "path": "a", "drill_basis": "tool"},
        ),
        (
            "geometry",
            {
                "kind": "via_board",
                "net": "S",
                "reference_net": "A",
                "path": "a",
                "drill_basis": "tool",
                "plating_um": 20,
            },
        ),
    ],
)
def test_invalid_settings(field, value):
    with pytest.raises(ValidationError):
        LoopJob.model_validate({**raw("slot"), field: value})


@pytest.mark.parametrize("mode", ["duplicate", "overlap", "aperture", "unknown"])
def test_invalid_wire_inputs(mode):
    data = raw("via-ring")
    g = data["geometry"]
    if mode == "duplicate":
        g["returns"][0]["id"] = g["signal"]["id"]
    if mode == "overlap":
        g["returns"][0]["x_mm"] = 0.32
    if mode == "aperture":
        g["antipad_radius_mm"] = 0.15
    if mode == "unknown":
        g["returns"][0]["free_current"] = 0.15
    with pytest.raises(ValidationError):
        solve(data)


@pytest.mark.parametrize(
    "key,reason",
    [
        ("slot-open", "open_or_split_plane"),
        ("slot-hf", "electrically_large"),
        ("via-missing", "no_return_conductor"),
    ],
)
def test_no_reward_or_fields_on_failure(key, reason):
    r = solve(raw(key), fields=True)
    assert r["quality"]["reasons"] == [reason]
    assert r["metrics"] is None and r["fields"] is None
    with pytest.raises(ValueError):
        verify_result(r)


def test_quality_gates_not_just_geometry():
    task = raw("slot")
    task["settings"] = {"relative_change": 1e-6, "fraction_change": 1e-7}
    result = solve(task, base_dir=EX)
    assert result["status"] == "abstain"
    assert {"inductance_change", "current_split_change", "uniform_window_sensitivity"} <= set(
        result["quality"]["reasons"]
    )
    assert result["quality"]["coordinates_mm"] == [125.0, 76.0]
    task = raw("via-ring")
    task["geometry"]["returns"] = task["geometry"]["returns"][:1]
    task["geometry"]["antipad_radius_mm"] = None
    task["geometry"]["returns"][0]["x_mm"] = 0.37
    task["settings"] = {"via_order": 6}
    result = solve(task)
    assert result["status"] == "abstain"
    assert "barrel_source_surface" in result["quality"]["reasons"]


def test_cache_key_and_result_separation():
    clear_cache()
    p = raw("slot-offset")
    before = solve(p)
    m = before["metrics"]["value_nh"]
    records = _slot_level.cache_info()
    assert records.misses == 3
    before["metrics"]["value_nh"] = 0.0
    with pytest.raises(ValueError, match="hash"):
        verify_result(before)
    after = solve({**p, "test_frequency_hz": 2e8})
    assert _slot_level.cache_info().hits >= 3
    assert after["metrics"]["value_nh"] == m
    assert (
        after["metrics"]["sensitivity"]["reactance_ohm"]
        == 2 * before["metrics"]["sensitivity"]["reactance_ohm"]
    )
    p["geometry"]["aperture"]["offset_mm"] = 0
    assert solve(p)["metrics"]["value_nh"] > m
    assert _slot_level.cache_info().misses > records.misses


def test_batch_keeps_partial_coverage_and_order():
    spec = BatchSpec.model_validate(raw("batch"))
    p = [decode((EX / v.path).read_bytes()) for v in spec.cases]
    r = batch(p, spec, base_dirs=[EX] * len(p))
    assert r["status"] == "abstain" and r["coverage"] == 0.75 and r["accepted"] == 9
    assert [v["id"] for v in r["rows"]] == [v.id for v in spec.cases]
    assert all(row["metrics"] is None for row in r["rows"][-3:])
    assert r["rows"][0]["result_sha256"] == solve_file(EX / spec.cases[0].path)["result_sha256"]
    assert r["result_sha256"] == digest({k: v for k, v in r.items() if k != "result_sha256"})
    with pytest.raises(ValueError):
        batch(p[:-1], spec)
    with pytest.raises(ValidationError):
        BatchSpec.model_validate({**raw("batch"), "cases": [raw("batch")["cases"][0]] * 2})


@pytest.mark.parametrize(
    "a,b,spec,expected",
    [
        ("via-far", "via-near", "via-compare", "right_lower"),
        ("via-double", "via-near", "via-add", "left_lower"),
        ("via-near", "via-double", "via-uncertain", "abstain"),
        ("slot", "slot-short", "slot-compare", "right_lower"),
        ("slot", "slot", "slot-compare", "equivalent"),
        ("slot", "slot-open", "slot-compare", "abstain"),
        ("slot-solid", "slot", "slot-compare", "left_lower"),
    ],
)
def test_like_for_like(a, b, spec, expected):
    r = compare(raw(a), raw(b), raw(spec), base_dirs=(EX, EX))
    assert r["decision"] == expected
    assert r["status"] == ("abstain" if expected == "abstain" else "ok")
    assert len(r["rows"]) == 1 + len(raw(spec)["scenarios"])
    if spec == "via-uncertain":
        assert r["reason"] == "source_boundary_sensitivity"
        assert r["rows"][0]["primary"]["decision"] == "right_lower"
        assert r["rows"][0]["alternative_aperture_source"]["decision"] == "equivalent"


def test_changed_scenario_margin_and_missing_model_are_unrankable():
    s = raw("slot-compare")
    r = compare(raw("slot"), raw("slot-short"), {**s, "margin_nh": 0.752}, base_dirs=(EX, EX))
    assert r["status"] == "abstain"
    assert any(row["decision"] == "abstain" for row in r["rows"])
    v = raw("via-compare")
    v["scenarios"] = [{"id": "oversized", "radius_scale": 2.0}]
    r = compare(raw("via-far"), raw("via-near"), v, base_dirs=(EX, EX))
    assert r["reason"] == "scenario_sensitivity"
    assert r["rows"][1]["left"]["quality"]["reasons"] == ["scaled_land"]


def test_forbid_mixed_targets_and_invalid_scenarios():
    s = raw("slot-compare")
    for invalid in [{"id": "nominal"}, {"id": "extreme", "height_scale": 2.01}]:
        with pytest.raises(ValidationError):
            CompareSpec.model_validate({**s, "scenarios": [invalid]})
    for a, b, config in [
        (raw("slot"), raw("via-near"), s),
        (raw("slot"), raw("slot-short"), raw("via-compare")),
        (raw("slot"), {**raw("slot-short"), "reference_ohm": 75}, s),
        (
            raw("slot"),
            {**raw("slot-offset"), "geometry": {**raw("slot-offset")["geometry"], "width_mm": 0.3}},
            s,
        ),
    ]:
        with pytest.raises(ValueError):
            compare(a, b, config, base_dirs=(EX, EX))


@pytest.mark.parametrize(
    "args,status",
    [
        (["loop", "slot.json"], 0),
        (["loop", "via-near.json", "--fields"], 0),
        (["loop-batch", "batch.json"], 3),
        (["loop-compare", "slot.json", "slot-short.json", "slot-compare.json"], 0),
        (["loop-compare", "via-near.json", "via-double.json", "via-uncertain.json"], 3),
        (["loop", "via-missing.json"], 3),
        (["loop", "slot-compare.json"], 2),
        (["loop-compare", "via-far.json", "slot.json", "via-add.json"], 2),
    ],
)
def test_cli_json(args, status, capsys):
    assert main([str(EX / a) if a.endswith(".json") else a for a in args]) == status
    stream = capsys.readouterr()
    result = decode(stream.err if status == 2 else stream.out)
    assert result["status"] == {0: "ok", 2: "invalid", 3: "abstain"}[status]
    assert result["format"].startswith("pcbphys.loop.")
    if "--fields" in args:
        assert result["fields"]["angle_deg"]


def test_cli_output_does_not_replace_board_or_input(tmp_path, capsys):
    task = raw("slot")
    board = (EX / task["geometry"]["path"]).read_bytes()
    p = tmp_path / "tmp.kicad_pcb"
    p.write_bytes(board)
    file = tmp_path / "任务.json"
    file.write_text(
        (EX / "slot.json").read_text(encoding="utf-8").replace(task["geometry"]["path"], p.name),
        encoding="utf-8",
    )
    for target in [p, file]:
        assert main(["loop", str(file), "-o", str(target)]) == 2
        assert "distinct paths" in capsys.readouterr().err
    assert p.read_bytes() == board
    out = tmp_path / "sub" / "结果.json"
    assert main(["loop", str(file), "-o", str(out)]) == 0
    verify_result(decode(out.read_bytes()))
    file.write_text('{"name":"a","name":"b"}')
    previous = out.read_bytes()
    assert main(["loop", str(file), "-o", str(out)]) == 2
    assert out.read_bytes() == previous


def test_inline_batch_round_trips_control_and_relative_sources(tmp_path, capsys):
    import json

    from pcbphys.loops import solve_many

    sample = raw("slot-offset")
    sample["geometry"]["aperture"] = None
    jobs = {"continuous": sample, "ring": raw("via-ring")}
    report = solve_many(jobs)
    assert report["status"] == "ok" and report["rows"][0]["metrics"]["value_nh"] == 0.0
    manifest = BatchSpec.model_validate(report["spec"])
    assert manifest.cases[0].task.geometry.aperture is None
    path = tmp_path / "task.json"
    path.write_text(json.dumps(report["spec"]), encoding="utf-8")
    assert main(["loop-batch", str(path)]) == 0
    assert decode(capsys.readouterr().out) == report
    with pytest.raises(ValueError, match="Inline"):
        batch(list(reversed(jobs.values())), manifest)
    with pytest.raises(ValidationError):
        BatchSpec.model_validate(
            {
                "format": "pcbphys.loop.batch/1",
                "cases": [{"id": "A", "task": sample, "path": "bad.json"}],
            }
        )
    with pytest.raises(ValidationError):
        BatchSpec.model_validate({"format": "pcbphys.loop.batch/1", "cases": [{"id": "A"}]})


@pytest.mark.parametrize(
    "task,mutation",
    [
        ("slot", "split"),
        ("slot", "grid"),
        ("slot", "energy"),
        ("slot", "neck"),
        ("slot", "dimensions"),
        ("slot-solid", "control"),
        ("via-skew", "sum"),
        ("via-skew", "radius"),
        ("via-near", "density"),
        ("via-near", "order"),
        ("via-skew", "aperture"),
        ("via-ring", "explicit"),
        ("via-ring", "check"),
    ],
)
def test_signed_report_must_also_be_internally_consistent(task, mutation):
    from copy import deepcopy

    r = solve_file(EX / (task + ".json"), fields=True)
    assert verify_result(r) == r
    r = deepcopy(r)
    m, f = r["metrics"], r["fields"]
    if mutation == "split":
        m["negative_fraction"] = 0.34
    if mutation == "grid":
        f["return_cumulative"][0][len(f["y_mm"]) // 2] = 0.321
    if mutation == "energy":
        m["value_nh"] *= 2
    if mutation == "neck":
        m["aperture_path"]["positive_neck_mm"] += 0.5
    if mutation == "dimensions":
        f["signal_stream_change"].pop()
    if mutation == "control":
        m["positive_fraction"] = 0.51
    if mutation == "sum":
        m["return_fractions"] = dict.fromkeys(m["return_fractions"], 0.7)
    if mutation == "radius":
        m["return_distances_mm"] = dict.fromkeys(m["return_distances_mm"], 2.4)
    if mutation == "density":
        f["signed_current_per_rad"][r["resolved"]["signal"]["id"]][0] += 0.1
    if mutation == "order":
        f["angle_deg"][2] = 23.0
    if mutation == "aperture":
        m["alternative_aperture_source"] = None
    if mutation == "explicit":
        r["resolved"]["height_mm"] = 2.0
    if mutation == "check":
        r["quality"]["max_relative_change"] = 0.7
    r.pop("result_sha256")
    r["result_sha256"] = digest(r)
    with pytest.raises(ValueError, match="Inconsistent local"):
        verify_result(r)
