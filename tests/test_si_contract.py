"""Machine-facing contract, path safety, abstention, comparisons and reuse."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import jsonschema
import numpy as np
import pytest
from pydantic import ValidationError

from pcbphys.cli import main
from pcbphys.contract import decode, digest
from pcbphys.si import solve, solve_file
from pcbphys.si.analysis import _cached
from pcbphys.si.export import accepted_arrays
from pcbphys.si.schema import SiTask, schema_for
from pcbphys.si.variants import batch, compare

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/si"


def raw(name):
    return decode((EX / f"{name}.json").read_bytes())


@pytest.mark.parametrize("kind", ["task", "result", "batch", "compare"])
def test_schema_contract(kind):
    schema = schema_for(kind)
    jsonschema.Draft202012Validator.check_schema(schema)
    assert schema == decode((ROOT / f"docs/si.{kind}.schema.json").read_bytes())
    check = jsonschema.Draft202012Validator(schema)
    for p in sorted(EX.glob("*.json")):
        content = decode(p.read_bytes())
        k = {"pcbphys.si/1": "task", "pcbphys.si.compare/1": "compare", "pcbphys.si.batch/1": "batch"}[
            content["format"]
        ]
        if k == kind:
            check.validate(content)
        if k == "task" and kind == "result":
            r = solve_file(p)
            check.validate(r)
            assert digest({k: v for k, v in r.items() if k != "result_sha256"}) == r["result_sha256"]
            if r["status"] == "ok":
                accepted_arrays(r)
            else:
                with pytest.raises(ValueError):
                    accepted_arrays(r)


@pytest.mark.parametrize(
    "field,value",
    [
        ("format", "pcbphys.dc/1"),
        ("extra", 1),
        ("name", ""),
        ("reference_ohm", True),
        ("reference_ohm", "50"),
        ("reference_ohm", 0),
        ("segments", None),
        ("segments", []),
        (
            "segments",
            [{"width_mm": 0.3, "length_mm": 1.0, "gap_mm": 0.2}, {"width_mm": 0.3, "length_mm": 4}],
        ),
        ("segments", [{"width_mm": 0.3, "length_mm": -1}]),
        ("segments", [{"length_mm": 5, "width_mm": 0.001}]),
        ("sweep", {"points": 1, "stop_hz": 1.0}),
        ("sweep", {"points": 10, "start_hz": 40.0, "stop_hz": 40.0}),
        ("loss", {"model": "unspecified"}),
        ("edge", {"incident_v": 1, "rise_ps": 0}),
        ("settings", {"resolution": 9}),
        ("victim", raw("sampling")["victim"]),
        ("kicad", raw("step")["kicad"]),
        ("stackup", {"kind": "stripline", "height_mm": 0.2, "thickness_mm": 0.3, "er": 4.0}),
    ],
)
def test_invalid_contract(field, value):
    with pytest.raises(ValidationError):
        solve({**raw("uniform"), field: value})


@pytest.mark.parametrize(
    "field,value",
    [
        ("tan_delta", -0.1),
        ("reference_hz", 1.0),
        ("faces", True),
        ("faces", 3),
        ("return_factor", -1.0),
        ("source", ""),
        ("rho_ohm_m", 0.0),
    ],
)
def test_invalid_loss(field, value):
    task = raw("lossy")
    task["loss"][field] = value
    with pytest.raises(ValidationError):
        solve(task)


def test_zero_thickness_loss_and_infeasible_high_frequency_permittivity():
    task = raw("lossy")
    task["stackup"]["thickness_mm"] = 0
    with pytest.raises(ValidationError, match="thickness"):
        solve(task)
    task = raw("lossy")
    task["stackup"]["er"] = 1.0
    with pytest.raises(ValidationError, match="permittivity"):
        solve(task)


@pytest.mark.parametrize(
    "params,reason",
    [
        ({"settings": {"modal_rtol": 1e-8}}, "cross_section_mesh"),
        ({"settings": {"scattering_atol": 1e-7}}, "extent_s_change"),
        ({"settings": {"step_atol": 1e-7}}, "extent_step_change"),
        ({"sweep": {"stop_hz": 6e9, "points": 3}}, "coarse_frequency_grid"),
        ({"edge": {"incident_v": 1.0, "rise_ps": 10.0}}, "transverse_size_exceeds_quasi_tem_screen"),
        ({"edge": {"incident_v": 1.0, "rise_ps": 70.0, "window_ps": 100.0}}, "numerical_failure"),
        ({"edge": {"incident_v": 1.0, "rise_ps": 70.0, "window_ps": 1e8}}, "numerical_failure"),
    ],
)
def test_abstention(params, reason):
    r = solve({**raw("uniform"), **params})
    assert r["status"] == "abstain"
    assert reason in r["quality"]["reasons"]
    with pytest.raises(ValueError):
        accepted_arrays(r)


@pytest.mark.parametrize("port_count,name", [(2, "step"), (4, "pair")])
def test_cli_touchstone_and_duplicate_avoidance(tmp_path, port_count, name, capsys):
    path = EX / f"{name}.json"
    out = tmp_path / "结果.json"
    ts = tmp_path / f"ports.s{port_count}p"
    params = ["si", str(path), "-o", str(out), "--touchstone", str(ts)]
    assert main(params) == 0
    r = decode(out.read_bytes())
    f, s = accepted_arrays(r)
    records = ts.read_text(encoding="ascii").splitlines()
    assert records[3] == "# Hz S RI R 50"
    assert r["result_sha256"] in records[2]
    numbers = np.fromstring(" ".join(records[4:]), sep=" ").reshape(len(f), -1)
    np.testing.assert_array_equal(numbers[:, 0], f)
    converted = (numbers[:, 1::2] + 1j * numbers[:, 2::2]).reshape(len(f), port_count, port_count)
    if port_count == 2:
        converted = converted.transpose(0, 2, 1)
    np.testing.assert_array_equal(converted, s)
    assert main(["si", str(path), "--touchstone", str(tmp_path / "bad.s3p")]) == 2
    assert json.loads(capsys.readouterr().err)["status"] == "invalid"
    assert main(["si", str(path), "-o", str(ts), "--touchstone", str(ts)]) == 2
    assert "distinct" in capsys.readouterr().err
    assert main(["si", str(path), "-o", str(EX / r["specification"]["kicad"]["path"])]) == 2
    assert "distinct" in capsys.readouterr().err


def test_cli_error_codes_and_no_false_exports(tmp_path, capsys):
    fake = tmp_path / "job.json"
    fake.write_text('{"format":"a","format":"b"}', encoding="utf-8")
    assert main(["si", str(fake)]) == 2
    assert "Duplicate" in json.loads(capsys.readouterr().err)["detail"]
    fake.write_text('{"number":NaN}', encoding="utf-8")
    assert main(["si", str(fake)]) == 2
    assert json.loads(capsys.readouterr().err)["format"] == "pcbphys.si.error/1"
    rejected = tmp_path / "absent.s2p"
    assert main(["si", str(EX / "split.json"), "--touchstone", str(rejected)]) == 3
    assert json.loads(capsys.readouterr().out)["quality"]["coordinates_mm"] == [125.0, 76.0]
    assert not rejected.exists()
    assert main(["si-schema", "task"]) == 0
    assert json.loads(capsys.readouterr().out) == schema_for("task")


def test_forged_report_and_defaults_roundtrip():
    job = raw("uniform")
    del job["sweep"]["start_hz"]
    r = solve(job)
    accepted_arrays(r)
    for field, value in [("reference_ohm", 70.0), ("port_order", ["far1", "near1"])]:
        forged = {**r, field: value}
        with pytest.raises(ValueError, match="digest"):
            accepted_arrays(forged)
        forged["result_sha256"] = digest({k: v for k, v in forged.items() if k != "result_sha256"})
        with pytest.raises(ValueError, match="Inconsistent"):
            accepted_arrays(forged)
    edited = copy.deepcopy(r)
    edited["sweep"]["s_real"][0][1][0] = 1.1
    edited["result_sha256"] = digest({k: v for k, v in edited.items() if k != "result_sha256"})
    with pytest.raises(ValueError, match="integrity"):
        accepted_arrays(edited)


def test_batch_exactly_reuses_cross_sections_and_refuses_dropped_rows():
    _cached.cache_clear()
    task = raw("pair-wide")
    spec = raw("batch")
    r = batch(task, spec)
    assert r["status"] == "ok" and r["accepted"] == r["total"] == 5
    assert _cached.cache_info().misses == 3
    assert _cached.cache_info().hits == 9
    assert r["unique_responses"] == 4
    for row in r["rows"]:
        changed = copy.deepcopy(task)
        variant = row["variant"]
        if "lengths_mm" in variant:
            changed["segments"][0]["length_mm"] = variant["lengths_mm"][0]
        if "edge" in variant:
            changed["edge"] = variant["edge"]
        separate = solve(changed)
        assert row["metrics"] == pytest.approx(separate["metrics"], abs=1e-14)
        assert row["metric_changes"] == pytest.approx(separate["metric_changes"], abs=1e-14)
        assert row["quality"]["time"]["peak_sampling_changes"] == pytest.approx(
            separate["quality"]["time"]["peak_sampling_changes"], abs=1e-14
        )
    spec["variants"].append({"id": "too-fast", "edge": {"rise_ps": 5, "incident_v": 1}})
    assert (mix := batch(task, spec))["status"] == "abstain"
    assert mix["accepted"] == 5 and mix["total"] == 6
    with pytest.raises(ValueError, match="explicit segment"):
        batch(raw("pair"), spec, base_dir=EX)
    spec["variants"][0]["id"] = "too-fast"
    with pytest.raises(ValidationError, match="Duplicate"):
        batch(task, spec)


def test_paired_scenarios_do_not_mix_assumptions():
    a, b = raw("pair"), raw("pair-wide")
    report = compare(a, b, raw("compare"), base_dirs=(EX, EX))
    assert report["status"] == "ok" and report["decision"] == "right_lower" and len(report["rows"]) == 6
    assert all(row["left_minus_right"] > row["observed_change_sum"] + 0.002 for row in report["rows"])
    np.testing.assert_allclose(
        [report["rows"][0][i]["metrics"]["fext_peak_v"] for i in ("left", "right")],
        [0.04333, 0.01861],
        atol=0.00001,
    )
    reverse = compare(b, a, raw("compare"), base_dirs=(EX, EX))
    assert reverse["decision"] == "left_lower"
    same = compare(b, b, raw("compare"))
    assert same["decision"] == "equivalent"
    assert compare(a, b, {**raw("compare"), "margin": 0.02}, base_dirs=(EX, EX))["decision"] == "abstain"
    broken = compare(raw("step"), raw("split"), raw("reflection"), base_dirs=(EX, EX))
    assert broken["status"] == "abstain" and broken["rows"][0]["reason"] == "quality_gate"
    for field, new in [("edge", None), ("reference_ohm", 60.0), ("loss", raw("lossy")["loss"])]:
        with pytest.raises(ValueError, match=field):
            compare(a, {**b, field: new}, raw("compare"), base_dirs=(EX, EX))
    with pytest.raises(ValueError, match="pair"):
        compare(raw("uniform"), raw("uniform"), raw("compare"))
    with pytest.raises(ValueError, match="victim"):
        compare(a, b, raw("sampling-compare"), base_dirs=(EX, EX))
    with pytest.raises(ValueError, match="incident edge"):
        compare({**b, "edge": None}, {**b, "edge": None}, raw("compare"))


def test_schema_cannot_accept_two_sources_or_neither():
    schema = schema_for("task")
    rawjob = raw("step")
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate({**rawjob, "segments": raw("uniform")["segments"]}, schema)
    del rawjob["kicad"]
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(rawjob, schema)
    with pytest.raises(ValidationError):
        SiTask.model_validate(rawjob)


def test_order_flips_with_er_and_cannot_be_promoted_to_a_single_score():
    result = compare(raw("uniform"), raw("narrow"), raw("reversal"))
    assert result["status"] == result["decision"] == "abstain"
    assert [r["decision"] for r in result["rows"]] == ["left_lower", "right_lower", "left_lower"]
    assert all(row[s]["status"] == "ok" for row in result["rows"] for s in ("left", "right"))


def test_short_local_feature_is_not_equivalent_to_splitting_one_uniform_line():
    task = raw("uniform")
    task["segments"] = [
        {"width_mm": w, "length_mm": n} for w, n in ((0.4, 24.9), (0.2, 0.2), (0.4, 24.9))
    ]
    r = solve(task)
    assert "short_discontinuity_region" in r["quality"]["reasons"]
    task["segments"][1]["width_mm"] = 0.4
    assert solve(task)["status"] == "ok"


@pytest.mark.parametrize(
    ("board", "abstract"),
    [("control", "uniform"), ("wide", "pair-wide"), ("sampling-control", "sampling-wide")],
)
def test_kicad_controls_match_their_declared_counterparts(board, abstract):
    a = solve_file(EX / f"{board}.json")
    b = solve_file(EX / f"{abstract}.json")
    assert a["status"] == b["status"] == "ok"
    for key in ("sections", "sweep", "time", "metrics", "metric_changes"):
        assert a[key] == b[key]
