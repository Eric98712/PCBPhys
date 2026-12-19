"""Matched eyes are a read-only diagnostic. Preserve provenance and abstain on invalid geometry."""

from __future__ import annotations

import copy
import hashlib
import json
import re
from pathlib import Path

import jsonschema
import numpy as np
import pytest
from pydantic import ValidationError

from pcbphys.contract import decode, digest
from pcbphys.eye import EyeTask, load_task, render_html, schema_for, solve, solve_file
from pcbphys.eye.analysis import eye_code_hash
from pcbphys.eye.cli import main

EX = Path(__file__).resolve().parents[1] / "examples/eye"


def _raw(name):
    return decode((EX / (name + ".eye")).read_bytes())


def _explicit():
    task = _raw("step")
    ch = task["channel"]
    ch.pop("kicad")
    ch["segments"] = [
        {"length_mm": 15, "width_mm": 0.4},
        {"length_mm": 20, "width_mm": 0.2},
        {"length_mm": 15, "width_mm": 0.4},
    ]
    return task


def _route():
    return {
        "type": "jlceda",
        "signal_layer": "L1",
        "board_sha256": "2" * 64,
        "net_names": ["D0"],
        "reference_net": "GND",
        "reference_layers": ["L2"],
        "clearance_mm": 2.0,
        "slices": [
            [{"uuid": "e5", "start_mm": [-31, -44], "end_mm": [-22, -32]}],
            [{"uuid": "e6", "start_mm": [-22, -32], "end_mm": [-10, -16]}],
            [{"uuid": "e7", "start_mm": [-10, -16], "end_mm": [-1, -4]}],
        ],
    }


@pytest.mark.parametrize("kind", ["task", "result", "route"])
def test_json_schemas(kind):
    schema = schema_for(kind)
    jsonschema.Draft202012Validator.check_schema(schema)
    check = jsonschema.Draft202012Validator(schema)
    if kind == "route":
        check.validate(_route())
        return
    for path in sorted(EX.glob("*.eye")):
        content = (
            decode(path.read_bytes()) if kind == "task" else solve_file(path, include_waveform=False)
        )
        check.validate(content)
        if kind == "result":
            assert content["result_sha256"] == digest(
                {k: v for k, v in content.items() if k != "result_sha256"}
            )
            assert content["hardware_validation"] == "not_established"
            assert content["quality"]["passed"] == (content["status"] == "ok")
            assert content["provenance"]["code_sha256"] == eye_code_hash()
            if content["status"] == "ok":
                assert content["eye"]["waveform_v"] is None
            else:
                assert content["eye"] is None and content["metrics"] is None
                assert content["checks"] == []


@pytest.mark.parametrize(
    "key,value",
    [
        ("bitrate_bps", True),
        ("bitrate_bps", "5e9"),
        ("bitrate_bps", 0),
        ("bitrate_bps", float("nan")),
        ("samples_per_ui", 153),
        ("samples_per_ui", "256"),
        ("limits", {}),
        ("limits", {"min_height_v": None}),
        ("limits", {"min_width_ui": 1.2}),
        ("limits", {"max_impedance_error_ohm": 0}),
        ("limits", {"min_height_v": False}),
        ("format", "pcbphys.si/1"),
        ("name", ""),
        ("extra", 1),
    ],
)
def test_strict_inputs(key, value):
    with pytest.raises(ValidationError):
        solve({**_raw("control"), key: value}, base_dir=EX)


@pytest.mark.parametrize(
    "key,value",
    [
        ("edge", None),
        ("edge", {"rise_ps": 70, "incident_v": 1, "window_ps": 1000}),
        (
            "victim",
            {
                "near": {"resistance_ohm": 50, "capacitance_pf": 0},
                "far": {"resistance_ohm": 50, "capacitance_pf": 0},
                "source": "test",
            },
        ),
    ],
)
def test_refuse_unsupported_si_options_instead_of_silently_ignoring_them(key, value):
    task = _raw("buried-6")
    task["channel"][key] = value
    with pytest.raises(ValidationError):
        EyeTask.model_validate(task)
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(task, schema_for("task"))


def test_read_only_step_markers_are_distinct_and_spatially_honest():
    task = load_task(EX / "step.eye")
    board = EX / task.channel.kicad.path
    original = board.read_bytes()
    report = solve(task, base_dir=EX)
    assert board.read_bytes() == original
    assert hashlib.sha256(original).hexdigest() == report["geometry"]["board_sha256"]
    assert report["status"] == "ok" and report["verdict"] == "fail"
    rx, trace = report["markers"]
    assert rx["kind"] == "receiver_observation" and rx["metrics"] == ["height_v"]
    assert rx["locations"][0]["at_mm"] == [150.0, 76.0]
    assert rx["locations"] == report["observation"]["locations"]
    assert "section" not in rx
    assert trace["kind"] == "section_impedance" and trace["section"] == 1
    assert trace["locations"][0]["start_mm"] == [115.0, 76.0]
    assert trace["locations"][0]["end_mm"] == [135.0, 76.0]
    assert trace["locations"][0]["net"] == "SIG"
    assert trace["locations"][0]["layer"] == "F.Cu"
    assert trace["locations"][0]["uuid"] == report["geometry"]["slices"][1][0]["uuid"]
    assert trace["nominal_impedance_ohm"] == pytest.approx(67.58, abs=0.02)
    assert report["sections"][1]["offset_mm"] == 15
    assert len(report["checks"]) == 5
    assert report["geometry"]["y_axis"] == "down"


def test_limits_can_be_absent_uncertain_or_partial():
    task = _explicit()
    task.pop("limits")
    report = solve(task)
    assert report["verdict"] == "not_evaluated"
    assert report["markers"] == report["checks"] == []
    assert all(s["traces"] is None for s in report["sections"])
    target = report["metrics"]["height_v"]
    task["limits"] = {"min_height_v": target}
    uncertain = solve(task)
    assert uncertain["status"] == "ok" and uncertain["verdict"] == "inconclusive"
    assert uncertain["markers"] == []
    assert uncertain["checks"][0]["change"] > 0
    task["limits"] = {"min_height_v": target + 0.02}
    failed = solve(task)
    assert failed["verdict"] == "fail" and len(failed["markers"]) == 1
    assert failed["markers"][0]["locations"] == []
    assert failed["markers"][0]["offset_mm"] == 50
    assert failed["markers"][0]["kind"] == "receiver_observation"
    task["limits"] = {"max_impedance_error_ohm": 10}
    section = solve(task)
    assert section["verdict"] == "fail" and len(section["markers"]) == 1
    assert section["markers"][0]["locations"] == []
    assert section["markers"][0]["offset_mm"] == 15


def test_reverse_swaps_observation_end_without_relabeling_a_causal_segment():
    task = _raw("step")
    direct = solve(task, base_dir=EX)
    reversed_eye = solve({**task, "reverse": True}, base_dir=EX)
    assert reversed_eye["markers"][0]["locations"][0]["at_mm"] == [100, 76]
    assert reversed_eye["markers"][1]["locations"][0]["start_mm"] == [135, 76]
    assert reversed_eye["markers"][1]["locations"][0]["end_mm"] == [115, 76]
    assert (
        reversed_eye["markers"][1]["locations"][0]["uuid"]
        == direct["markers"][1]["locations"][0]["uuid"]
    )
    assert reversed_eye["geometry"]["ports_reversed"]
    np.testing.assert_allclose(
        reversed_eye["eye"]["waveform_v"], direct["eye"]["waveform_v"], atol=1e-13
    )
    route = _route()
    result = solve({**_explicit(), "reverse": True}, route=route)
    assert result["markers"][0]["locations"][0]["at_mm"] == route["slices"][0][0]["start_mm"]
    task = _explicit()
    task["channel"]["segments"][0]["length_mm"] = 10.0
    a = solve(task)
    b = solve({**task, "reverse": True})
    assert b["sections"][0]["length_mm"] == 15.0 and b["sections"][-1]["length_mm"] == 10.0
    assert b["markers"][1]["offset_mm"] == 15 and a["markers"][1]["offset_mm"] == 10
    np.testing.assert_allclose(a["eye"]["waveform_v"], b["eye"]["waveform_v"], atol=1e-13)


@pytest.mark.parametrize("name,layer", [("split", "B.Cu"), ("buried-6-gap", "In1.Cu")])
def test_missing_reference_is_a_geometry_exclusion_not_a_low_eye(name, layer):
    r = solve_file(EX / (name + ".eye"))
    assert r["status"] == "abstain" and r["quality"]["reasons"] == ["reference_gap"]
    assert r["verdict"] == "inconclusive" and r["metrics"] is None and r["eye"] is None
    assert r["markers"][0]["kind"] == "model_exclusion"
    assert r["markers"][0]["at_mm"] == pytest.approx([125, 76])
    assert r["markers"][0]["layer"] == layer
    html = render_html(r)
    assert "未生成眼图" in html and "reference_gap" in html
    assert "<polyline " not in html


@pytest.mark.parametrize(
    "change,reason",
    [
        ({"edge": {"rise_ps": 2.5, "incident_v": 1}}, "transverse_size_exceeds_quasi_tem_screen"),
        ({"settings": {"modal_rtol": 1e-8}}, "cross_section_mesh"),
        ({"settings": {"scattering_atol": 1e-8}}, "extent_s_change"),
        ({"settings": {"step_atol": 1e-5}}, "sampling_1_voltage_change"),
        (
            {"segments": [{"width_mm": 0.4, "length_mm": 10.0}, {"width_mm": 0.3, "length_mm": 0.1}]},
            "short_discontinuity_region",
        ),
    ],
)
def test_numerical_abstention_does_not_emit_a_false_violation(change, reason):
    task = _explicit()
    task["channel"].update(change)
    r = solve(task)
    assert r["status"] == "abstain" and reason in r["quality"]["reasons"]
    assert r["metrics"] is None and r["markers"] == [] and r["eye"] is None


def test_sampling_and_material_model_limits_abstain_before_a_misleading_plot():
    task = _raw("lossy")
    assert solve({**task, "bitrate_bps": 1e5})["quality"]["reasons"] == ["sampling_budget"]
    task["channel"]["loss"]["high_hz"] = 8e9
    r = solve(task)
    assert "outside_dielectric_model_band" in r["quality"]["reasons"]
    task["channel"]["edge"]["rise_ps"] = 1e7
    task["bitrate_bps"] = 1e12
    assert solve(task)["quality"]["reasons"] == ["no_ac_harmonics"]


def test_jlceda_markers_accept_negative_diagonal_coordinates_and_do_not_change_results():
    task = _explicit()
    source = _route()
    before = copy.deepcopy(source)
    r = solve(task, route=source)
    assert source == before
    assert r["geometry"]["type"] == "jlceda" and r["geometry"]["y_axis"] == "up"
    assert r["geometry"]["board_sha256"] == source["board_sha256"]
    plain = solve(task)
    assert r["metrics"] == plain["metrics"] and r["eye"] == plain["eye"]
    assert r["provenance"]["route_sha256"] and plain["provenance"]["route_sha256"] is None
    assert r["markers"][0]["locations"] == [
        {"at_mm": [-1, -4], "net": "D0", "layer": "L1", "uuid": "e7"}
    ]
    assert r["markers"][1]["locations"][0]["uuid"] == "e6"
    assert r["markers"][1]["locations"][0]["start_mm"] == [-22, -32]
    assert r["markers"][1]["locations"][0]["end_mm"] == [-10, -16]
    for direction in ("up", "down"):
        altered = solve(task, route={**source, "y_axis": direction})
        html = render_html(altered)
        line = re.search(r'<line x1="[^"]+" y1="([^"]+)" x2="[^"]+" y2="([^"]+)"', html)
        assert line and (float(line[2]) < float(line[1])) == (direction == "up")
    source["clearance_mm"] = 0.4
    assert solve(task, route=source)["quality"]["reasons"] == ["insufficient_reference_clearance"]


def test_pair_routes_and_split_source_ids():
    task = _explicit()
    task["channel"]["segments"] = [
        {"length_mm": 15, "width_mm": 0.4, "gap_mm": 0.3},
        {"length_mm": 35, "width_mm": 0.4, "gap_mm": 0.3},
    ]
    task["channel"]["edge"]["rise_ps"] = 280.0
    task["bitrate_bps"] = 2.5e9
    route = {
        **_route(),
        "net_names": ["D+", "D-"],
        "slices": [
            [
                {"uuid": "e5", "start_mm": [-50, -1], "end_mm": [-35, -1]},
                {"uuid": "e7", "start_mm": [-50, -0.3], "end_mm": [-35, -0.3]},
            ],
            [
                {"uuid": "e5", "start_mm": [-35, -1], "end_mm": [0, -1]},
                {"uuid": "e8", "start_mm": [-35, -0.3], "end_mm": [0, -0.3]},
            ],
        ],
    }
    r = solve(task, route=route)
    assert r["status"] == "ok" and r["reference_impedance_ohm"] == 100
    assert len(r["observation"]["locations"]) == 2
    assert len(r["markers"][0]["locations"]) == 2
    assert r["markers"][1]["locations"][0]["uuid"] == r["markers"][2]["locations"][0]["uuid"] == "e5"
    route["slices"][0][1]["start_mm"][1] = -0.2
    route["slices"][0][1]["end_mm"][1] = -0.2
    with pytest.raises(ValueError, match="spacing"):
        solve(task, route=route)


def test_incompatible_coordinates_rejected():
    route = _route()
    with pytest.raises(ValueError, match="KiCad"):
        solve(_raw("step"), base_dir=EX, route=route)
    for values in (
        {"board_sha256": "bad"},
        {"net_names": ["D0", "D0"]},
        {"reference_layers": ["L1"]},
        {"reference_net": "D0"},
        {"slices": route["slices"][1:]},
        {"y_axis": "reverse"},
        {"net_names": ["D0", "D1"]},
    ):
        with pytest.raises(ValueError):
            solve(_explicit(), route={**route, **values})
    route["slices"][1][0]["start_mm"][0] += 0.01
    with pytest.raises(ValueError, match="Discontinuous"):
        solve(_explicit(), route=route)
    route["slices"][1][0]["start_mm"][0] -= 0.01
    route["slices"][1][0]["end_mm"][0] = -8.0
    with pytest.raises(ValueError, match="length or direction"):
        solve(_explicit(), route=route)


def test_html_preserves_report_integrity_and_escapes_user_labels():
    task = _explicit()
    task["name"] = '<script>alert("unsafe")</script>'
    route = {**_route(), "net_names": ["<img src=bad>"]}
    r = solve(task, route=route)
    html = render_html(r)
    assert "<script" not in html and "<img " not in html and "&lt;script&gt;" in html
    assert html.count("<polyline ") == 127
    assert "default-src 'none'" in html and "误码率" in html and "位置标记" in html
    assert "仅显示走线中心线" in html and "Y 轴向上" in html
    r["metrics"]["height_v"] = 2
    with pytest.raises(ValueError, match="digest"):
        render_html(r)
    with pytest.raises(ValueError):
        render_html({})
    assert "重新启用波形" in render_html(solve(_explicit(), include_waveform=False))


def test_cli_reports_and_schema(tmp_path):
    out = tmp_path / "眼图结果.json"
    html = tmp_path / "结果.html"
    assert main(["solve", str(EX / "step.eye"), "-o", str(out), "--html", str(html)]) == 0
    r = decode(out.read_bytes())
    assert r["verdict"] == "fail" and len(r["eye"]["waveform_v"]) == 127 * 256
    assert html.read_text(encoding="utf8") == render_html(r)
    assert main(["solve", str(EX / "step.eye"), "--out", str(out), "--summary"]) == 0
    s = decode(out.read_bytes())
    assert s["eye"]["waveform_v"] is None and s["metrics"] == r["metrics"]
    assert main(["solve", str(EX / "split.eye"), "--output", str(out), "--html", str(html)]) == 3
    assert decode(out.read_bytes())["status"] == "abstain" and "未生成眼图" in html.read_text(
        encoding="utf8"
    )
    for kind in ("task", "route", "result"):
        assert main(["schema", kind, "-o", str(out)]) == 0
        assert decode(out.read_bytes()) == schema_for(kind)


def test_cli_duplicate_keys_nonfinite_and_invalid_paths(tmp_path):
    out, job = tmp_path / "out.json", tmp_path / "input.eye"
    for payload in ('{"name": "x", "name": "y"}', '{"bitrate_bps": NaN}', '{"bitrate_bps": 1e999}'):
        job.write_text(payload, encoding="utf8")
        assert main(["solve", str(job), "-o", str(out)]) == 2 and not out.exists()
    task = _raw("step")
    task["channel"]["kicad"]["path"] = "missing.kicad_pcb"
    job.write_text(json.dumps(task), encoding="utf8")
    assert main(["solve", str(job), "-o", str(out)]) == 2 and not out.exists()


def test_cli_never_overwrites_input_task_board_or_alias(tmp_path):
    job = tmp_path / "task.json"
    task = _raw("step")
    board = tmp_path / "source.kicad_pcb"
    board.write_bytes((EX / task["channel"]["kicad"]["path"]).read_bytes())
    task["channel"]["kicad"]["path"] = board.name
    job.write_text(json.dumps(task), encoding="utf8")
    saved, pcb = job.read_bytes(), board.read_bytes()
    alias = tmp_path / "alias.json"
    alias.hardlink_to(board)
    html = tmp_path / "task.html"
    html.hardlink_to(job)
    for flag, target in (
        ("-o", job),
        ("-o", board),
        ("-o", alias),
        ("--html", html),
        ("--html", job),
        ("-o", tmp_path / "x.epcb2"),
        ("--html", tmp_path / "x.eprj3"),
        ("-o", tmp_path / "source.eprj3" / "out.json"),
    ):
        assert main(["solve", str(job), flag, str(target)]) == 2
        assert job.read_bytes() == saved and board.read_bytes() == pcb
        assert alias.read_bytes() == pcb and html.read_bytes() == saved


def test_cli_rejects_symlink_outputs(tmp_path, monkeypatch):
    original = tmp_path / "source.json"
    original.write_text("source", encoding="utf8")
    link = tmp_path / "alias.json"
    try:
        link.symlink_to(original)
    except OSError:
        # Windows may require an additional privilege to create this fixture.
        # Exercise the symlink refusal branch without requesting that privilege.
        real_check = Path.is_symlink
        monkeypatch.setattr(Path, "is_symlink", lambda p: p == link or real_check(p))
    assert main(["solve", str(EX / "step.eye"), "-o", str(link)]) == 2
    assert original.read_text(encoding="utf8") == "source"


def test_numerical_outputs_are_json_finite_and_compact():
    full = solve_file(EX / "lossy.eye")
    small = solve_file(EX / "lossy.eye", include_waveform=False)
    assert len(json.dumps(small, allow_nan=False)) < len(json.dumps(full, allow_nan=False)) / 10
    assert np.isfinite(list(full["metric_changes"].values())).all()
    assert full["provenance"]["code_sha256"] == small["provenance"]["code_sha256"]
