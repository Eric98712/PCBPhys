"""Reject ambiguous jobs and corrupt results before scoring or reusing a board."""

import json
from pathlib import Path

import jsonschema
import numpy as np
import pytest
from pydantic import ValidationError

from pcbphys.blind import freeze
from pcbphys.cli import main
from pcbphys.contract import digest
from pcbphys.evaluate import Network, solve, solve_file
from pcbphys.schema import Job, load_job

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"


def job(name="strip"):
    return json.loads((EXAMPLES / (name + ".json")).read_bytes())


def test_input_schema_for_every_example_and_sync():
    schema = Job.model_json_schema()
    jsonschema.Draft202012Validator.check_schema(schema)
    assert schema == json.loads((ROOT / "docs/dc.schema.json").read_bytes())
    checker = jsonschema.Draft202012Validator(schema)
    for path in EXAMPLES.rglob("*.json"):
        if path.name == "batch.json" or path.relative_to(EXAMPLES).parts[0] in {
            "si",
            "loop",
            "coupling",
            "board",
            "planes",
            "bounce",
            "emi",
            "devices",
            "calibration",
        }:
            continue
        data = json.loads(path.read_bytes())
        if path.is_relative_to(EXAMPLES / "multilayer") and data["format"] != "pcbphys.dc/1":
            continue
        checker.validate(data)
        load_job(path)


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("layers", [{"id": "Cu", "z_mm": 0, "thickness_um": 0}]),
        ("temperature_c", float("nan")),
        ("temperature_c", True),
        ("temperature_c", "20"),
        (
            "layers",
            [{"id": "Cu", "z_mm": 0, "thickness_um": 35}, {"id": "B", "z_mm": 0.02, "thickness_um": 35}],
        ),
        ("temperature_c", -260),
        ("format", "pcbphys.dc/0"),
        ("max_edge_mm", 1),
        ("kicad", {"path": "anything", "plating_um": 20}),
        ("settings", {"levels": 0}),
        ("cases", [{"id": "bad", "currents_a": {"fake": 1}}]),
        ("ports", [{"id": "p", "positive": "F+", "negative": "S+"}]),
        ("observations", [{"id": "p", "positive": "F+", "negative": "F+"}]),
        (
            "observations",
            [{"id": "p", "positive": "S+", "negative": "S-", "kelvin": {"resistor": "missing"}}],
        ),
        ("cases", [{"id": "load", "currents_a": {"drive": float("inf")}}]),
    ],
)
def test_strict_validation(key, value):
    j = job()
    j[key] = value
    with pytest.raises(ValidationError):
        solve(j)


def test_duplicate_json_name(tmp_path):
    bad = tmp_path / "bad.json"
    bad.write_text('{"id":"shadowed","id":"used"}')
    with pytest.raises(ValueError, match="Duplicate JSON"):
        load_job(bad)


@pytest.mark.parametrize(
    "problem",
    [
        "off_edge",
        "off_board",
        "self_intersection",
        "short",
        "missing_net",
        "open",
        "floating_probe",
        "cross_island",
        "area_off_board",
        "overlap",
        "node_budget",
        "duplicate_id",
        "invalid_contact",
        "off_grid",
        "off_layer",
    ],
)
def test_board_failures_are_errors(problem):
    j = job()
    island = {"layer": "F.Cu", "net": "PWR", "outline_mm": [[22, 0], [24, 0], [24, 6], [22, 6]]}
    if problem == "off_edge":
        j["contacts"][0]["edge_mm"] = [[1, 1], [1, 3]]
    elif problem == "off_board":
        j["probes"][0]["at_mm"] = [20.1, 3]
    elif problem == "self_intersection":
        j["copper"][0]["outline_mm"] = [[0, 0], [20, 6], [0, 6], [20, 0]]
    elif problem == "short":
        j["copper"].append({**j["copper"][0], "net": "other"})
    elif problem == "missing_net":
        j["contacts"][0]["net"] = "undefined"
    elif problem == "off_layer":
        j["contacts"][0]["layer"] = "undefined"
    elif problem == "open":
        j["copper"].append(island)
        j["contacts"][1]["edge_mm"] = [[24, 0], [24, 6]]
    elif problem in ("floating_probe", "cross_island"):
        j["copper"].append(island)
        j["probes"][0]["at_mm"] = [22.4, 2]
        if problem == "floating_probe":
            j["probes"][1]["at_mm"] = [23.1, 4]
    elif problem == "area_off_board":
        j["probes"].append(
            {"id": "area", "layer": "F.Cu", "net": "PWR", "outline_mm": [[1, 2], [2, 2], [3, 8]]}
        )
    elif problem == "overlap":
        j["contacts"][1]["edge_mm"] = [[0, 0], [0, 2]]
    elif problem == "node_budget":
        j["settings"]["max_nodes"] = 900
    elif problem == "duplicate_id":
        j["probes"][0]["id"] = "F+"
    elif problem == "invalid_contact":
        j["contacts"][0]["mode"] = "interface"
    elif problem == "off_grid":
        j["probes"][0]["at_mm"] = [0]
    with pytest.raises(ValueError):
        solve(j)


@pytest.mark.parametrize(
    "what",
    [
        "touch",
        "cross_net",
        "annulus_missing",
        "missing_end",
        "double",
        "hole",
        "bad_span",
    ],
)
def test_via_failures(what):
    j = job("via_pair")
    if what == "touch":
        j["vias"][1]["at_mm"] = [8.5, 1.95]
    elif what == "cross_net":
        j["copper"][1]["net"] = "other"
    elif what == "annulus_missing":
        j["vias"][1]["at_mm"] = [7.03, 4.5]
    elif what == "missing_end":
        j["copper"].pop()
    elif what == "double":
        j["vias"][0]["id"] = j["vias"][1]["id"]
    elif what == "hole":
        j["probes"][0]["at_mm"] = [8.5, 1.5]
    elif what == "bad_span":
        j["vias"][0]["layers"] = ["B.Cu", "ghost"]
    with pytest.raises(ValueError):
        solve(j)


def test_report_cannot_be_reused_after_editing(tmp_path):
    a = solve(job())
    report = a.report
    report["h_ohm"][0][0] += 0.0001
    with pytest.raises(ValueError, match="result_sha256"):
        Network.from_report(report)
    with pytest.raises(ValueError, match="result_sha256"):
        freeze(
            report,
            tmp_path / "trial",
            port="drive",
            observation="sense",
            board_family="new",
            batch_id="A",
            specimen_id="X",
            variant="base",
            task_id="test",
        )
    assert not (tmp_path / "trial").exists()


@pytest.mark.parametrize(
    "z",
    [
        [[-1e-3]],
        [[True]],
        [[]],
        [[float("inf")]],
        [[1e-3, 2e-3], [2e-3, 1e-3]],
        [[1e-3, 0], [0.1e-3, 1e-3]],
    ],
)
def test_invalid_or_nonpassive_reconstituted_network(z):
    report = solve(job()).report
    del report["result_sha256"]
    report["z_ohm"] = z
    if len(z) == 2:
        report["ports"].append({"id": "other", "positive": "F+", "negative": "F-"})
        report["h_ohm"] = [[0.001, 0.001]]
    with pytest.raises(ValueError):
        report["result_sha256"] = digest(report)
        Network.from_report(report)


def test_cli_files_report_batch_fields_blind(tmp_path):
    report = tmp_path / "run/result.json"
    fields = tmp_path / "raw.npz"
    args = ["solve", str(EXAMPLES / "strip.json"), "-o", str(report), "--fields", str(fields)]
    assert main(args) == 0
    saved = json.loads(report.read_bytes())
    a = solve_file(EXAMPLES / "strip.json")
    assert saved == a.report
    with np.load(fields, allow_pickle=False) as data:
        assert str(data["case_id"]) == "load"
        np.testing.assert_allclose(data["loss_w"].sum(), a.report["cases"][0]["dissipated_w"])
        assert data["geometry_sha256"] == a.report["provenance"]["geometry_sha256"]
    currents = tmp_path / "inputs.json"
    output = tmp_path / "batch.json"
    currents.write_text(json.dumps({"ports": ["drive"], "currents_a": [[2.0], [0], [-2.0]]}))
    assert main(["batch", str(report), str(currents), "-o", str(output)]) == 0
    batch = json.loads(output.read_bytes())
    np.testing.assert_allclose(
        batch["observation_v"], [[2 * a.solution.h[0, 0]], [0], [-2 * a.solution.h[0, 0]]]
    )
    result = freeze(
        saved,
        tmp_path / "trial",
        port="drive",
        observation="sense",
        board_family="test",
        batch_id="01",
        specimen_id="unit",
        variant="a",
        task_id="dc",
    )
    assert len(result["prediction_sha256"]) == 64
    assert main(["schema", "-o", str(tmp_path / "schema.json")]) == 0


def test_cli_diagnostic_and_invalid_are_distinct(tmp_path, capsys):
    source = tmp_path / "task.json"
    diagnostic = job()
    diagnostic["settings"]["levels"] = 1
    source.write_text(json.dumps(diagnostic))
    assert main(["solve", str(source)]) == 3
    assert json.loads(capsys.readouterr().out)["status"] == "abstain"
    content = source.read_bytes()
    assert main(["solve", str(source), "-o", str(source)]) == 2
    assert source.read_bytes() == content
    assert json.loads(capsys.readouterr().err)["status"] == "invalid"
    source.write_text("{}")
    assert main(["solve", str(source)]) == 2
    assert json.loads(capsys.readouterr().err)["error"] == "ValidationError"
    source.write_text("null")
    assert main(["batch", str(source), str(EXAMPLES / "batch.json")]) == 2
    assert json.loads(capsys.readouterr().err)["status"] == "invalid"


@pytest.mark.parametrize(
    "currents",
    [
        [[2, 0]],
        [[True], [1]],
        [[1], [float("nan")]],
        [1],
        None,
        [[1j]],
        [["1"]],
        [[np.inf]],
    ],
)
def test_invalid_batch_inputs(currents):
    with pytest.raises(ValueError):
        solve(job()).network.batch(currents)
