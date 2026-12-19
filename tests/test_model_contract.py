import json
from pathlib import Path

import pytest
from benchmarks.windings import data, winding
from jsonschema import Draft202012Validator

from pcbphys.evaluate import solve, solve_file
from pcbphys.report_schema import report_schema

ROOT = Path(__file__).resolve().parents[1]


def test_result_contract_and_shapes():
    schema = report_schema()
    assert schema == json.loads((ROOT / "docs/dc.result.schema.json").read_bytes())
    Draft202012Validator.check_schema(schema)
    validate = Draft202012Validator(schema)
    for name in ("strip", "underresolved", "kelvin", "kicad/dc_via"):
        report = solve_file(ROOT / "examples" / f"{name}.json").report
        validate.validate(report)
        report["status"] = "ok" if report["status"] == "abstain" else "abstain"
        assert not validate.is_valid(report)


def test_windings_reconstruction_is_independent_of_measured_and_published_outputs():
    rows = data()
    assert [r["width_mm"] for r in rows] == [5, 4, 3, 5, 4.2, 3, 5, 4, 3]
    reference = rows[0]
    design = winding(reference, 144)
    assert design == winding({**reference, "measured_mohm": -100, "paper_simulated_mohm": 99}, 144)
    response = solve(design)
    assert response.report["status"] == "ok"
    # Regression check of this particular reconstruction, not a test against tuned measurements.
    assert response.network.z_ohm[0, 0] * 1000 == pytest.approx(25.4607, rel=1e-4)
