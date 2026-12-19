import json
from pathlib import Path

import numpy as np
import pytest

from pcbphys.cli import main
from pcbphys.evaluate import solve
from pcbphys.schema import load_job

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "shared_return.json"


def test_reuse_flags_near_cancellation_per_row(tmp_path):
    task = load_job(EXAMPLE)
    task.settings.levels = 2
    a = solve(task)
    currents = [[2, 0.02], [2, -1.826], [0, 0], [-2, 1.826]]
    response = a.network.batch(currents)
    assert response.accepted.tolist() == [True, False, True, False]
    assert response.observation_change_v[1, 0] == pytest.approx(-response.observation_change_v[3, 0])
    case = task.model_dump()
    case["cases"] = [{"id": "cancel", "currents_a": {"power": 2, "analog": -1.826}}]
    diagnostic = solve(case).report
    assert "load_case_mesh_change_exceeds_tolerance" in diagnostic["quality"]["reasons"]
    assert "h_ohm" in diagnostic["cases"][0]["mesh_check"]["violations"]
    assert diagnostic["cases"][0]["observation_v"]["remote"] == pytest.approx(
        response.observation_v[1, 0]
    )
    report, batch, out = [tmp_path / name for name in ["result.json", "currents.json", "batch.json"]]
    report.write_text(json.dumps(a.report))
    batch.write_text(json.dumps({"ports": ["power", "analog"], "currents_a": currents}))
    assert main(["batch", str(report), str(batch), "-o", str(out)]) == 3
    assert json.loads(out.read_bytes())["accepted"] == [True, False, True, False]
    batch.write_text(json.dumps({"ports": ["analog", "power"], "currents_a": currents}))
    assert main(["batch", str(report), str(batch)]) == 2


def test_report_batch_all_predefined_cases():
    a = solve(load_job(EXAMPLE))
    matrix = np.array([[c["currents_a"][p] for p in a.network.ports] for c in a.report["cases"]])
    response = a.network.batch(matrix)
    assert response.accepted.all()
    np.testing.assert_allclose(response.power_w, [c["input_power_w"] for c in a.report["cases"]])
    np.testing.assert_allclose(
        response.observation_change_v,
        [
            [c["mesh_check"]["observation_change_v"][name] for name in a.network.observations]
            for c in a.report["cases"]
        ],
        atol=1e-14,
    )
