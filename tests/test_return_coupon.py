"""C0 board, native check record, differential signs and dry-run wiring."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest
from examples.return_coupon.generate import generate
from shapely import Polygon

from pcbphys.blind import freeze
from pcbphys.evaluate import solve, solve_file
from pcbphys.kicad import read_kicad

FOLDER = Path(__file__).resolve().parents[1] / "examples" / "return_coupon"
PCB = FOLDER / "return_coupon.kicad_pcb"
TASK = FOLDER / "return_coupon.json"
XY = {
    "STAR": (105, 77),
    "POWER": (151, 70),
    "ANALOG": (151, 84),
    "REMOTE": (114, 68),
    "ADC": (141, 86),
    "LOCAL": (141, 68),
}


@pytest.fixture(scope="module")
def result():
    return solve_file(TASK)


def test_regeneration_and_drc_identity(tmp_path):
    generate(tmp_path)
    for path in tmp_path.rglob("*"):
        if path.is_file():
            saved = FOLDER / path.relative_to(tmp_path)
            assert path.read_text(encoding="utf-8") == saved.read_text(encoding="utf-8")
    # Update only following a new native KiCad DRC on a revised board.
    data = PCB.read_text(encoding="utf-8").encode()
    assert sha256(data).hexdigest() == "94d697ed0cb397372f9b1d901751eb0d9cef417409e3e103d18f96efb4c67c57"
    record = json.loads((FOLDER / "return_coupon.drc-report").read_bytes())
    assert record["source"] == PCB.name and record["kicad_version"] == "10.0.8"
    assert not record["violations"] and not record["unconnected_items"]


def test_task_matches_force_and_sense_positions():
    raw = read_kicad(PCB, layers=["F.Cu", "B.Cu"], plating_um=25)
    assert not raw["warnings"] and not raw["vias"]
    assert len(raw["pads"]) == len(XY)
    assert {c["layer"] for c in raw["copper"]} == {"F.Cu"}
    assert {c["net"] for c in raw["copper"]} == {"GND"}
    job = json.loads(TASK.read_bytes())
    force, sense = job["contacts"], job["probes"]
    assert len(force) == len(sense) == 3
    for n, endpoint in enumerate(force + sense, 1):
        assert endpoint["pad"] == f"TP{n}.1"
        pad = raw["pads"][endpoint["pad"]]
        shape = Polygon(pad["outline_mm"], pad["holes_mm"])
        assert tuple(shape.centroid.coords[0]) == pytest.approx(XY[endpoint["id"]])
        assert shape.area == pytest.approx(9 if n <= 3 else 2.25)


def test_signed_transfers_and_superposition(result):
    r = result.report
    q = r["quality"]
    assert r["status"] == "ok" and r["hardware_validation"] == "not_established"
    assert len(q["levels"]) == 3
    assert q["levels"][-1]["physical_components"] == 1
    assert q["levels"][-1]["mesh_nodes"] < 150000
    assert not q["variational_bounds"]["available"]
    network = result.network
    assert network.ports == ("power", "analog")
    assert network.observations == ("remote", "local")
    z = network.z_ohm
    h = network.h_ohm
    np.testing.assert_allclose(z, z.T, atol=1e-11)
    assert 0 < z[0, 1] < min(z[0, 0], z[1, 1])
    # Design-state numbers, not readings from a manufactured specimen.
    np.testing.assert_allclose(h * 1e6, [[6016.934, 6069.705], [-52.767, 52.771]], rtol=0.004)
    assert h[1, 0] < 0 < h[1, 1]
    assert (h[0] > 100 * np.abs(h[1])).all()
    rows = {c["id"]: c for c in r["cases"]}
    for row in rows.values():
        assert row["input_power_w"] == pytest.approx(row["dissipated_w"], rel=1e-8)
        assert row["layer_loss_w"]["B.Cu"] == 0
    for label in ("remote", "local"):

        def read(name, label=label):
            return rows[name]["observation_v"][label]

        assert read("power_only") == pytest.approx(-read("power_reversed"), abs=1e-13)
        assert read("analog_only") == pytest.approx(-read("analog_reversed"), abs=1e-13)
        assert read("both") == pytest.approx(-read("both_reversed"), abs=1e-13)
        assert read("both") == pytest.approx(read("power_only") + 0.2 * read("analog_only"), abs=1e-13)
        assert read("balanced") == pytest.approx(read("power_only") + read("analog_only"), abs=1e-13)
        assert read("opposed") == pytest.approx(read("power_only") - read("analog_only"), abs=1e-13)
    assert not rows["balanced"]["observation_sign_resolved"]["local"]
    assert rows["balanced"]["observation_sign_resolved"]["remote"]
    assert abs(rows["opposed"]["observation_v"]["local"]) > abs(
        rows["opposed"]["observation_v"]["remote"]
    )


def test_contact_area_sensitivity(result):
    # Mimic smaller ideal centered clamps without changing the physical pad copper.
    job = json.loads(TASK.read_bytes())
    for p in job["contacts"]:
        x, y = XY[p["id"]]
        del p["pad"]
        p.update(
            layer="F.Cu",
            net="GND",
            outline_mm=[[x - 0.5, y - 0.5], [x + 0.5, y - 0.5], [x + 0.5, y + 0.5], [x - 0.5, y + 0.5]],
        )
    small = solve(job, base_dir=FOLDER)
    assert (
        small.report["provenance"]["geometry_sha256"] == result.report["provenance"]["geometry_sha256"]
    )
    assert (
        small.report["provenance"]["protocol_sha256"] != result.report["provenance"]["protocol_sha256"]
    )
    assert small.network.z_ohm[0, 0] > 1.03 * result.network.z_ohm[0, 0]
    np.testing.assert_allclose(small.network.h_ohm, result.network.h_ohm, rtol=0.0001)


@pytest.fixture(scope="module", params=["power", "analog", "opposed"])
def single(request):
    port = request.param
    return port, solve_file(FOLDER / ("return_" + port + ".json"))


def test_unclamped_third_pad_keeps_copper(single, result):
    port, model = single
    r = model.report
    assert r["status"] == "ok" and model.network.ports == (port,)
    assert r["provenance"]["geometry_sha256"] == result.report["provenance"]["geometry_sha256"]
    assert r["provenance"]["protocol_sha256"] != result.report["provenance"]["protocol_sha256"]
    job = json.loads((FOLDER / ("return_" + port + ".json")).read_bytes())
    assert len(job["contacts"]) == 2
    assert {c["id"] for c in job["contacts"]} == {r["ports"][0]["positive"], r["ports"][0]["negative"]}
    rows = {row["id"]: row for row in r["cases"]}
    volts = rows["forward"]["observation_v"]
    parent = {"power": "power_only", "analog": "analog_only", "opposed": "opposed"}[port]
    reference = next(row for row in result.report["cases"] if row["id"] == parent)
    for name in ("remote", "local"):
        assert volts[name] == pytest.approx(-rows["reverse"]["observation_v"][name], abs=1e-13)
        assert volts[name] == pytest.approx(reference["observation_v"][name], abs=1e-9)
        assert rows["forward"]["observation_sign_resolved"][name]
    if port == "opposed":
        assert volts["local"] < volts["remote"] < 0
    else:
        assert volts["remote"] > abs(volts["local"])
        assert (volts["local"] < 0) == (port == "power")


@pytest.mark.parametrize("sense", ["remote", "local"])
def test_freeze_records_wiring(single, tmp_path, sense):
    port, result = single
    dest = tmp_path / "dry"
    freeze(
        result.report,
        dest,
        port=port,
        observation=sense,
        board_family="C0",
        batch_id="demo",
        specimen_id="demo",
        variant=sense,
        task_id=port,
        role="dry_run",
    )
    frozen = json.loads((dest / "prediction.json").read_bytes())
    keys = ("force_pos", "force_neg", "sense_pos", "sense_neg")
    force = ["POWER", "ANALOG"] if port == "opposed" else [port.upper(), "STAR"]
    assert [frozen["fixed"][key] for key in keys] == [*force, "ADC", sense.upper()]
    network = result.network
    h = network.h_ohm[network.observations.index(sense), network.ports.index(port)]
    assert frozen["transfer_ohm"] == pytest.approx(h)
