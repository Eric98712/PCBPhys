"""Board-file, geometry and simulated four-wire checks for the unbuilt D0 coupon."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest
from examples.coupon.generate import generate
from shapely import Polygon

from pcbphys.blind import freeze
from pcbphys.evaluate import solve_file
from pcbphys.kicad import read_kicad

FOLDER = Path(__file__).parents[1] / "examples" / "coupon"
PCB = FOLDER / "four_wire.kicad_pcb"
TASK = FOLDER / "four_wire.json"


@pytest.fixture(scope="module")
def analysis():
    return solve_file(TASK)


def test_native_board_and_local_pads_match_generator(tmp_path):
    generate(tmp_path)
    for fn in [
        "four_wire.kicad_pcb",
        "fp-lib-table",
        "CouponPads.pretty/Contact_3.0mm.kicad_mod",
        "CouponPads.pretty/Contact_1.5mm.kicad_mod",
    ]:
        assert (tmp_path / fn).read_text(encoding="utf-8") == (FOLDER / fn).read_text(encoding="utf-8")


def test_archived_drc_is_for_the_reviewed_draft():
    # A changed board must be checked again using the CLI, per docs/coupon.md.
    # Normalize CRLF to LF to tolerate git's platform-specific line endings.
    source = PCB.read_text(encoding="utf-8").encode()
    assert (
        sha256(source).hexdigest() == "8e68ee8098da97d4e983f14f933b3a374f95345f32aa954c74439e4a594d60a1"
    )
    report = json.loads((FOLDER / "four_wire.drc-report").read_bytes())
    assert report["source"] == PCB.name
    assert report["kicad_version"] == "10.0.8"
    assert report["violations"] == []
    assert report["unconnected_items"] == []


def test_accessible_contacts_and_barrels():
    board = read_kicad(PCB, layers=["F.Cu", "B.Cu"], plating_um=25)
    assert not board["warnings"]
    assert len(board["pads"]) == 12
    for k, (net, y) in enumerate([("CAL", 70), ("A", 84), ("B", 98)]):
        for index, (x, dy, side) in enumerate(
            [(104, 0, 3), (114, -4, 1.5), (146, -4, 1.5), (156, 0, 3)], 1
        ):
            pad = board["pads"][f"TP{4 * k + index}.1"]
            assert pad["net"] == net and pad["layer"] == "F.Cu"
            shape = Polygon(pad["outline_mm"], pad["holes_mm"])
            assert shape.centroid.x == pytest.approx(x)
            assert shape.centroid.y == pytest.approx(y + dy)
            assert shape.area == pytest.approx(side**2)
    assert [v["at_mm"] for v in board["vias"]] == [[125, 98], [135, 98]]
    assert all(v["drill_mm"] == 0.5 and v["net"] == "B" for v in board["vias"])


def test_three_independent_signed_measurements(analysis):
    report = analysis.report
    assert report["status"] == "ok"
    assert report["hardware_validation"] == "not_established"
    assert report["quality"]["levels"][-1]["physical_components"] == 3
    assert analysis.network.ports == analysis.network.observations == ("CAL", "A", "B")
    z, h = analysis.network.z_ohm, analysis.network.h_ohm
    np.testing.assert_allclose(h - np.diag(np.diag(h)), 0, atol=1e-13)
    np.testing.assert_allclose(z - np.diag(np.diag(z)), 0, atol=1e-13)
    # Regression targets are numerical predictions, never measured resistance.
    np.testing.assert_allclose(np.diag(h) * 1e3, [7.877521, 14.205006, 9.176217], rtol=0.003)
    assert 0 < h[0, 0] < h[2, 2] < h[1, 1]
    assert np.all(np.diag(z) > np.diag(h))
    ideal = 1.724e-8 * 32 / (35e-6 * 2)
    assert h[0, 0] == pytest.approx(ideal, rel=0.001)
    cases = {row["id"]: row for row in report["cases"]}
    forward, reverse = cases["all_forward"], cases["all_reverse"]
    for i, key in enumerate(("cal_only", "neck_only", "vias_only")):
        for j, net in enumerate(analysis.network.ports):
            assert cases[key]["observation_v"][net] == pytest.approx(0.1 * h[j, i], abs=1e-12)
            assert forward["observation_v"][net] == pytest.approx(-reverse["observation_v"][net])
    np.testing.assert_allclose([v["current_a"] for v in forward["links"]], [0.1, -0.1], atol=1e-9)
    for case in (forward, reverse):
        assert case["input_power_w"] == pytest.approx(case["dissipated_w"], rel=1e-8)


@pytest.mark.parametrize("channel", ["CAL", "A", "B"])
def test_blind_freeze_links_the_correct_force_and_sense_pair(tmp_path, analysis, channel):
    freeze(
        analysis.report,
        tmp_path / channel,
        port=channel,
        observation=channel,
        board_family="D0",
        batch_id="synthetic",
        specimen_id="fixture",
        variant=channel,
        task_id="dry",
        role="dry_run",
    )
    fixed = json.loads((tmp_path / channel / "prediction.json").read_bytes())["fixed"]
    assert [fixed[key] for key in ("force_pos", "force_neg", "sense_pos", "sense_neg")] == [
        f"{channel}_{role}" for role in ("F+", "F-", "S+", "S-")
    ]
