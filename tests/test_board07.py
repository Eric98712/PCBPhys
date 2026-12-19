"""Independent physical checks and source integrity for mixed EasyEDA and KiCad reports."""

from __future__ import annotations

import copy
import json
import math
from hashlib import sha256
from pathlib import Path

import jsonschema
import numpy as np
import pytest

from pcbphys import board
from pcbphys.board.__main__ import main
from pcbphys.board.report import render_html
from pcbphys.contract import decode, digest
from pcbphys.si.export import accepted_arrays

EX = Path(__file__).resolve().parents[1] / "examples" / "board"


def request(stem="mixed", *ids):
    job = decode((EX / f"{stem}.json").read_bytes())
    if ids:
        job["analyses"] = {key: job["analyses"][key] for key in ids}
    return job


def fingerprint(path):
    return sha256(path.read_bytes()).hexdigest()


@pytest.fixture(scope="module")
def samples():
    return {path.stem: board.solve_file(path) for path in EX.glob("*.json")}


@pytest.mark.parametrize("stem", ["mixed", "via", "kicad"])
def test_examples_schema_and_provenance(stem, samples):
    report = samples[stem]
    job = request(stem)
    jsonschema.validate(job, board.schema_for("request"))
    jsonschema.validate(report, board.schema_for("result"))
    ident = fingerprint(EX / job["project"])
    assert report["board"]["board_sha256"] == ident
    assert report["status"] == "ok" and report["verdict"] == "fail"
    assert report["hardware_validation"] == "not_established"
    assert report["provenance"]["code_sha256"] == board.code_hash()
    assert report["provenance"]["input_sha256"] == digest(
        board.BoardTask.model_validate(job).model_dump()
    )
    assert report["result_sha256"] == digest({k: v for k, v in report.items() if k != "result_sha256"})
    assert set(report["analyses"]) == set(job["analyses"])
    assert all(m["root_cause"] is None for m in report["markers"])
    for entry in report["analyses"].values():
        assert entry["board_sha256"] == ident
        assert entry["status"] == "ok"
        nested = entry["result"]
        assert nested["result_sha256"] == digest(
            {k: v for k, v in nested.items() if k != "result_sha256"}
        )
    html = render_html(report)
    assert "PCBPhys" in html and ident in html and "<svg" in html
    assert "<script" not in html
    if stem == "mixed":
        assert (
            "PRBS7 双 UI 眼图" in html and "最大 |Z| / 目标值" in html and "|S₁₁| · 线性频率轴" in html
        )


def test_analytical_dc_voltage_and_coordinates(samples):
    result = samples["mixed"]
    assert result["board"]["layer_order"] == [1, 15, 16, 2]
    entries = result["analyses"]
    assert {item["kind"] for item in entries.values()} == {"si", "dc", "eye", "pdn"}
    dc = entries["rail"]
    # The equipotential pad edges on this coupon are 1500 mil apart on a 40 mil uniform rail.
    r = 1.724e-8 * (1500 / 40) / 35e-6
    assert dc["result"]["z_ohm"][0][0] == pytest.approx(r, rel=1e-9)
    assert dc["checks"][0]["value"] == pytest.approx(2 * r * 1e3, rel=1e-9)
    assert dc["result"]["cases"][0]["dissipated_w"] == pytest.approx(4 * r, rel=1e-9)
    assert dc["result"]["specification"]["layers"][-1]["z_mm"] == pytest.approx(0.5725)
    (marker,) = dc["markers"]
    pos, neg = marker["locations"]
    assert pos["object_id"] == "face070000000031" and neg["object_id"] == "face070000000032"
    assert pos["at_mm"] == pytest.approx([11.43, 7.62])
    assert neg["at_mm"] == pytest.approx([52.07, 7.62])
    assert {pos["layer"], neg["layer"]} == {"2"}
    assert entries["plane"]["mapping"]["port_projection"].startswith("virtual_uniform")
    assert entries["plane"]["markers"][0]["object_id"] == "face070000000022"


def test_via_matches_analytical_wall_resistance(samples):
    report = samples["via"]["analyses"]["rail"]["result"]
    (link,) = report["links"]
    assert link["kind"] == "via" and link["id"] == "face070000000035"
    # 1 mm dielectric + two half-thickness copper foils, circular annulus.
    length = 1.035e-3
    thickness = 25e-6
    area = math.pi * thickness * (12 * 25.4e-6 + thickness)
    assert link["resistance_ohm"] == pytest.approx(1.724e-8 * length / area, rel=1e-12)
    assert link["a_per_a"] == pytest.approx([1.0], abs=1e-9)
    assert report["cases"][0]["links"][0]["current_a"] == pytest.approx(2.0, abs=1e-9)


def test_sweep_against_independent_lossless_abcd_and_touchstone(samples, tmp_path):
    full = samples["mixed"]
    row = full["analyses"]["channel"]
    si = row["result"]
    assert [s["width_mm"] for s in si["sections"]] == pytest.approx([0.254, 0.1016, 0.254])
    assert [s["length_mm"] for s in si["sections"]] == pytest.approx([15.24, 20.32, 15.24])
    assert si["geometry"]["reference_layers"] == ["15"]
    assert row["mapping"]["reference_planes"][0]["fill_ids"] == ["face070000000002"]
    assert si["geometry"]["slices"][1][0]["uuid"] == "face070000000012"
    f, s = accepted_arrays(si)
    for index in [0, 23, 119, -1]:
        transfer = np.eye(2, dtype=complex)
        for section in si["sections"]:
            z = section["z_quasistatic_ohm"][0]
            phase = (
                2
                * math.pi
                * f[index]
                * section["length_mm"]
                * 1e-3
                * math.sqrt(section["effective_er"][0])
                / 299792458
            )
            c, t = math.cos(phase), 1j * math.sin(phase)
            transfer = transfer @ np.array([[c, z * t], [t / z, c]])
        (a, b), (c, d) = transfer
        denom = a + b / 50 + c * 50 + d
        assert s[index, 0, 0] == pytest.approx((a + b / 50 - c * 50 - d) / denom, abs=1e-11)
        assert s[index, 1, 0] == pytest.approx(2 / denom, abs=1e-11)
    location = row["markers"][1]["locations"][0]
    assert location["object_id"] == "face070000000012"
    assert location["start_mm"] == [24.13, 24.13] and location["end_mm"] == [44.45, 24.13]
    assert row["markers"][0]["frequency_hz"] == f[np.argmax(abs(s[:, 0, 0]))]
    out = tmp_path / "channel.s2p"
    board.write_touchstone(full, out)
    table = np.loadtxt(out, skiprows=4)
    assert np.array_equal(f, table[:, 0])
    assert np.array_equal((table[:, 1::2] + 1j * table[:, 2::2]).reshape(-1, 2, 2), s.transpose(0, 2, 1))
    changed = copy.deepcopy(full)
    changed["analyses"]["channel"]["result"]["metrics"]["max_s11_abs"] = 0
    with pytest.raises(ValueError, match="digest"):
        board.write_touchstone(changed, tmp_path / "wrong.s2p")
    assert not (tmp_path / "wrong.s2p").exists()


def test_easyeda_pair_direction_modal_transform_and_four_port_file(tmp_path):
    task = request("mixed", "channel")
    task["analyses"]["channel"].update(
        nets=["USB_D+", "USB_D-"],
        reverse=True,
        limits={
            "max_sdd11_abs": 0.05,
            "max_fext_abs": 0.07,
            "max_next_abs": 0.05,
            "max_differential_insertion_loss_db": 0.01,
            "max_impedance_error_ohm": 0.1,
        },
    )
    full = board.solve(task, base_dir=EX)
    row = full["analyses"]["channel"]
    assert row["status"] == "ok" and len(row["markers"]) == 5
    raw = row["result"]
    f, s = accepted_arrays(raw)
    assert raw["geometry"]["slices"][0][0]["start_mm"] == [59.69, 34.29]
    assert raw["port_order"] == ["near1", "near2", "far1", "far2"]
    dd11 = (s[:, 0, 0] - s[:, 1, 0] - s[:, 0, 1] + s[:, 1, 1]) / 2
    assert raw["metrics"]["max_sdd11_abs"] == pytest.approx(max(abs(dd11)), abs=1e-12)
    n, fext = row["markers"][:2]
    assert n["locations"][0]["net"] == "USB_D-" and n["locations"][0]["at_mm"][0] == 59.69
    assert fext["locations"][0]["at_mm"][0] == 8.89
    assert row["checks"][-1]["nominal_impedance_ohm"] == pytest.approx(
        2 * raw["sections"][0]["z_quasistatic_ohm"][1]
    )
    path = tmp_path / "pair.s4p"
    board.write_touchstone(full, path)
    numbers = np.fromstring(" ".join(path.read_text().splitlines()[4:]), sep=" ").reshape(-1, 33)
    assert np.array_equal(numbers[:, 0], f)
    assert np.array_equal((numbers[:, 1::2] + 1j * numbers[:, 2::2]).reshape(-1, 4, 4), s)


def test_kicad_shared_snapshot_and_supporting_evidence(samples):
    r = samples["kicad"]
    assert r["board"]["y_axis"] == "down"
    dc = r["analyses"]["continuity"]
    si = r["analyses"]["channel"]
    assert dc["result"]["provenance"]["kicad_sha256"] == si["result"]["geometry"]["board_sha256"]
    assert dc["mapping"]["terminals"]["source"]["at_mm"] == pytest.approx([100, 76])
    assert dc["mapping"]["terminals"]["source"]["object_id"] == "P0A.1"
    assert si["markers"][0]["locations"][0]["object_id"] == "8566470e-7c34-5736-aed1-b3305fb3ca28"
    agg = next(n for n in r["critical_nets"] if n["net"] == "AGG")
    assert agg["parallel_neighbors"]["VIC"]["overlap_mm"] == 50
    assert agg["parallel_neighbors"]["VIC"]["gap_mm"] == 0.6


def test_critical_discovery_has_no_excitation_or_physical_verdict():
    job = request()
    job.pop("analyses")
    report = board.solve(job, base_dir=EX)
    assert report["analyses"] == {} and not report["markers"] and report["verdict"] == "not_evaluated"
    assert report["discovery"]["mode"] == "heuristic_review_only"
    nets = {n["net"]: n for n in report["critical_nets"]}
    assert len(nets) == 7
    assert "clock" in nets["SPI_CLK"]["roles"]
    assert "multiple_widths" in nets["SPI_CLK"]["evidence"]
    assert "supply" in nets["+3V3"]["roles"] and "sense" in nets["ADC_SENSE"]["roles"]
    assert "return" in nets["GND"]["roles"]
    assert nets["USB_D+"]["pair_candidates"] == {"USB_D-": "declared_pair"}
    assert nets["USB_D+"]["parallel_neighbors"]["USB_D-"]["gap_mm"] == pytest.approx(0.254)
    assert "仅列出候选网络" in render_html(report)


@pytest.mark.parametrize("stem", ["mixed", "via", "kicad"])
def test_native_same_source_physics_and_decisions(stem, samples, native_core):
    with native_core.activate():
        actual = board.solve_file(EX / f"{stem}.json")
    expected = samples[stem]
    assert actual["provenance"]["backend"] == native_core.identity
    assert actual["status"] == expected["status"] and actual["verdict"] == expected["verdict"]
    assert actual["critical_nets"] == expected["critical_nets"]
    assert [m["kind"] for m in actual["markers"]] == [m["kind"] for m in expected["markers"]]
    for key, entry in actual["analyses"].items():
        ref = expected["analyses"][key]
        assert entry["verdict"] == ref["verdict"] and entry["board_sha256"] == ref["board_sha256"]
        assert [x["value"] for x in entry["checks"]] == pytest.approx(
            [x["value"] for x in ref["checks"]], rel=2e-7, abs=1e-9
        )
        if entry["kind"] == "si":
            np.testing.assert_allclose(
                accepted_arrays(entry["result"])[1], accepted_arrays(ref["result"])[1], atol=1e-9
            )
        if entry["kind"] == "pdn":
            assert entry["result"]["probes"][0]["peak_mohm"] == pytest.approx(
                ref["result"]["probes"][0]["peak_mohm"], rel=2e-7
            )


def test_cli_detaches_reports_and_schema(tmp_path):
    out, html, snp = tmp_path / "one.json", tmp_path / "one.html", tmp_path / "one.s2p"
    before = {p: fingerprint(p) for p in EX.iterdir() if p.is_file()}
    assert (
        main([str(EX / "mixed.json"), "-o", str(out), "--html", str(html), "--touchstone", str(snp)])
        == 0
    )
    assert json.loads(out.read_bytes())["verdict"] == "fail"
    assert html.is_file() and snp.is_file()
    assert main([str(EX / "mixed.json"), "--touchstone", str(EX / "in_project.s2p")]) == 2
    assert main([str(EX / "mixed.json"), "-o", str(EX / "mixed.json")]) == 2
    assert main([str(EX / "mixed.json"), "--touchstone", str(tmp_path / "wrong.s4p")]) == 2
    assert before == {p: fingerprint(p) for p in EX.iterdir() if p.is_file()}
    for kind in ("request", "result"):
        path = tmp_path / (kind + ".json")
        assert main(["--schema", kind, "-o", str(path)]) == 0
        assert json.loads(path.read_bytes()) == board.schema_for(kind)
