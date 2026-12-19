"""Ensure the offline viewer has the same engineering data as the local API."""

from __future__ import annotations

from pathlib import Path

import pytest
from tools import review_audit, review_demo

from pcbphys.contract import decode

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "artifacts/review"


def test_offline_report_matches_local_replay_without_native_tools(monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("Offline evidence replay must not launch any external applications")

    monkeypatch.setattr(review_demo.subprocess, "run", unexpected)
    review = review_audit.audit_review()["review"]
    assert review["board_bytes_unchanged"] and review["hardware_validation"] == "not_established"
    assert review["mixed_reviews"] == {"total": 7, "ok": 6, "invalid": 0, "fail": 3, "abstain": 1}
    assert review["archived_format_checks"] == 5 and review["fixed_layout_variants"] == 9
    assert review["eye_cases"] == 3 and review["eye_finest_max_waveform_difference_v"] < 2e-5
    assert review["native_eye_samples"] == 292608
    assert review["native_eye_matrix_entries"] == 102228
    assert review["native_eye_max_abs_v"] < 1e-11
    assert review["native_eye_checks"] == 34 and review["native_eye_markers"] == 10
    assert review["pdn_grid_elements"] == 490 and review["pdn_ngspice_decks"] == 31
    assert review["pdn_grid_max_relative_complex_difference"] < 0.001
    assert review["native_max_difference_ohm"] < 1.1e-13
    assert review["standalone_adaptive_entries"] > 1000
    assert review["adaptive_cases"] == 100 and review["adaptive_limits"] > 100000
    assert review["adaptive_observations"] == 125
    assert review["adaptive_analytic_max_relative_difference"] < 1e-5


def test_only_one_single_frequency_sense_pass_and_all_sampled_bands_fail():
    data = decode((FOLDER / "results.json").read_bytes())
    scenarios = data["fixed_layout_variants"]
    assert len({row["task_sha256"] for row in scenarios}) == 9
    seen = []
    for row in scenarios:
        probe = next(p for p in row["probes"] if p["observe"] == "SENSE")
        assert probe["target_mohm"] == 25
        assert probe["band_verdict"] == "fail" and probe["worst_ratio"] > 1
        if probe["at_13mhz_verdict"] == "pass":
            seen.append((row["c_nf"], row["l_nh"]))
            assert probe["at_13mhz_mohm"] + probe["at_13mhz_bound_mohm"] < 25
        else:
            assert probe["at_13mhz_verdict"] == "fail"
            assert probe["at_13mhz_mohm"] - probe["at_13mhz_bound_mohm"] > 25
        marker = next(m for m in row["markers"] if m["port"] == "SENSE")
        assert marker["root_cause"] is None and marker["at_mm"] == [44.704, 38.608]
        assert marker["drive_mm"] == [50.546, 17.399]
    assert seen == [(140, 1.2)]


def test_timed_requests_preserve_board_and_change_analysis_conditions():
    cases = decode((FOLDER / "latency.json").read_bytes())["cases"]
    assert cases["step"]["distinct_scenarios"] == cases["plane"]["distinct_scenarios"] == 61
    assert cases["slot"]["distinct_scenarios"] == 1
    assert cases["slot"]["verdict_counts"] == {"inconclusive": 61}
    assert cases["plane"]["max_peak_delta_mohm"] < 1e-7
    assert cases["plane"]["backend"].startswith("cpp17/2:")
    assert cases["step"]["backend"].startswith("cpp17/si1:")
    assert cases["step"]["matched_checks"] == 305
    assert cases["step"]["matched_markers"] == 122
    assert max(cases["step"]["max_eye_delta"].values()) < 1e-10


def test_native_eye_audit_rejects_inconsistent_circuit_and_sampling_claims():
    def load(name):
        return decode((ROOT / "artifacts" / name).read_bytes())

    reference = load("eye/reference.json")
    stats = load("review/results.json")
    cpp = load("eye/native.json")
    cpp["ngspice"]["cases"]["step"][-1]["netlist_sha256"] = "a" * 64
    with pytest.raises(ValueError, match="netlist"):
        review_audit._native_eye(cpp, reference, stats)
    cpp = load("eye/native.json")
    cpp["cases"]["eye/step"]["samples"] = 1
    with pytest.raises(ValueError, match="samples"):
        review_audit._native_eye(cpp, reference, stats)
    cpp = load("eye/native.json")
    cpp["timing"][0]["prepared"]["native_ms"].pop()
    with pytest.raises(ValueError, match="prepared samples"):
        review_audit._native_eye(cpp, reference, stats)


def test_demo_display_binds_raw_ids_to_copper_and_planes():
    stats = decode((FOLDER / "results.json").read_bytes())
    data = review_audit._page(FOLDER / "index.html", stats)
    case = data["cases"]["step"]
    assert case["board"]["layer_order"] == [1, 15, 16, 2]
    observation, section = case["markers"]
    mid = section["locations"][0]
    line = next(p for p in case["drawing"]["lines"] if p["uuid"] == mid["uuid"])
    assert line["width"] == pytest.approx(0.1016)
    assert sorted([line["start"], line["end"]]) == [mid["start_mm"], mid["end_mm"]]
    assert observation["locations"][0]["at_mm"] == [59.69, 24.13]
    assert case["metrics"]["height_v"] < 0.94 < data["cases"]["control"]["metrics"]["height_v"]
    slot = data["cases"]["slot"]
    assert slot["markers"][0]["kind"] == "model_exclusion"
    assert slot["markers"][0]["layer"] == 15 and "eye" not in slot
    assert data["cases"]["plane"]["result_sha256"] == data["variants"][4]["result_sha256"]


def test_reject_stale_html_and_misleading_stats(tmp_path):
    path = tmp_path / "index.html"
    stats = decode((FOLDER / "results.json").read_bytes())
    path.write_bytes((FOLDER / "index.html").read_bytes() + b" ")
    with pytest.raises(ValueError, match="HTML bytes"):
        review_audit._page(path, stats)
    stats["cases"]["slot"]["verdict"] = "pass"
    with pytest.raises(ValueError, match="evidence mismatch"):
        review_audit._checked(stats)


def test_generator_will_not_write_into_the_source_project(monkeypatch):
    monkeypatch.setattr("sys.argv", ["review_demo.py", "--out", str(review_demo.SOURCE / "Probe")])
    with pytest.raises(ValueError, match="detached"):
        review_demo.main()
