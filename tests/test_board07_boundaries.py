"""Model exclusions preserve unrelated results and never modify a saved design."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from pcbphys import board
from pcbphys.board.__main__ import main
from pcbphys.board.report import render_html
from pcbphys.contract import decode, digest
from pcbphys.jlceda.reader import _parts

EX = Path(__file__).resolve().parents[1] / "examples" / "board"


def request(stem="mixed", *keys):
    data = decode((EX / f"{stem}.json").read_bytes())
    if keys:
        data["analyses"] = {k: data["analyses"][k] for k in keys}
    return data


def edit(tmp_path, job, uid, *, kind=None, drop=False, **changes):
    design = tmp_path / job["project"]
    content = (EX / job["project"]).read_text(encoding="utf-8")
    rows = []
    for line in content.splitlines():
        head, row = _parts(line)
        if head.get("id") == uid:
            if drop:
                continue
            row.update(changes)
            if kind:
                head["type"] = kind
            line = json.dumps(head) + "||" + json.dumps(row) + "|"
        rows.append(line)
    design.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return design


def test_missing_reference_preserves_independent_dc_and_blocks_snp(tmp_path, capsys):
    job = request("mixed", "channel", "rail")
    project = tmp_path / "pcb"
    project.mkdir()
    design = edit(project, job, "face070000000002", path=[["R", 100, 1800, 500, 1700, 0, 0]])
    snapshot = design.read_bytes()
    task = project / "job.json"
    task.write_text(json.dumps(job), encoding="utf-8")
    snp = tmp_path / "board.s2p"
    path = tmp_path / "report.json"
    assert main([str(task), "-o", str(path), "--touchstone", str(snp)]) == 3
    assert not snp.exists() and "abstained" in capsys.readouterr().err
    report = decode(path.read_bytes())
    assert report["status"] == "partial" and report["verdict"] == "fail"
    assert report["analyses"]["rail"]["status"] == "ok"
    bad = report["analyses"]["channel"]
    assert bad["result"] is None and bad["reasons"] == ["reference_gap"]
    assert bad["markers"][0]["layer"] == 15 and bad["markers"][0]["at_mm"]
    assert design.read_bytes() == snapshot
    assert "reference_gap" in render_html(report)
    with pytest.raises(ValueError, match="unaccepted"):
        board.write_touchstone(report, snp)


def test_project_index_selects_one_board_and_reports_project_hash():
    job = request("mixed", "channel")
    job.update(project="../jlceda/Probe/Probe.eprj3", pcb="Slot")
    job["analyses"]["channel"]["nets"] = ["DATA"]
    report = board.solve(job, base_dir=EX)
    assert report["status"] == "abstain" and report["verdict"] == "inconclusive"
    assert report["board"]["project_sha256"] and report["board"]["title"] == "Slot"
    assert report["markers"][0]["at_mm"] == [34.29, 24.13]
    job["pcb"] = "Step"
    ok = board.solve(job, base_dir=EX)
    assert ok["status"] == "ok"
    assert ok["board"]["project_sha256"] == report["board"]["project_sha256"]
    assert ok["board"]["board_sha256"] != report["board"]["board_sha256"]


@pytest.mark.parametrize(
    ("uid", "change", "code"),
    [
        ("face070000000033", {"drop": True}, "model_or_input_error"),
        ("face070000000033", {"netName": "GND"}, "copper_short"),
        ("face070000000033", {"kind": "FUTURE_COPPER_CUT"}, "unsupported_object"),
        ("face070000000033", {"width": 0}, "invalid_line"),
        ("face070000000031", {"padAngle": 45}, "unsupported_pad"),
        ("face070000000032", {"drop": True}, "missing_pad"),
        ("face070000000002", {"kind": "POUR"}, "unresolved_copper"),
        (
            "face070000000002",
            {"path": [["R", 100, 1800, 2500, 1700, 0, 0], ["R", 600, 600, 40, 40, 0, 0]]},
            "unresolved_copper",
        ),
    ],
)
def test_no_fabricated_copper_or_connectivity(tmp_path, uid, change, code):
    job = request("mixed", "rail")
    edit(tmp_path, job, uid, **change)
    row = board.solve(job, base_dir=tmp_path)["analyses"]["rail"]
    assert row["status"] == "abstain" and row["reasons"] == [code]
    assert row["result"] is None and row["checks"] == []
    if code == "model_or_input_error":
        assert "disconnected physical islands" in row["detail"]
    else:
        assert row["markers"][0]["object_id"] == uid


@pytest.mark.parametrize(
    "change",
    [{"viaType": "BLIND"}, {"ruleName": "custom"}, {"unusedInnerLayers": [15]}, {"viaDiameter": 5}],
)
def test_via_span_and_diameter_must_be_known(tmp_path, change):
    job = request("via")
    edit(tmp_path, job, "face070000000035", **change)
    report = board.solve(job, base_dir=tmp_path)
    assert report["status"] == "abstain"
    marker = report["markers"][0]
    assert marker["reason"] in {"unsupported_via", "invalid_via"}
    assert marker["at_mm"] == pytest.approx([31.75, 7.62])


def test_via_plating_not_inferred_and_single_mesh_refused():
    job = request("via")
    req = job["analyses"]["rail"]
    req.pop("plating_um")
    row = board.solve(job, base_dir=EX)["analyses"]["rail"]
    assert row["reasons"] == ["missing_or_invalid_plating"]
    req["plating_um"] = 25
    req["settings"]["levels"] = 1
    row = board.solve(job, base_dir=EX)["analyses"]["rail"]
    assert row["status"] == "abstain" and "mesh_refinement_missing" in row["reasons"]
    assert not row["markers"] and not row["checks"]


def test_partial_reuses_only_accepted_si_and_conservative_limit_decisions(tmp_path):
    job = request("mixed", "rail", "channel")
    job["analyses"]["rail"]["contacts"][1]["pad_id"] = "missing"
    job["analyses"]["channel"]["limits"] = {"max_s11_abs": 0.379071}
    full = board.solve(job, base_dir=EX)
    assert full["status"] == "partial" and full["verdict"] == "inconclusive"
    si = full["analyses"]["channel"]
    assert si["status"] == "ok" and si["verdict"] == "inconclusive"
    assert not si["markers"]
    out = tmp_path / "valid.s2p"
    board.write_touchstone(full, out)
    assert out.exists()
    # Even a recomputed enclosing digest cannot legitimize a different SI source snapshot.
    full["board"]["board_sha256"] = "1" * 64
    full["result_sha256"] = digest({k: v for k, v in full.items() if k != "result_sha256"})
    with pytest.raises(ValueError, match="differs"):
        board.write_touchstone(full, tmp_path / "swapped.s2p")


def test_ambiguity_multiple_si_tasks_and_escaped_report(tmp_path):
    job = request("mixed", "channel")
    job["name"] = '</title><script>alert("anything")</script>'
    job["analyses"]["<other>"] = copy.deepcopy(job["analyses"]["channel"])
    job["analyses"]["<other>"].update(reverse=True, limits=None)
    report = board.solve(job, base_dir=EX)
    assert report["analyses"]["<other>"]["verdict"] == "not_evaluated"
    html = render_html(report)
    assert "<script>" not in html and "<other>" not in html and "&lt;other&gt;" in html
    with pytest.raises(ValueError, match="exactly one"):
        board.write_touchstone(report, tmp_path / "ambiguous.s2p")
    assert not (tmp_path / "ambiguous.s2p").exists()
    board.write_touchstone(report, tmp_path / "reverse.s2p", analysis="<other>")
    assert (tmp_path / "reverse.s2p").exists()


def test_observation_polarity_temperature_and_multiple_cases():
    job = request("mixed", "rail")
    dc = job["analyses"]["rail"]
    dc.update(
        temperature_c=70,
        probes=[{"id": "sense", "pad_id": "face070000000032"}],
        observations=[{"id": "reverse", "positive": "sense", "negative": "source"}],
        max_observation_mv={"reverse": 30},
    )
    dc["cases"].append({"id": "reverse", "currents_a": {"rail": -1}})
    row = board.solve(job, base_dir=EX)["analyses"]["rail"]
    assert row["status"] == "ok"
    pos, neg = row["result"]["cases"]
    resistance = 1.724e-8 * (1 + 0.00393 * 50) * (1500 / 40) / 35e-6
    assert pos["observation_v"]["reverse"] == pytest.approx(-2 * resistance)
    assert neg["port_v"]["rail"] == pytest.approx(-resistance)
    assert [c["verdict"] for c in row["checks"]] == ["fail", "fail", "pass", "pass"]
    assert row["markers"][1]["locations"][0]["object_id"] == "face070000000032"


def test_active_source_change_invalidates_entire_run(tmp_path, monkeypatch):
    job = request("mixed", "rail")
    design = edit(tmp_path, job, "face070000000033")
    original = board.analyze

    def changed(*args):
        value = original(*args)
        with design.open("ab") as f:
            f.write(b"\n")
        return value

    monkeypatch.setattr(board, "analyze", changed)
    with pytest.raises(ValueError, match="source changed"):
        board.solve(job, base_dir=tmp_path)


@pytest.mark.parametrize(
    "override",
    [
        {"nets": ["GND"]},
        {"signal_layer": "F.Cu"},
        {"signal_layer": True},
        {"signal_layer": 13},
        {"side_er": 4},
        {"port_inset_mm": 1},
        {"limits": {"max_next_abs": 0.1}},
        {"sweep": {"stop_hz": 1e9, "points": 1}},
        {"project": "unrelated.epcb2"},
    ],
)
def test_task_cannot_override_source_or_bypass_port_contract(override):
    task = request("mixed", "channel")
    task["analyses"]["channel"].update(override)
    with pytest.raises(ValueError):
        board.solve(task, base_dir=EX)


def test_clearance_and_grid_refusals():
    task = request("mixed", "channel")
    channel = task["analyses"]["channel"]
    channel.update(clearance_mm=0.1)
    row = board.solve(task, base_dir=EX)["analyses"]["channel"]
    assert row["reasons"] == ["insufficient_reference_clearance"]
    channel.update(clearance_mm=1.1, sweep={"stop_hz": 6e9, "points": 2})
    row = board.solve(task, base_dir=EX)["analyses"]["channel"]
    assert "coarse_frequency_grid" in row["reasons"]
    assert row["status"] == "abstain" and not row["checks"] and not row["markers"]


def test_missing_via_bore_definition_refuses_drill_guess():
    job = request("via")
    job["analyses"]["rail"].pop("hole_diameter")
    result = board.solve(job, base_dir=EX)
    assert result["status"] == "abstain"
    assert result["markers"][0]["reason"] == "unknown_hole_diameter"


def test_remote_pad_is_screened_near_pad_blocks_channel(tmp_path):
    job = request("mixed", "channel")
    uid = "face070000000021"
    edit(tmp_path, job, uid, layerId=1, centerY=300)
    channel = board.solve(job, base_dir=tmp_path)["analyses"]["channel"]
    assert channel["status"] == "ok"
    assert channel["mapping"]["screened_outside_signal_clearance"] == [uid]
    edit(tmp_path, job, uid, layerId=1, centerY=950)
    channel = board.solve(job, base_dir=tmp_path)["analyses"]["channel"]
    assert channel["status"] == "abstain"
    assert channel["reasons"] == ["nearby_copper"]
    assert channel["markers"][0]["object_id"] == uid


def test_active_copper_net_name_overrides_declaration_only_for_inventory(tmp_path):
    job = request("mixed")
    job.pop("analyses")
    edit(tmp_path, job, "face070000000016", netName="UNLABELLED")
    report = board.solve(job, base_dir=tmp_path)
    assert "UNLABELLED" in report["discovery"]["unclassified"]
    sense = next(n for n in report["critical_nets"] if n["net"] == "ADC_SENSE")
    assert sense["object_counts"] == {} and sense["straight_length_mm"] == 0
    assert not report["markers"]
