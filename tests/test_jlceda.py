"""Saved EasyEDA Pro data: IDs, units, exclusions and read-only guarantees."""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
from pathlib import Path

import jsonschema
import pytest

from pcbphys.contract import decode, digest
from pcbphys.jlceda import JlcTask, read_board, solve, solve_file
from pcbphys.jlceda.__main__ import main
from pcbphys.jlceda.geometry import Exclusion, polygon, stack
from pcbphys.jlceda.reader import Board, records
from pcbphys.jlceda.report import render_html

EX = Path(__file__).resolve().parents[1] / "examples/jlceda"
INDEX = EX / "Probe/Probe.eprj3"


def request(case):
    return decode((EX / f"{case}.jlc").read_bytes())


def _snapshot(path):
    return {
        p.relative_to(path): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in path.rglob("*")
        if p.is_file()
    }


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("control", "pass"),
        ("step", "fail"),
        ("slot", "inconclusive"),
        ("plane", "fail"),
        ("pair", "pass"),
    ],
)
def test_read_only_pipeline(name, expected):
    before = _snapshot(EX)
    jsonschema.validate(request(name), JlcTask.model_json_schema())
    result = solve_file(EX / f"{name}.jlc")
    assert result["verdict"] == expected
    assert result["board"]["title"] == name.title()
    assert result["board"]["y_axis"] == "up"
    assert result["board"]["board_sha256"] == before[Path(f"Probe/pcb/{name.title()}.epcb2")]
    assert result["board"]["project_sha256"] == before[Path("Probe/Probe.eprj3")]
    assert result["result_sha256"] == digest({k: v for k, v in result.items() if k != "result_sha256"})
    assert "PCBPhys" in render_html(result)
    assert _snapshot(EX) == before
    if name == "slot":
        assert result["status"] == "abstain"
        assert result["reason"] == "reference_gap"
        assert result["markers"][0]["at_mm"] == [34.29, 24.13]
        assert result["markers"][0]["layer"] == 15
        assert "metrics" not in result
    elif name == "plane":
        from pcbphys.pdn import schema_for

        jsonschema.validate(result, schema_for("result"))
        assert result["task"]["plane"]["size_mm"] == pytest.approx([63.5, 43.18])
        assert result["task"]["plane"]["copper_um"] == pytest.approx([35, 35])
        assert result["task"]["plane"]["dielectric_mm"] == pytest.approx(0.15)
        assert result["task"]["ports"][0]["size_mm"] == [3.048, 3.048]
        marker = result["markers"][1]
        assert marker["pad_id"] == "baaf12a900000013"
        assert marker["drive_pad_id"] == "baaf12a900000012"
        assert marker["role"] == "observation"
        assert marker["at_mm"] == pytest.approx([44.704, 38.608])
        assert result["board"]["port_projection"].startswith("virtual_uniform")
        assert 13e6 < marker["frequency_hz"] < 13.2e6
    else:
        from pcbphys.eye import schema_for

        jsonschema.validate(result, schema_for("result"))
        assert result["status"] == "ok"
        if name == "pair":
            assert len(result["geometry"]["slices"]) == 2
            assert len(result["geometry"]["slices"][0]) == 2
            assert (
                result["geometry"]["slices"][0][0]["uuid"] == result["geometry"]["slices"][1][0]["uuid"]
            )
            assert result["geometry"]["reference_layers"] == ["17", "15"]
            assert result["mode"] == "differential"
            assert result["reference_impedance_ohm"] == 100
        if name == "step":
            assert result["metrics"]["height_v"] == pytest.approx(0.88005, abs=0.0001)
            obs, section = result["markers"]
            assert obs["kind"] == "receiver_observation"
            assert obs["locations"][0]["at_mm"] == [59.69, 24.13]
            assert section["kind"] == "section_impedance"
            assert section["nominal_impedance_ohm"] == pytest.approx(78.33, abs=0.01)
            assert section["locations"][0]["uuid"] == "baaf12a900000012"
            assert section["locations"][0]["start_mm"] == [24.13, 24.13]
            assert section["locations"][0]["end_mm"] == [44.45, 24.13]


def test_receiver_orientation_and_model_units():
    data = request("step")
    data["analysis"]["reverse"] = True
    r = solve(data, base_dir=EX, summary=True)
    assert r["eye"]["waveform_v"] is None
    assert r["observation"]["locations"][0]["at_mm"] == [8.89, 24.13]
    assert r["markers"][1]["locations"][0]["start_mm"] == [44.45, 24.13]
    board = read_board(INDEX, "Step")
    assert stack(board, "mil").layer(1)["thickness_mm"] == pytest.approx(0.35 * 0.0254)
    assert stack(board, "0.1mm").layer(1)["thickness_mm"] == 0.035
    assert board.summary()["straight_copper"]["DATA"] == {"count": 3, "length_mm": 50.8}


def _record(kind, data, key=None, ticket=None):
    h = {"type": kind}
    if ticket is not None:
        h.update(ticket=ticket, id=key)
    return json.dumps(h) + "||" + (json.dumps(data) if data is not None else "") + "|"


def _head(uid="cube", client="aaa", doc_type="PCB"):
    return _record("DOCHEAD", {"uuid": uid, "client": client, "docType": doc_type})


def test_document_isolation_ticket_order_deletions_and_delimiters():
    log = [
        _head(doc_type="FOOTPRINT"),
        _record("PAD", {"width": 0}, "e1", 1),
        _head(client="bbb"),
        _record("META", {"title": "name||with|bars"}, "META", 1),
        _record("LINE", {"netName": "B"}, "||", 8),
        _record("LINE", {"netName": "old"}, "e2", 11),
        _record("LINE", None, "e2", 15),
        _record("LINE", "", "e3", 11),
        _record("LINE", {"netName": "A"}, "e3", 10),
        _head(client="aaa"),
        _record("LINE", {"netName": "A"}, "||", 8),
        _record("LINE", {"netName": "unused"}, "||", 7),
        _record("LINE", None, "e4", 25)[:-1],  # official sample also ends with ||
    ]
    uid, atoms, deleted = records(("\ufeff" + "\r\n".join(log)).encode())
    assert uid == "cube" and deleted == 3
    assert atoms == {"META": {"META": {"title": "name||with|bars"}}, "LINE": {"||": {"netName": "A"}}}


@pytest.mark.parametrize(
    "bad",
    [
        _head("other"),
        _record("DELETE_DOC", {}),
        '{"type":"LINE"}||{}|',
        '{"type":"LINE"}||{',
        _record("META", {"title": "other"}, "META", 1),
        _record("LINE", {"width": 10}, "tiny", True),
        _record("LINE", {"width": 10}, None, 2),
        '{"type":"LINE","type":"VIA"}||{}|',
    ],
)
def test_records_fail_closed(bad):
    with pytest.raises(ValueError):
        records("\n".join([_head(), _record("META", {"title": "ok"}, "META", 1), bad]).encode())


@pytest.mark.parametrize("case", ["step", "slot", "plane", "pair", "control"])
def test_direct_document_and_folder_match(case):
    source = read_board(INDEX, case.title())
    direct = read_board(source.path)
    assert direct.summary()["straight_copper"] == source.summary()["straight_copper"]
    assert source.board_sha256 == direct.board_sha256
    assert source.project and not direct.project
    assert len([r for r in source.stack() if r["copper"]]) == (6 if case == "pair" else 4)


@pytest.mark.parametrize("title", [None, "Absent", "../Step", "step.epcb2"])
def test_multiple_boards_need_unambiguous_selection(title):
    with pytest.raises(ValueError):
        read_board(INDEX, title)


@pytest.mark.parametrize("field", ["title", "uuid", "board", "profile", "format"])
def test_bad_project_index(tmp_path, field):
    root = tmp_path / "Probe"
    shutil.copytree(INDEX.parent, root)
    index = root / INDEX.name
    data = decode(index.read_bytes())
    entry = next(iter(data["profile"]["pcbs"].values()))
    if field in {"profile", "format"}:
        data[field] = 12
    else:
        entry[field] = "../fake"
    index.write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(ValueError):
        read_board(index, "../fake" if field == "title" else "Step")


def _replace(tmp_path, case, change):
    target = tmp_path / f"{case.title()}.epcb2"
    original = (EX / "Probe" / "pcb" / target.name).read_text(encoding="utf8")
    records_ = [list(map(json.loads, row[:-1].split("||", 1))) for row in original.splitlines()]
    change(records_)
    target.write_text(
        "\n".join("||".join(map(json.dumps, row)) + "|" for row in records_), encoding="utf8"
    )
    d = request(case)
    d["project"] = target.name
    return solve(d, base_dir=tmp_path, summary=True)


@pytest.mark.parametrize(
    ("kind", "index", "key", "value", "reason"),
    [
        ("LINE", 0, "layerId", 2, "layer_change"),
        ("LINE", 1, "startY", 960, "bend_or_branch"),
        ("LINE", 1, "endX", 960, "noncontiguous_path"),
        ("FILL", 0, "width", 0.2, "ambiguous_plane"),
        ("FILL", 0, "fillStyle", "HATCH", "ambiguous_plane"),
        ("FILL", 0, "netName", "VCC", "ambiguous_plane"),
        ("FILL", 0, "path", [["R", 0, 1900, 2700, 1900, 1, 0]], "unsupported_path"),
        ("LAYER_PHYS", 1, "zIndex", 1000, "unsupported_stack"),
        ("LAYER", 0, "use", False, "unsupported_stack"),
    ],
)
def test_unmodelled_features_do_not_become_violations(tmp_path, kind, index, key, value, reason):
    def change(rows):
        selected = [data for head, data in rows if head["type"] == kind]
        selected[index][key] = value

    r = _replace(tmp_path, "step", change)
    assert r["status"] == "abstain" and r["reason"] == reason
    assert all(m["kind"] == "model_exclusion" for m in r["markers"])


def test_plane_aperture_causes_exclusion(tmp_path):
    def change(rows):
        second = [data for head, data in rows if head["type"] == "FILL"][1]
        second["path"] = [["R", 100, 1800, 2300, 1700, 0, 0]]

    r = _replace(tmp_path, "plane", change)
    assert r["reason"] == "nonrectangular_pair"
    assert r["markers"][0]["at_mm"]
    assert "probes" not in r


@pytest.mark.parametrize("kind", ["VIA", "FUTURE_COPPER_CUT", "COMPONENT"])
def test_unhandled_object_never_disappears_from_a_plane(tmp_path, kind):
    def change(rows):
        rows.append(
            [
                {"type": kind, "id": "unknown-shape", "ticket": 90},
                {"layerId": 15, "centerX": 1100, "centerY": 1200},
            ]
        )

    r = _replace(tmp_path, "plane", change)
    assert r["status"] == "abstain" and r["reason"] == "unsupported_object"
    assert r["markers"][0]["object_id"] == "unknown-shape"
    assert r["markers"][0]["at_mm"] == pytest.approx([27.94, 30.48])
    assert not r.get("probes")


@pytest.mark.parametrize("field,value", [("layerId", [1]), ("netName", {"bad": True})])
def test_malformed_line_is_an_input_error(tmp_path, field, value):
    def change(rows):
        next(row for h, row in rows if h["type"] == "LINE")[field] = value

    with pytest.raises(ValueError):
        _replace(tmp_path, "step", change)


def test_utf8_piped_output_survives_non_utf8_text_encoding(monkeypatch):
    import io
    import sys

    from pcbphys.review import emit

    raw = io.BytesIO()
    wrapper = io.TextIOWrapper(raw, encoding="ascii")
    monkeypatch.setattr(sys, "stdout", wrapper)
    emit({"probe": "模拟采样端", "unit": "mΩ"}, None)
    assert json.loads(raw.getvalue().decode("utf-8")) == {"probe": "模拟采样端", "unit": "mΩ"}


def test_unresolved_pad_and_virtual_anchor(tmp_path):
    def change(rows):
        pad = next(data for head, data in rows if head["type"] == "PAD")
        pad["hole"] = {"diameter": 1}

    assert _replace(tmp_path, "plane", change)["reason"] == "unsupported_pad"
    job = request("plane")
    job["analysis"]["ports"][1]["pad_id"] = "absent"
    with pytest.raises(ValueError, match="PAD"):
        solve(job, base_dir=EX)


def test_wrong_nearest_reference():
    d = request("plane")
    d["analysis"]["return_layer"] = 2
    report = solve(d, base_dir=EX)
    assert report["reason"] == "nonadjacent_pair"


def test_rectangle_encoding_and_rejection_of_curved_paths():
    assert polygon(["R", -10, 100, 30, 25, 0, 0]).bounds == pytest.approx((-0.254, 1.905, 0.508, 2.54))
    with pytest.raises(Exclusion):
        polygon([0, 0, "ARC", 90, 10, 10, "L", 20, 10])


def test_snapshot_change_is_detected(tmp_path):
    target = tmp_path / "Step.epcb2"
    target.write_bytes((INDEX.parent / "pcb" / target.name).read_bytes())
    board = read_board(target)
    target.write_bytes(target.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="changed"):
        board.unchanged()


@pytest.mark.parametrize(
    ("success", "document", "valid"), [(True, True, True), (False, True, False), (True, False, False)]
)
def test_native_checker_must_pass_both_levels(monkeypatch, success, document, valid):
    def fake(command, **kw):
        assert command[:4] == ["lceda-pro", "format", "validate", "--file"]
        assert command[4].endswith("/Step.epcb2")
        assert kw["timeout"] == 90
        result = {"ok": success, "value": {"ok": document, "summary": {"error": int(not document)}}}
        return subprocess.CompletedProcess(command, 0, json.dumps(result).encode())

    monkeypatch.setattr(subprocess, "run", fake)
    board = read_board(INDEX, "Step")
    assert isinstance(board, Board)
    if valid:
        assert board.validate("lceda-pro")["ok"]
    else:
        with pytest.raises(ValueError):
            board.validate("lceda-pro")


def test_cli_external_output_only(tmp_path):
    root = tmp_path / "jobs"
    shutil.copytree(EX, root)
    before = _snapshot(root / "Probe")
    task = str(root / "plane.jlc")
    out = tmp_path / "sidecar" / "pdn.json"
    html = tmp_path / "sidecar" / "pdn.html"
    assert main(["solve", task, "--out", str(out), "--html", str(html)]) == 0
    assert decode(out.read_bytes())["verdict"] == "fail"
    assert main(["solve", task, "--html", str(root / "Probe" / "a.html"), "-o", str(out)]) == 2
    assert main(["solve", task, "-o", str(root / "Probe" / "pcb" / "Plane.epcb2")]) == 2
    assert main(["solve", task, "--summary", "--html", str(html)]) == 2
    assert main(["solve", str(root / "slot.jlc"), "-o", str(out), "--html", str(html)]) == 3
    assert decode(out.read_bytes())["reason"] == "reference_gap"
    assert main(["inspect", str(root / "Probe/Probe.eprj3"), "--pcb", "Step", "-o", str(out)]) == 0
    assert decode(out.read_bytes())["active_records"]["LINE"] == 3
    assert main(["schema", "-o", str(out)]) == 0
    assert decode(out.read_bytes())["title"] == "JlcTask"
    assert _snapshot(root / "Probe") == before
