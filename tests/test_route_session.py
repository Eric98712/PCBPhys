"""Geometry reuse must produce the same report as a fresh, source-bound run."""

from __future__ import annotations

import io
import json
import os
from pathlib import Path

import pytest

from pcbphys import board, physics
from pcbphys.physics.__main__ import rows

EX = Path(__file__).resolve().parents[1] / "examples/board/assembly"


def task():
    return json.loads((EX / "tree.json").read_bytes())


def portable(tmp_path, indexed):
    job = task()
    if indexed:
        job.update(project="project.eprj3", pcb="Tree")
        uuid = "ba08000000000001"
        index = {
            "name": "Test",
            "format": "folder",
            "profile": {"pcbs": {uuid: {"uuid": uuid, "title": "Tree"}}},
        }
        (tmp_path / job["project"]).write_text(json.dumps(index), encoding="utf-8")
        tmp_path = tmp_path / "pcb"
        tmp_path.mkdir()
    path = tmp_path / "Tree.epcb2"
    path.write_bytes((EX / path.name).read_bytes())
    return job, path


@pytest.mark.parametrize("indexed", [True, False])
def test_same_size_same_timestamp_edits_rebuild_a_fresh_plan(tmp_path, indexed):
    d, path = portable(tmp_path, indexed)
    s = board.RouteSession()
    x = s.solve(d, base_dir=tmp_path)
    info = path.stat()
    change = path.read_bytes().replace(b'"width":10}', b'"width":11}', 1)
    assert len(change) == info.st_size and change != path.read_bytes()
    path.write_bytes(change)
    os.utime(path, ns=(info.st_atime_ns, info.st_mtime_ns))
    y = s.solve(d, base_dir=tmp_path)
    assert y == board.solve(d, base_dir=tmp_path)
    assert x["board"]["board_sha256"] != y["board"]["board_sha256"]
    assert (
        x["analyses"]["path"]["result"]["summary"]["windows"]
        != y["analyses"]["path"]["result"]["summary"]["windows"]
    )
    if indexed:
        idx = tmp_path / d["project"]
        idx.write_bytes(idx.read_bytes().replace(b"Test", b"Next"))
        z = s.solve(d, base_dir=tmp_path)
        assert z == board.solve(d, base_dir=tmp_path)
        assert z["board"]["project_sha256"] != y["board"]["project_sha256"]
        idx.write_bytes(idx.read_bytes().replace(b"Tree", b"None"))
        with pytest.raises(ValueError, match="Select one indexed"):
            s.solve(d, base_dir=tmp_path)
        assert not s._plans


def test_reusing_physical_inputs_does_not_reuse_numerical_answers(monkeypatch, native_core):
    d = task()
    s = board.RouteSession()
    x = s.solve(d, base_dir=EX)
    saved = x["result_sha256"]
    x["critical_nets"].clear()
    x["board"]["layer_order"].reverse()
    x["analyses"]["path"]["result"]["transitions"][0]["at_mm"][0] = -999
    x["analyses"]["path"]["result"]["runs"][0]["obstacles"].clear()
    assert s.solve(d, base_dir=EX)["result_sha256"] == saved
    a = d["analyses"]["path"]
    a["sweep"]["points"] = 101
    a["max_windows"] = 3
    a["circuit"]["loads"]["R1.1"]["resistance_ohm"] = 500
    a["circuit"]["vias"]["face080000000021"]["series_nh"] = 0.6
    a["barrels"][0]["plating_um"] = 25
    d["source"] = "Another experiment on the same geometry"
    with native_core.activate():
        fresh = board.solve(d, base_dir=EX)

        def no_read(*args, **kwargs):
            raise AssertionError("unchanged board parsed twice")

        monkeypatch.setattr(board, "read_board", no_read)
        y = s.solve(d, base_dir=EX)
    assert y == fresh and y["result_sha256"] != saved
    assert len(s._plans) == 1
    assert y["analyses"]["path"]["result"]["summary"]["windows_ok"] == 3
    assert y["board"]["source"] == d["source"]


def test_changes_in_geometry_settings_do_not_reuse_a_stale_window():
    s = board.RouteSession()
    d = task()
    s.solve(d, base_dir=EX)
    for k, v in [
        ("clearance_mm", 1.2),
        ("probe_offset_mm", 0.01),
        ("min_window_mm", 12.0),
        ("reference_net", "missing"),
    ]:
        probe = task()
        probe["analyses"]["path"][k] = v
        assert s.solve(probe, base_dir=EX) == board.solve(probe, base_dir=EX)
    assert len(s._plans) == 5
    s.clear()
    assert not s._plans and s._source is None and s._routing is None
    mixed = board.load_task(EX.parent / "mixed.json")
    assert s.solve(mixed, base_dir=EX.parent) == board.solve(mixed, base_dir=EX.parent)
    assert not s._plans


def test_changed_source_during_warm_solve_fails_closed(tmp_path, monkeypatch):
    d, path = portable(tmp_path, False)
    s = board.RouteSession()
    s.solve(d, base_dir=tmp_path)
    orig = board.route

    def edited(*args, **kwargs):
        row = orig(*args, **kwargs)
        path.write_bytes(path.read_bytes() + b"\n")
        return row

    with monkeypatch.context() as m:
        m.setattr(board, "route", edited)
        with pytest.raises(ValueError, match="changed"):
            s.solve(d, base_dir=tmp_path)
    assert not s._plans
    assert s.solve(d, base_dir=tmp_path) == board.solve(d, base_dir=tmp_path)


def test_kicad_changed_dielectric_rebuilds_the_geometry(tmp_path):
    d = json.loads((EX / "via-route.json").read_bytes())
    p = tmp_path / "six.kicad_pcb"
    raw = (EX / d["project"]).read_bytes()
    p.write_bytes(raw)
    d["project"] = p.name
    s = board.RouteSession()
    a = s.solve(d, base_dir=tmp_path)
    p.write_bytes(raw.replace(b"(epsilon_r 4.1)", b"(epsilon_r 3.9)"))
    b = s.solve(d, base_dir=tmp_path)
    assert b == board.solve(d, base_dir=tmp_path)
    assert a["board"]["board_sha256"] != b["board"]["board_sha256"]
    assert (
        a["analyses"]["path"]["result"]["summary"]["windows"]
        != b["analyses"]["path"]["result"]["summary"]["windows"]
    )


def test_jsonl_keeps_row_isolation_between_reused_route_snapshots(monkeypatch):
    original = board.read_board
    calls = []

    def count(*args, **kw):
        calls.append(args[0])
        return original(*args, **kw)

    req = {"id": "first", "task": "tree.json"}
    change = task()
    change["analyses"]["path"]["sweep"]["stop_hz"] = 3e8
    final = {"id": "last", "task": change}
    expected = physics.evaluate(final, root=EX)
    data = (json.dumps(req) + "\nBAD\n" + json.dumps(final) + "\n").encode("utf-8")
    monkeypatch.setattr(board, "read_board", count)
    first, invalid, last = list(rows(io.BytesIO(data), EX))
    assert first["status"] == "ok" and invalid["status"] == "invalid"
    assert last == expected and first["report_sha256"] != last["report_sha256"]
    assert len(calls) == 1
