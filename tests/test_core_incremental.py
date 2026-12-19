"""Edited snapshots must give the same answer as a clean solve, even at the same path."""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest
import sexpdata

from pcbphys.contract import decode
from pcbphys.core import NativeCore, current
from pcbphys.coupling import solve as coupling
from pcbphys.jlceda.reader import records
from pcbphys.si import analysis, network, solve_file
from pcbphys.si.schema import Lossless, load_task
from pcbphys.stackup import parse_root
from pcbphys.stream import Evaluator

EX = Path(__file__).resolve().parents[1] / "examples"


def fixtures(folder, name="step"):
    task = EX / "si" / (name + ".json")
    path = folder / "boards" / (name + ".kicad_pcb")
    path.parent.mkdir()
    (folder / task.name).write_bytes(task.read_bytes())
    raw = (EX / "si/boards" / path.name).read_bytes()
    path.write_bytes(raw)
    return path, raw


@pytest.mark.parametrize(
    "input_data",
    [
        b'(kicad_pcb (version 1) (net 1 "pcb (A)") (net 1 "pcb (A)"))',
        b'\xef\xbb\xbf ( kicad_pcb (version 1) (net 1 "a \\" (\\")") )\r\n',
        '(kicad_pcb\n(text "中文/Ω \U0001f9ea") (fill (pts (xy 0 1))))'.encode(),
        b"(kicad_pcb ; comment with unmatched ) \n (version 1))",
        b"(kicad_pcb (net abc\\)def))",
        b"(kicad_pcb (nested (xy -3.5 1e-4) (nil nil) (t t)))",
        b"(kicad_pcb (version 1) (version 1))",
    ],
)
def test_fragment_grammar_matches_complete_parser(native_core, input_data):
    ref = sexpdata.parse(input_data.decode("utf-8-sig"), nil=None, true=None)
    assert native_core.geometry.parse(input_data) == ref
    assert native_core.geometry.parse(input_data) == ref


def test_all_board_trees_are_identical_and_do_not_share_mutable_lists(native_core):
    native_core.geometry.clear()
    for path in sorted(EX.rglob("*.kicad_pcb")):
        raw = path.read_bytes()
        ref = parse_root(raw)
        with native_core.activate():
            parsed = parse_root(raw)
            assert parsed == ref, path
            parsed[1].append("caller mutation")
            assert parse_root(raw) == ref
    g = native_core.geometry
    rows = g.parse(b"(kicad_pcb (x (a b)) (x (a b)))")[0]
    rows[1][1].clear()
    assert len(rows[2][1]) == 2
    stats = g.stats()["kicad_records"]
    assert stats["hits"] > 0 and stats["estimated_bytes"] <= stats["budget"]


@pytest.mark.parametrize(
    "bad",
    [
        b"(x)",
        b"(kicad_pcb (a 1)",
        b"(kicad_pcb (a 1)) x",
        b'(kicad_pcb (a "unfinished))',
        b"(kicad_pcb (a \xff))",
    ],
)
def test_malformed_inputs_fail_closed_even_after_success(native_core, bad):
    with native_core.activate():
        parse_root(b"(kicad_pcb (a 1))")
        with pytest.raises(ValueError):
            parse_root(bad)


def test_same_size_same_mtime_edit_keeps_other_sections_only(native_core, tmp_path):
    native_core.clear_cache()
    file, old = fixtures(tmp_path)
    path = tmp_path / "step.json"
    original = file.stat()
    new = old.replace(b"(width 0.2)", b"(width 0.3)")
    assert old != new and len(old) == len(new)
    with native_core.activate():
        base = solve_file(path)
        initial = native_core.cache_info()
        file.write_bytes(new)
        os.utime(file, ns=(original.st_atime_ns, original.st_mtime_ns))
        changed = solve_file(path)
        after = native_core.cache_info()
        assert file.read_bytes() == new
        assert base["status"] == changed["status"] == "ok"
        assert changed["geometry"]["board_sha256"] == sha256(new).hexdigest()
        assert base["metrics"]["max_s11_abs"] != changed["metrics"]["max_s11_abs"]
        assert after["windows"]["misses"] == 2
        assert after["kicad_records"]["misses"] - initial["kicad_records"]["misses"] == 1
        assert after["fills"]["hits"] > initial["fills"]["hits"]
        for lane in ("sweep", "mid", "mesh", "extent"):
            row = after["signal"][lane]
            assert row["reused"] == 2 and row["calculated"] == 4 and row["rebuilds"] == 1
        file.write_bytes(old)
        assert solve_file(path) == base
        file.write_bytes(new)
        native_core.clear_cache()
        assert solve_file(path) == changed
        file.write_bytes(new[:-9])
        with pytest.raises(ValueError):
            solve_file(path)


def test_plane_hole_changes_status_and_does_not_leave_a_result(native_core, tmp_path):
    file, raw = fixtures(tmp_path)
    task = {"id": "edge", "path": "step.json"}
    with native_core.activate():
        e = Evaluator(tmp_path)
        good = e.evaluate(task)
        assert good["status"] == "ok"
        file.write_bytes((EX / "si/boards/split.kicad_pcb").read_bytes())
        rejected = e.evaluate(task)
        assert rejected["status"] == "abstain" and rejected["metrics"] is None
        assert rejected["quality"]["reasons"] == ["reference_gap"]
        assert rejected["quality"]["coordinates_mm"] == [125.0, 76.0]
        file.write_bytes(raw)
        assert e.evaluate(task) == good and e.hits == 1


def test_geometry_key_covers_reference_stackup_and_selectors(native_core):
    native_core.clear_cache()
    job = load_task(EX / "multilayer/buried-6.json")
    folder = EX / "multilayer"
    with native_core.activate():
        a = analysis.geometry(job, folder)
        a.segments.clear()
        a.provenance["warnings"].append("mutation")
        fresh = analysis.geometry(job, folder)
        assert fresh.segments and "mutation" not in fresh.provenance["warnings"]
        assert native_core.geometry.stats()["windows"]["hits"] == 1
        changed = job.model_copy(deep=True)
        changed.kicad.side_er += 0.2
        updated = analysis.geometry(changed, folder)
        assert updated.provenance["resolved_stackup"] != fresh.provenance["resolved_stackup"]
        changed.kicad.port_inset_mm += 0.5
        modified = analysis.geometry(changed, folder)
        assert sum(s.length_mm for s in modified.segments) < sum(s.length_mm for s in updated.segments)
        assert native_core.geometry.stats()["windows"]["misses"] == 3


def test_asymmetric_chain_update_matches_cold_and_does_not_cache_coating_in_geometry(native_core):
    native_core.clear_cache()
    folder = EX / "coupling"
    job = decode((folder / "varying.json").read_bytes())
    board = decode((folder / "partial-4.json").read_bytes())
    with native_core.activate():
        before = coupling(job)
        job["sections"][1]["length_mm"] += 0.25
        changed = coupling(job)
        assert changed["status"] == "ok"
        assert before["metrics"] != changed["metrics"]
        n = len(job["sections"])
        for row in native_core.cache_info()["coupling"].values():
            assert row["calculated"] == n + 1 and row["reused"] == n - 1
        native_core.clear_cache()
        assert coupling(job) == changed
        bare = coupling(board, base_dir=folder)
        board["coating"] = {
            "model": "rectangular_conformal",
            "thickness_mm": 0.015,
            "er": 3.4,
            "source": "test",
        }
        coat = coupling(board, base_dir=folder)
        assert (
            bare["metrics"] != coat["metrics"] and native_core.geometry.stats()["windows"]["hits"] == 1
        )
        native_core.clear_cache()
        assert coupling(board, base_dir=folder) == coat


def test_cascade_invalidates_material_grid_and_failed_leaf(native_core):
    job = load_task(EX / "si/lossy.json")
    m = analysis.prepare(job, analysis.geometry(job, EX / "si"))
    lines = m.lines * 8
    f = np.linspace(0, 2e9, 81)
    native_core.signal.clear()

    def run(frequency=f, ref=50, loss=job.loss):
        return network.modal_network(lines, frequency, ref, loss)

    with native_core.activate():
        old = run()
        assert run()[0].shape == (81, 1)
        assert native_core.signal.stats()["signal"]["sweep"]["reused"] == 8
        changed = run(loss=Lossless(model="lossless"))
        assert not np.array_equal(changed, old)
        run(ref=40)
        run(f + 1, 40)
        assert native_core.signal.stats()["signal"]["sweep"]["rebuilds"] == 4
        valid = lines[3]
        lines[2] = replace(valid, length_mm=99)
        lines[3] = replace(valid, cm=-valid.cm)
        with pytest.raises(ValueError):
            run(f + 1, 40)
        lines[3] = valid
        after = run(f + 1, 40)
        native_core.signal.clear()
        np.testing.assert_array_equal(after, run(f + 1, 40))
        big = run(np.linspace(0, 4e9, 5000))
        assert native_core.signal.stats()["signal"]["sweep"]["bypasses"] == 1
        assert all(np.isfinite(r).all() for r in big)


def test_jlceda_revision_order_conflicts_and_tombstones(native_core):
    header = b'{"type":"DOCHEAD"}||{"docType":"PCB","uuid":"p","client":"a"}|\n'
    meta = b'{"type":"META","id":"META","ticket":0}||{"name":"a||b"}|\n'
    old = b'{"type":"LINE","id":"K","ticket":1}||{"width":1}|\n'
    new = b'{"type":"LINE","id":"K","ticket":2}||{"width":2}|\n'
    tombstone = b'{"type":"LINE","id":"K","ticket":3}||\n'
    base = header + meta
    native_core.geometry.clear()
    with native_core.activate():
        first = records(base + old)
        first[1]["LINE"]["K"]["width"] = 999
        assert records(base + old)[1]["LINE"]["K"]["width"] == 1
        assert records(base + new + old)[1]["LINE"]["K"]["width"] == 2
        assert records(base + old + new + tombstone)[2] == 1
        with pytest.raises(ValueError, match="Conflicting"):
            records(base + new + new.replace(b'"width":2', b'"width":3'))
        assert native_core.geometry.stats()["jlceda_records"]["hits"] > 3


def test_independent_hosts_concurrent_lanes_and_exception_cleanup(native_core):
    other = NativeCore(native_core.path)
    assert current() is None
    with native_core.activate(), pytest.raises(RuntimeError), other.activate():
        assert current() is other
        raise RuntimeError("deliberate")
    assert current() is None
    roots = [native_core, other]

    def run(k):
        task = ("si/step.json", "si/sampling.json", "multilayer/buried-6.json", "coupling/varying.json")[
            k % 4
        ]
        with roots[k % 2].activate():
            e = Evaluator(EX, cache_size=0)
        row = e.evaluate({"id": "x", "path": task})
        assert row["provenance"]["backend"] == native_core.identity
        assert current() is None and row["status"] == "ok"
        return row

    ref = list(map(run, range(4)))
    with ThreadPoolExecutor(max_workers=4) as executor:
        assert list(executor.map(run, range(16))) == ref * 4
    other.clear_cache()
    assert other.cache_info()["windows"]["currsize"] == 0
    assert native_core.cache_info()["windows"]["currsize"] > 0
