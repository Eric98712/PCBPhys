"""Whole saved routes, conservative exclusions and disjoint local SI windows."""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path

import jsonschema
import numpy as np
import pytest

from pcbphys import board, loops, physics, transition
from pcbphys.board.__main__ import main
from pcbphys.board.report import render_html
from pcbphys.board.route_layout import snapshot
from pcbphys.board.route_windows import _projection
from pcbphys.contract import digest
from pcbphys.jlceda import read_board
from pcbphys.jlceda.reader import _parts

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/board/assembly"
MULTI = ROOT / "examples/multilayer"
VIA = "face080000000021"
RETURN = "face080000000022"
TOP = "face080000000011"
GND = "face080000000002"
BOTTOM = "face080000000014"


def task(name="tree"):
    return json.loads((EX / (name + ".json")).read_bytes())


def selection(name):
    d = task("via-route")
    a = d["analyses"]["path"]
    t = json.loads((MULTI / ("transition-" + name + ".json")).read_bytes())
    d["project"] = t["kicad"]["path"]
    a.update(net=t["kicad"]["net"], sweep={"points": 51, "stop_hz": 1e8})
    a.pop("circuit")
    probe = a.pop("barrels")[0]
    return d, a, t, probe


def edited(tmp_path, change):
    """Pass saved records to a mutation, then serialize only the disposable test board."""
    rows = [_parts(raw) for raw in (EX / "Tree.epcb2").read_text(encoding="utf-8").splitlines()]
    change(rows)
    p = tmp_path / "Tree.epcb2"
    p.write_text(
        "".join(json.dumps(h) + "||" + (json.dumps(d) if d else "") + "|\n" for h, d in rows),
        encoding="utf-8",
    )
    return p


def rec(rows, key):
    return next(d for h, d in rows if h.get("id") == key)


def row_for(d, base=EX):
    row = board.solve(d, base_dir=base)["analyses"]["path"]
    assert row["result"], row["detail"]
    return row


def part(d, base=EX):
    return row_for(d, base)["result"]


def assert_partition(r):
    s = r["summary"]
    assert sum(t["length_mm"] for t in r["runs"]) == pytest.approx(s["trace_length_mm"], abs=1e-7)
    assert s["covered_mm"] + s["uncovered_mm"] == pytest.approx(s["trace_length_mm"])
    assert 0 <= s["coverage_fraction"] <= s["projected_reference_fraction"] + 1e-10 <= 1.000000001
    for t in r["runs"]:
        v = 0
        for p in sorted(t["windows"] + t["excluded"], key=lambda p: p["offset_mm"]):
            a, b = p["offset_mm"]
            assert a == pytest.approx(v) and b > a
            assert math.dist(p["start_mm"], p["end_mm"]) == pytest.approx(b - a)
            v = b
        assert v == pytest.approx(t["length_mm"])
        projection = t["reference_projection"]
        assert projection["common_mm"] + sum(
            x["length_mm"] for x in projection["gaps"]
        ) == pytest.approx(v)
        for layer in projection["layers"]:
            assert layer["covered_mm"] + sum(x["length_mm"] for x in layer["gaps"]) == pytest.approx(v)


@pytest.mark.parametrize("name,layers,windows,mm", [("tree", 4, 6, 70.104), ("via-route", 6, 2, 30)])
def test_saved_endpoints_conservation_and_native_agreement(name, layers, windows, mm, native_core):
    d = task(name)
    jsonschema.validate(d, board.schema_for("request"))
    py = board.solve(d, base_dir=EX)
    with native_core.activate():
        native = board.solve_file(EX / (name + ".json"))
    for report in py, native:
        jsonschema.validate(report, board.schema_for("result"))
        assert report["status"] == "ok" and report["verdict"] == "not_evaluated"
        assert report["hardware_validation"] == "not_established"
        assert len(report["board"]["layer_order"]) == layers
        item = report["analyses"]["path"]
        r = item["result"]
        assert r["summary"] == item["mapping"]["route_summary"]
        assert r["board_sha256"] == report["board"]["board_sha256"]
        assert r["result_sha256"] == digest({k: v for k, v in r.items() if k != "result_sha256"})
        assert r["scope"] == "trace_windows_and_transitions"
        s = r["summary"]
        assert not s["whole_route_si_evaluated"]
        assert s["copper_components"] == s["centreline_components"] == 1
        assert s["trace_length_mm"] == pytest.approx(mm)
        assert s["windows_ok"] == windows
        assert s["via_count"] == s["transitions_ok"] == s["barrels_ok"] == 1
        assert r["circuit"]["quality"]["passed"]
        assert r["circuit"]["scope"] == "conditional_ideal_junction_tree"
        assert all(m["root_cause"] is None for m in report["markers"])
        assert_partition(r)
        if name == "tree":
            assert s["pad_count"] == s["line_count"] == 4
            assert s["bends"] == s["branches"] == s["pad_taps"] == 1
            assert s["projected_reference_mm"] == pytest.approx(mm - 44 * 0.0254)
            assert len(s["reference_gaps"]) == 2
            assert {p["id"] for p in r["topology"]["pads"]} == {
                "R1.1",
                "TP1.1",
                "J1.1",
                "face080000000032",
            }
            assert (
                r["transitions"][0]["nearest_reference_via"] == r["transitions"][0]["direct_returns"][0]
            )
    for key in ("s_real", "s_imag"):
        a, b = [x["analyses"]["path"]["result"]["circuit"]["sweep"][key] for x in (py, native)]
        np.testing.assert_allclose(a, b, rtol=1e-7, atol=1e-9)


@pytest.mark.parametrize("stem", ["hop-6", "hop-6-mixed", "buried-6", "barrel-6-double"])
def test_replay_established_transition_reader(stem):
    d, _, t, _ = selection(stem)
    expected = transition.screen(t, base_dir=MULTI)
    r = part(d, MULTI)
    assert_partition(r)
    existing = {v["id"]: v for v in expected["markers"]}
    assert len(existing) == len(r["transitions"])
    for v in r["transitions"]:
        old = existing[v["id"]]
        for key in ("at_mm", "layers", "stubs", "reasons"):
            assert old[key] == v[key]
        assert len(v["reference_probes"]) == len(old["reference_probes"])
        for got, want in zip(v["reference_probes"], old["reference_probes"], strict=True):
            assert {k: got[k] for k in want} == want
        assert (
            sorted(old["direct_returns"], key=lambda z: (z["distance_mm"], z["id"]))
            == v["direct_returns"]
        )
        if v["reasons"]:
            assert v["nearest_reference_via"] and not v["direct_returns"]
    if stem == "hop-6":
        assert r["summary"]["stub_count"] == 4
        assert r["summary"]["transitions_ok"] == 3
    if stem == "hop-6-mixed":
        assert r["summary"]["transitions_ok"] == 0
        assert all("reference_net_change" in v["reasons"] for v in r["transitions"])


@pytest.mark.parametrize("index", [1, 2, 3])
def test_local_barrel_inductance_matches_three_reference_fixtures(index):
    values = []
    for variant in ("far", "near", "double"):
        stem = "barrel-6-" + variant
        d, a, _, probe = selection(stem)
        job = json.loads((MULTI / f"{stem}-{index}.json").read_bytes())
        probe["reference_layers"] = job["geometry"]["reference_layers"]
        a["barrels"] = [probe]
        expected = loops.solve(job, base_dir=MULTI)
        got = part(d, MULTI)["barrels"][0]
        assert got["status"] == expected["status"] == "ok"
        m = got["result"]["metrics"]
        assert m["value_nh"] == pytest.approx(expected["metrics"]["value_nh"], rel=1e-9)
        assert sorted(m["return_fractions"].values()) == pytest.approx(
            sorted(expected["metrics"]["return_fractions"].values())
        )
        values.append(m["value_nh"])
    assert values[0] > values[1] > values[2] > 0


def test_inner_copper_uses_both_references_and_side_material_and_rejects_stubs():
    d, a, _, _ = selection("hop-6")
    first = part(d, MULTI)
    assert "unknown_side_dielectric" in first["excluded_reasons"]
    assert not first["summary"]["windows"]
    c = task("via-route")["analyses"]["path"]["circuit"]
    card = next(iter(c["vias"].values()))
    c["vias"] = {v["id"]: card for v in first["transitions"]}
    a.update(clearance_mm=3.1, side_er_by_layer={"In1.Cu": 4.1, "In3.Cu": 4.1}, circuit=c)
    r = part(d, MULTI)
    assert r["circuit"]["quality"]["reasons"] == ["via_stub"]
    assert {w["layer"] for w in r["summary"]["windows"]} == {"In1.Cu", "In3.Cu"}
    for t in r["runs"]:
        if t["windows"]:
            assert len(t["reference_layers"]) == 2
            assert t["windows"][0]["result"]["specification"]["stackup"]["kind"] == "stripline"
    assert_partition(r)
    a["side_er_by_layer"]["F.Cu"] = 4.0
    row = board.solve(d, base_dir=MULTI)["analyses"]["path"]
    assert row["reasons"] == ["missing_layer"] and row["result"] is None


def test_overlapping_two_sided_reference_gaps_do_not_double_count():
    from types import SimpleNamespace

    import shapely as sh

    line = sh.LineString([(0, 0), (10, 0)])
    base = sh.box(-1, -1, 11, 1)
    holder = SimpleNamespace(
        planes={(1, "GND"): base - sh.box(1, -2, 4, 2), (3, "GND"): base - sh.box(3, -2, 7, 2)}
    )
    got = _projection(holder, SimpleNamespace(reference_net="GND"), {"reference_layers": [1, 3]}, line)
    assert got["common_mm"] == 4
    assert [row["covered_mm"] for row in got["layers"]] == [7, 6]
    assert [gap["offset_mm"] for gap in got["gaps"]] == [[1, 7]]


def test_two_real_cuts_split_one_physical_trace_and_block_only_circuit(tmp_path):
    def edit(rows):
        for x in (1420, 1770):
            rec(rows, "face080000000003")["path"].append(
                [x, 900, "L", x + 24, 900, x + 24, 1010, x, 1010, x, 900]
            )

    edited(tmp_path, edit)
    r = part(task(), tmp_path)
    assert_partition(r)
    t = next(t for t in r["runs"] if t["line_ids"] == [BOTTOM])
    assert len(t["windows"]) == 3
    gaps = t["reference_projection"]["gaps"]
    assert [g["length_mm"] for g in gaps] == pytest.approx([22 * 0.0254, 24 * 0.0254, 24 * 0.0254])
    assert r["circuit"]["quality"]["reasons"] == ["reference_gap"]
    assert r["barrels"][0]["reasons"] == ["plane_topology"]
    assert r["status"] == "partial"
    assert r["circuit"]["sweep"] is None
    assert r["summary"]["windows_ok"] == 8


@pytest.mark.parametrize("angle", [13.7, 45, 89.7, 142, 255.35])
def test_projected_diagonal_cut_intervals_follow_the_clipped_axis(angle):
    from types import SimpleNamespace

    import shapely as sh
    from shapely.affinity import rotate

    def turn(geom):
        return rotate(geom, angle, origin=(-7.312, 53.012))

    line = turn(sh.LineString([(0, 0), (8, 0)]))
    ground = turn(sh.box(-2, -2, 10, 2) - sh.box(1.25, -3, 3.75, 3))
    s = SimpleNamespace(planes={(1, "GND"): ground})
    got = _projection(s, SimpleNamespace(reference_net="GND"), {"reference_layers": [1]}, line)
    assert got["common_mm"] == pytest.approx(5.5)
    assert len(got["gaps"]) == 1
    assert got["gaps"][0]["offset_mm"] == pytest.approx([1.25, 3.75])
    assert got["gaps"] == got["layers"][0]["gaps"]


@pytest.mark.parametrize("key,why", [(RETURN, "no_direct_return"), (GND, "reference_unresolved")])
def test_absent_ground_fill_or_via_never_counts_as_a_direct_return(tmp_path, key, why):
    def drop(rows):
        rows[:] = [(h, d) for h, d in rows if h.get("id") != key]

    edited(tmp_path, drop)
    r = part(task(), tmp_path)
    via = r["transitions"][0]
    assert not via["direct_returns"] and why in via["reasons"]
    assert bool(via["nearest_reference_via"]) == (key == GND)
    assert r["circuit"]["metrics"] is None
    if key == GND:
        assert "missing_reference" in r["excluded_reasons"]
        assert all(t["reference_projection"]["common_mm"] == 0 for t in r["runs"] if t["layer"] == 1)
    assert r["summary"]["windows_ok"] > 0


def test_short_probe_is_never_clamped_to_a_good_position():
    d = task()
    d["analyses"]["path"]["probe_offset_mm"] = 0.1
    r = part(d)
    assert r["transitions"][0]["reasons"] == ["probe_outside_arm"]
    assert r["transitions"][0]["reference_probes"] == []
    assert r["summary"]["windows_ok"] == 6 and r["status"] == "partial"
    d["analyses"]["path"].pop("probe_offset_mm")
    assert part(d)["transitions"][0]["status"] == "ok"


def test_scoped_projection_and_refusal_of_non_circular_barrel(tmp_path):
    def slot(rows):
        for k in (GND, "face080000000003"):
            rec(rows, k)["path"][1] = [1226, 942, "L", 1274, 942, 1274, 978, 1226, 978, 1226, 942]

    edited(tmp_path, slot)
    r = part(task(), tmp_path)
    assert r["barrels"][0]["reasons"] == ["antipad_geometry"]
    assert r["circuit"]["quality"]["reasons"] == ["unresolved_launch"]
    assert r["summary"]["windows_ok"] == 6


def test_real_copper_components_are_distinct_from_centreline_taps(tmp_path):
    def shift(rows):
        rec(rows, BOTTOM).update(startX=1253)

    edited(tmp_path, shift)
    r = part(task(), tmp_path)
    assert r["topology"]["component_count"] == 1
    assert r["topology"]["centreline_component_count"] == 2
    assert {"off_centre_contact", "centreline_join_unresolved"} <= set(r["excluded_reasons"])
    assert r["circuit"]["sweep"] is None


def test_same_xy_without_a_plated_hole_does_not_join_layers(tmp_path):
    def remove(rows):
        rows[:] = [(h, v) for h, v in rows if h.get("id") != VIA]

    edited(tmp_path, remove)
    d = task()
    d["analyses"]["path"]["circuit"]["vias"] = {}
    r = part(d, tmp_path)
    assert r["summary"]["copper_components"] == r["summary"]["centreline_components"] == 2
    assert not r["transitions"] and "disconnected_route" in r["excluded_reasons"]
    assert r["barrels"][0]["reasons"] == ["missing_via"]
    assert r["circuit"]["metrics"] is None


def extra(rows, key, **change):
    other = {**rec(rows, TOP), **change}
    at = next(
        i for i, (h, v) in enumerate(rows) if h["type"] == "DOCHEAD" and v["docType"] == "FOOTPRINT"
    )
    rows.insert(at, ({"type": "LINE", "id": key, "ticket": 90 + len(rows)}, other))


@pytest.mark.parametrize(
    ("args", "reason"),
    [
        ({"startX": 800, "endX": 1150}, "overlap"),
        ({"startX": 800, "endX": 1150, "startY": 706, "endY": 706}, "side_contact"),
        ({"startX": 900, "endX": 900, "startY": 640, "endY": 800, "netName": "GND"}, "foreign_contact"),
        ({"startX": 900, "endX": 900, "startY": 640, "endY": 800}, "unknown_termination"),
        ({"startX": 500, "endX": 550, "startY": 400, "endY": 400}, "disconnected_route"),
    ],
)
def test_ambiguous_or_foreign_copper_never_yields_a_circuit(tmp_path, args, reason):
    edited(tmp_path, lambda rows: extra(rows, "face080000000081", **args))
    r = part(task(), tmp_path)
    assert reason in r["excluded_reasons"]
    assert r["circuit"]["sweep"] is None
    assert_partition(r)


def test_collinear_splices_are_merged_and_order_reversal_preserves_response(tmp_path):
    def edit(rows):
        rec(rows, TOP)["endX"] = 600
        extra(rows, "face080000000055", startX=600, endX=1250)
        for h, row in rows:
            if h["type"] == "LINE":
                for k in ("X", "Y"):
                    row["start" + k], row["end" + k] = row["end" + k], row["start" + k]
        lines = [i for i, (h, _) in enumerate(rows) if h["type"] == "LINE"]
        saved = [rows[i] for i in reversed(lines)]
        for i, r in zip(lines, saved, strict=True):
            rows[i] = r

    edited(tmp_path, edit)
    original, modified = part(task()), part(task(), tmp_path)
    assert modified["status"] == "ok"
    assert modified["summary"]["line_count"] == 5
    assert len(original["runs"]) == len(modified["runs"])
    assert modified["summary"]["covered_mm"] == pytest.approx(original["summary"]["covered_mm"])
    for key in ("s_real", "s_imag"):
        np.testing.assert_allclose(
            original["circuit"]["sweep"][key], modified["circuit"]["sweep"][key], atol=1e-12
        )
    assert_partition(modified)


def test_identical_window_length_under_rigid_motion():
    import shapely as sh
    from shapely.affinity import rotate, translate

    from pcbphys.board.route_graph import topology
    from pcbphys.board.route_layout import Routing
    from pcbphys.board.route_windows import windows
    from pcbphys.jlceda.layout import Feature, Hole, Layout

    job = board.BoardTask.model_validate(task())
    a = job.analyses["path"]
    b = snapshot(read_board(EX / "Tree.epcb2"), job, "d" * 64)

    def affine(shape):
        return translate(rotate(shape, 37, origin=(0, 0)), 40, 300)

    f = {}
    for fs in b.layout.layers.values():
        for x in fs:
            f[x.uid] = Feature(x.uid, x.kind, x.net, affine(x.geom), affine(x.support), x.radius)
    holes = {
        i: Hole(i, h.net, list(affine(sh.Point(h.xy)).coords[0]), h.drill_mm, h.land_mm)
        for i, h in b.layout.holes.items()
    }
    moved = Routing(
        Layout(
            affine(b.layout.outline),
            {k: [f[x.uid] for x in fs] for k, fs in b.layout.layers.items()},
            {k: f[k] for k in b.layout.pads},
            holes,
        ),
        b.stack,
        "d" * 64,
        False,
    )
    x, y = [windows(s, a, topology(s, a.net)) for s in (b, moved)]
    assert len(x) == len(y) == 6
    assert [t["length_mm"] for t in x] == pytest.approx([t["length_mm"] for t in y], abs=1e-9)
    # Polygonal safety buffers around circular ends may differ by a fraction of a micron.
    assert [t["covered_mm"] for t in x] == pytest.approx([t["covered_mm"] for t in y], abs=1e-3)


def test_exhausted_window_budget_is_explicit_even_with_a_circuit():
    d = task()
    d["analyses"]["path"]["max_windows"] = 1
    r = part(d)
    assert r["circuit"]["status"] == "ok"
    assert r["status"] == "partial" and r["summary"]["windows_ok"] == 1
    assert "window_budget_exceeded" in r["excluded_reasons"]
    assert r["summary"]["windows"][0]["length_mm"] > 18
    assert_partition(r)


def test_local_failure_retains_other_windows(monkeypatch):
    from pcbphys.board import route_windows as rw

    real = rw._solve_window

    def partial(s, req, run, span):
        if run["line_ids"] == [BOTTOM]:
            raise ArithmeticError("injected local failure")
        return real(s, req, run, span)

    monkeypatch.setattr(rw, "_solve_window", partial)
    r = part(task())
    assert r["status"] == "partial" and r["summary"]["windows_ok"] == 5
    assert "invalid_section" in r["excluded_reasons"]
    assert_partition(r)


def test_no_accepted_windows_is_not_an_all_clear():
    d = task()
    a = d["analyses"]["path"]
    a.update(reference_net="NO_COPPER", circuit=None, barrels=[])
    r = part(d)
    assert r["status"] == "abstain" and r["summary"]["coverage_fraction"] == 0
    assert r["summary"]["projected_reference_mm"] == 0
    assert not r["summary"]["windows"] and r["summary"]["line_count"] == 4
    assert_partition(r)


def test_strict_single_ended_channel_plus_route_review_and_jsonl_summary(tmp_path):
    d = task()
    data = d["analyses"]["path"]
    strict = {
        k: v
        for k, v in data.items()
        if k in ("reference_net", "clearance_mm", "reference_ohm", "sweep", "loss", "settings")
    }
    strict.update(kind="si", nets=[data["net"]], signal_layer=1, limits={"max_s11_abs": 0.2})
    d["analyses"] = {"strict": strict}
    before = copy.deepcopy(d)
    both = board.with_routes(d)
    assert d == before and list(both.analyses) == ["strict", "strict.route"]
    original = board.solve(d, base_dir=EX)
    r = board.solve(both, base_dir=EX)
    assert original["analyses"]["strict"] == r["analyses"]["strict"]
    assert r["analyses"]["strict"]["status"] == "abstain"
    assert r["analyses"]["strict.route"]["status"] == "partial"
    assert r["verdict"] == "inconclusive"
    summary = physics.evaluate({"id": "1", "task": both.model_dump()}, root=EX)
    compact = summary["result"]["analyses"]["strict.route"]["route"]
    assert len(compact["windows"]) == 6
    assert compact["via_checks"][0]["nearest_reference_via"]["distance_mm"] == pytest.approx(4.064)
    assert compact["reference_gaps"] and "sweep" not in json.dumps(compact)
    with pytest.raises(ValueError, match="already exists"):
        board.with_routes(both)
    with pytest.raises(ValueError, match="single-ended"):
        board.with_routes(task())
    strict["auto_window"] = True
    with pytest.raises(ValueError, match="single-ended"):
        board.with_routes(d)
    strict.pop("auto_window")
    base = tmp_path / "design"
    base.mkdir()
    source = base / "Tree.epcb2"
    source.write_bytes((EX / source.name).read_bytes())
    j = base / "task.json"
    j.write_text(json.dumps(d), encoding="utf8")
    out, html, wave = tmp_path / "out.json", tmp_path / "report.html", tmp_path / "part.s2p"
    args = [
        str(j),
        "--route-review",
        "-o",
        str(out),
        "--html",
        str(html),
        "--analysis",
        "strict.route",
        "--window",
        "W1",
        "--touchstone",
        str(wave),
    ]
    assert main(args) == 3
    assert "LOCAL WINDOW W1" in wave.read_text(encoding="ascii")
    assert "局部阻抗计算" in html.read_text(encoding="utf-8")
    assert json.loads(out.read_bytes())["analyses"]["strict"]["status"] == "abstain"
    assert main([*args[:-1], str(base / "blocked.s2p")]) == 2
    assert not (base / "blocked.s2p").exists()
    assert (
        source.read_bytes() == (EX / source.name).read_bytes() and json.loads(j.read_bytes()) == before
    )


def test_route_html_protects_user_names_and_reports_coordinates():
    d = task()
    d["name"] = "<bad>&"
    d["analyses"]["path"]["circuit"]["source"] = "<script>alert(1)</script>"
    report = board.solve(d, base_dir=EX)
    html = render_html(report)
    assert "&lt;bad&gt;&amp;" in html and "&lt;script&gt;" in html
    assert "<script" not in html and "https://" not in html
    assert "参考投影" in html and "投影缺口" in html and "最近参考孔" in html
    for w in report["analyses"]["path"]["result"]["summary"]["windows"]:
        assert f">{w['id']}</text>" in html
        assert "({:.3f}, {:.3f})".format(*w["start_mm"]) in html
