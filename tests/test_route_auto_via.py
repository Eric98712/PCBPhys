"""Saved multilayer routes, automatic via estimates and conservative model boundaries."""

from __future__ import annotations

import copy
import json
from itertools import pairwise
from pathlib import Path
from uuid import uuid4

import numpy as np
import pytest
import sexpdata as sx

from pcbphys import board
from pcbphys.board.report import render_html
from pcbphys.board.route_auto_via import barrel_resistance

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/board/assembly"
SIGNAL = "96e456d1-2e23-52d4-9439-7ddbeb3c6194"


def tag(row):
    return str(row[0]) if isinstance(row, list) and row else ""


def child(row, name):
    return next(x for x in row if tag(x) == name)


def fixture(tmp_path, *, layers=6, distance=1.6, bends=True, missing_return=False, thick=False):
    """Edit only disposable saved CAD files, retaining real filled reference polygons."""
    saved = ROOT / "examples/multilayer/boards/barrel-6-near.kicad_pcb"
    pcb = sx.loads(saved.read_text(encoding="utf8"))
    pcb[:] = [
        x
        for x in pcb
        if not (
            (tag(x) == "segment" and child(x, "net")[1] == 2)
            or (
                tag(x) == "footprint"
                and any(tag(p) == "property" and p[1:3] == ["Reference", "PG"] for p in x)
            )
        )
    ]
    if layers == 4:
        table = child(pcb, "layers")
        table[:] = [x for x in table if not (isinstance(x, list) and x[0] in (3, 4))]
        setup = child(pcb, "setup")
        setup.remove(child(setup, "stackup"))
        setup.append(
            sx.loads("""(stackup
            (layer "F.Cu" (type "copper") (thickness 0.035))
            (layer "dielectric 1" (type "prepreg") (thickness 0.16) (epsilon_r 4.1))
            (layer "In1.Cu" (type "copper") (thickness 0.035))
            (layer "dielectric 2" (type "core") (thickness 1.14) (epsilon_r 4.2))
            (layer "In2.Cu" (type "copper") (thickness 0.035))
            (layer "dielectric 3" (type "prepreg") (thickness 0.16) (epsilon_r 4.1))
            (layer "B.Cu" (type "copper") (thickness 0.035)))""")
        )
        pcb[:] = [
            x for x in pcb if not (tag(x) == "zone" and child(x, "layer")[1] in ("In3.Cu", "In4.Cu"))
        ]
    if thick:
        stack = child(child(pcb, "setup"), "stackup")
        core = next(x for x in stack if tag(x) == "layer" and x[1] == "dielectric 2")
        old = child(core, "thickness")[1]
        child(core, "thickness")[1] = 10
        child(child(pcb, "general"), "thickness")[1] += 10 - old
    for row in list(pcb):
        if tag(row) == "via" and child(row, "net")[1] == 2:
            if missing_return:
                pcb.remove(row)
            else:
                child(row, "at")[2] = 76 + distance
    if bends:
        for row in [x for x in pcb if tag(x) == "segment"]:
            pcb.remove(row)
            top = child(row, "layer")[1] == "F.Cu"
            points = (
                [(110, 76), (115, 76), (118, 73), (122, 73), (125, 76)]
                if top
                else [(125, 76), (130, 76), (133, 79), (137, 79), (140, 76)]
            )
            for a, b in pairwise(points):
                segment = copy.deepcopy(row)
                child(segment, "start")[1:] = a
                child(segment, "end")[1:] = b
                child(segment, "uuid")[1] = str(uuid4())
                pcb.append(segment)
    path = tmp_path / f"route-{layers}-{distance}-{bends}-{missing_return}-{thick}.kicad_pcb"
    path.write_text(sx.dumps(pcb), encoding="utf8")
    task = json.loads((EX / "via-route.json").read_bytes())
    task["project"] = str(path)
    req = task["analyses"]["path"]
    req["barrels"] = []
    req.pop("probe_offset_mm")
    req["circuit"].update(vias={}, auto_via_model=True)
    return task


def solve(task):
    report = board.solve(task)
    row = report["analyses"]["path"]
    assert row["result"] is not None, row
    return report, row["result"]["circuit"]


def via_model(circuit):
    return next(l["model"] for l in circuit["links"].values() if l["kind"] == "via")


def waves(circuit):
    return np.asarray(circuit["sweep"]["s_real"]) + 1j * np.asarray(circuit["sweep"]["s_imag"])


@pytest.mark.parametrize("layers", [4, 6])
def test_auto_multilayer_45_degree_route_exports_passive_reciprocal_channel(tmp_path, layers):
    task = fixture(tmp_path, layers=layers)
    original = copy.deepcopy(task)
    report, circuit = solve(task)
    assert task == original
    route = report["analyses"]["path"]["result"]
    assert route["status"] == circuit["status"] == "ok", circuit["quality"]
    assert len(route["runs"]) == 8
    assert route["summary"]["bends"] == 6
    assert route["summary"]["windows_ok"] == 8
    assert all(w["z0_ohm"] > 0 for w in route["summary"]["windows"])
    s = waves(circuit)
    assert np.max(np.linalg.svd(s, compute_uv=False)) <= 1 + 1e-8
    np.testing.assert_allclose(s[:, 0, 1], s[:, 1, 0], atol=1e-9)
    assert circuit["quality"]["unitarity_max_abs"] is None  # Automatic copper R is lossy.
    model = via_model(circuit)
    assert model["scope"] == "automatic_quasistatic_via_pi"
    assert model["provenance"]["return_via"]["distance_mm"] == pytest.approx(1.6)
    assert len(model["provenance"]["antipad_diameter_mm_by_layer"]) == layers - 2
    assert model["series_ohm"] > model["provenance"]["dc_loop_ohm"] > 0
    assert model["series_nh"] > 0 and model["total_shunt_pf"] > 0
    path = tmp_path / "channel.s2p"
    board.write_route_touchstone(report, path, analysis="path", circuit=True)
    data = np.loadtxt(path, comments=["!", "#"])
    assert data.shape == (201, 9)
    np.testing.assert_allclose(
        (data[:, 1::2] + 1j * data[:, 2::2]).reshape(-1, 2, 2).transpose(0, 2, 1), s
    )
    html = render_html(report)
    assert "自动准静态" in html and "最近参考孔" in html


@pytest.mark.parametrize("layers", [4, 6])
def test_farther_bonded_return_increases_l_and_high_frequency_reflection(tmp_path, layers):
    values = []
    for distance in (1.6, 3.0):
        task = fixture(tmp_path, layers=layers, distance=distance)
        # Match the local ~41.75 ohm traces to isolate the via discontinuity.
        task["analyses"]["path"]["reference_ohm"] = 42
        _, circuit = solve(task)
        assert circuit["status"] == "ok", circuit["quality"]
        model = via_model(circuit)
        values.append((model, abs(waves(circuit)[-1, 0, 0])))
    (near, sn), (far, sf) = values
    assert far["series_nh"] > 1.1 * near["series_nh"]
    assert sf > sn * 1.1
    assert far["series_ohm"] == pytest.approx(near["series_ohm"], rel=0.01)
    assert far["total_shunt_pf"] == pytest.approx(near["total_shunt_pf"], rel=0.01)


@pytest.mark.parametrize(
    "case, reason",
    [
        ("missing_return", "no_direct_return"),
        ("far_return", "auto_via_return_too_far"),
        ("band", "outside_auto_via_band"),
        ("wall", "auto_via_geometry"),
        ("long", "electrically_long_via"),
        ("aperture", "antipad_geometry"),
        ("no_aperture", "auto_via_reference_geometry"),
    ],
)
def test_auto_via_abstains_with_coordinates_and_withholds_export(tmp_path, case, reason):
    task = fixture(
        tmp_path,
        missing_return=case == "missing_return",
        distance=6 if case == "far_return" else 1.6,
        thick=case == "long",
    )
    req = task["analyses"]["path"]
    if case == "band":
        req["sweep"]["stop_hz"] = 1.01e9
    if case == "wall":
        req["circuit"]["auto_via_plating_um"] = 60
    if case in ("aperture", "no_aperture"):
        # Keep the surface references intact, corrupt only a crossed middle plane.
        p = Path(task["project"])
        pcb = sx.loads(p.read_text(encoding="utf8"))
        zone = next(x for x in pcb if tag(x) == "zone" and child(x, "layer")[1] == "In2.Cu")
        if case == "aperture":
            pts = child(child(zone, "filled_polygon"), "pts")
            for xy in pts[1:]:
                if 124 < xy[1] < 126 and 75 < xy[2] < 77:
                    xy[2] = 76 + 1.4 * (xy[2] - 76)
        else:
            pcb.remove(zone)
        p.write_text(sx.dumps(pcb), encoding="utf8")
    report, circuit = solve(task)
    assert circuit["status"] == "abstain"
    assert circuit["sweep"] is None and circuit["metrics"] is None
    assert reason in circuit["quality"]["reasons"], circuit["quality"]
    marker = next(m for m in report["analyses"]["path"]["markers"] if m["kind"] == "route_circuit")
    assert marker["at_mm"] == [125, 76]
    out = tmp_path / "keep.s2p"
    out.write_bytes(b"previous")
    with pytest.raises(ValueError, match="unavailable"):
        board.write_route_touchstone(report, out, analysis="path", circuit=True)
    assert out.read_bytes() == b"previous"


def test_explicit_card_takes_priority_and_keeps_its_own_band(tmp_path):
    task = fixture(tmp_path)
    req = task["analyses"]["path"]
    card = json.loads((EX / "via-route.json").read_bytes())["analyses"]["path"]["circuit"]["vias"][
        SIGNAL
    ]
    card["valid_to_hz"] = req["sweep"]["stop_hz"] = 1.01e9
    req["circuit"].update(vias={SIGNAL: card}, auto_via_plating_um=60)
    _, automatic = solve(task)
    req["circuit"]["auto_via_model"] = False
    _, explicit = solve(task)
    assert automatic["status"] == explicit["status"] == "ok"
    assert via_model(automatic) == card
    np.testing.assert_allclose(waves(automatic), waves(explicit), rtol=0.01, atol=1e-9)


def test_skin_resistance_dc_and_high_frequency_limits():
    model = {
        "rho_ohm_m": 1.724e-8,
        "length_mm": 1.565,
        "plating_um": 20,
        "finished_bores_mm": [0.3, 0.3],
    }
    f = np.array([0, 1e3, 1e6, 1e8, 1e9])
    r = barrel_resistance(model, f)
    dc = 2 * 1.724e-8 * 1.565e-3 / (np.pi * (0.17e-3**2 - 0.15e-3**2))
    assert r[0] == pytest.approx(dc, rel=0.01)
    assert np.all(np.diff(r) >= 0)
    assert r[-1] / r[-2] == pytest.approx(np.sqrt(10), rel=0.02)


def test_session_rechecks_auto_band_and_plating_without_stale_models(tmp_path):
    task = fixture(tmp_path)
    session = board.RouteSession()
    first = session.solve(task)["analyses"]["path"]["result"]["circuit"]
    req = task["analyses"]["path"]
    req["circuit"]["auto_via_plating_um"] = 25
    other = session.solve(task)["analyses"]["path"]["result"]["circuit"]
    assert other["status"] == first["status"] == "ok"
    assert via_model(other)["provenance"]["dc_loop_ohm"] < via_model(first)["provenance"]["dc_loop_ohm"]
    req["sweep"]["stop_hz"] = 1.01e9
    rejected = session.solve(task)["analyses"]["path"]["result"]["circuit"]
    assert rejected["quality"]["reasons"] == ["outside_auto_via_band"]


def test_saved_easyeda_four_layer_tree_accepts_automatic_via_without_mutating_input():
    task = json.loads((EX / "tree.json").read_bytes())
    req = task["analyses"]["path"]
    req["barrels"] = []
    req["circuit"].update(vias={}, auto_via_model=True)
    original = copy.deepcopy(task)
    report = board.solve(task, base_dir=EX)
    assert task == original
    circuit = report["analyses"]["path"]["result"]["circuit"]
    assert circuit["status"] == "ok", circuit["quality"]
    assert via_model(circuit)["provenance"]["mode"] == "automatic_quasistatic"
