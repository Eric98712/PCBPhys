"""End-to-end differential channel on saved KiCad copper, including launch antipads."""

import json
from hashlib import sha256
from math import cos, pi, sin
from pathlib import Path

import jsonschema
import numpy as np
import pytest
from pydantic import ValidationError
from route_coupons import coupon

from pcbphys import board
from pcbphys.board.__main__ import main
from pcbphys.board.report import render_html
from pcbphys.contract import digest
from pcbphys.s4p.reader import read_s4p
from pcbphys.s4p.schema import Capture

PORTS = ["J1.1", "J1.2", "J2.1", "J2.2"]


def _connector(ref, layer, points):
    yield f'(footprint "Connector" (layer "{layer}") (at 0 0) (property "Reference" "{ref}")'
    for i, (x, y) in enumerate(points, 1):
        yield f'(pad "{i}" smd rect (at {x} {y}) (size 0.6 0.6) (layers "{layer}") (net {i + 1}))'
    yield ")"


def _polygon(points):
    return "(pts " + " ".join(f"(xy {x:.7f} {y:.7f})" for x, y in points) + ")"


def _fixture(tmp_path, layers=4, extra=0, *, ground=True, asymmetric=False, slot=False):
    # Mirrored 45-degree fanouts. N is saved far-to-near. Only its isolated
    # far lead changes, leaving the via and coupled geometry exactly fixed.
    tracks = [
        ("P", "F.Cu", [(5, 12), (10, 12), (14, 16), (40, 16)]),
        ("N", "F.Cu", [(40, 17), (14, 17), (10, 21), (5, 21)]),
        ("P", "B.Cu", [(40, 16), (54, 16), (57, 13), (61, 13)]),
        ("N", "B.Cu", [(61 + extra, 20), (57, 20), (54, 17), (40, 17)]),
    ]
    vias = [("P", 40, 16), ("N", 40, 17)]
    if ground:
        vias.extend([("GND", 40, 14.3), ("GND", 40, 18.7)])
    task = coupon(tmp_path, layers, tracks, vias=vias)
    path = Path(task["project"])
    rows = [path.read_text(encoding="utf8").split("(zone", 1)[0]]
    if asymmetric:
        rows[0] = rows[0].replace("(at 40 17) (size 0.5)", "(at 40 17) (size 0.55)")
    rows.extend(_connector("J1", "F.Cu", [(5, 12), (5, 21)]))
    rows.extend(_connector("J2", "B.Cu", [(61, 13), (61 + extra, 20)]))
    # Each saved reference has two distinct octagonal antipads, bridged to
    # the polygon boundary in the usual KiCad filled_polygon representation.
    for i in range(1, layers - 1):
        boundary = [(1, 1), (69, 1), (69, 39), (1, 39)]
        pts = boundary.copy()
        for y in (17, 16):
            ring = [(40 - 0.4 * cos(j * pi / 4), y + 0.4 * sin(j * pi / 4)) for j in range(8)]
            pts.extend([(1, y), *ring, ring[0], (1, y)])
        if slot and i == 1:
            # Cross an isolated lead without crossing the two antipad bridges.
            pts[1:1] = [(7, 1), (7, 14), (8, 14), (8, 1)]
        rows.append(
            f'(zone (net 1) (net_name "GND") (layer "In{i}.Cu") (polygon {_polygon(boundary)}) '
            f'(filled_polygon (layer "In{i}.Cu") {_polygon(pts)}))'
        )
    path.write_text("\n".join([*rows, ")"]), encoding="utf8")
    task["analyses"]["path"].update(nets=["P", "N"], circuit={"ports": PORTS.copy()})
    return task


def _solve(task):
    report = board.solve(task)
    item = report["analyses"]["path"]
    assert item["result"] is not None, item
    circuit = item["result"]["circuit"]
    return report, circuit


def _waves(circuit):
    sweep = circuit["sweep"]
    return np.asarray(sweep["s_real"]) + 1j * np.asarray(sweep["s_imag"])


@pytest.mark.parametrize("layers", [4, 6])
def test_symmetric_and_skewed_pair(tmp_path, layers):
    for extra in (0, 5):
        task = _fixture(tmp_path, layers, extra)
        report, circuit = _solve(task)
        assert circuit["status"] == report["status"] == "ok", circuit["quality"]
        route = report["analyses"]["path"]["result"]
        summary = route["summary"]
        assert summary["skew_mm"] == pytest.approx(extra)
        assert summary["whole_route_si_evaluated"]
        assert circuit["port_order"] == PORTS
        assert [x["kind"] for x in circuit["sections"]] == [
            "uncoupled",
            "coupled",
            "uncoupled",
            "via_pair",
            "uncoupled",
            "coupled",
            "uncoupled",
        ]
        for i, net in enumerate(("P", "N")):
            length = sum(
                t["length_mm"]
                for x in circuit["sections"]
                if x["kind"] == "uncoupled"
                for t in x["legs"][i]
            )
            assert length + summary["coupled_length_mm"] == pytest.approx(
                summary["lengths"][net]["trace_length_mm"]
            )
        assert len(circuit["provenance"]["via_models"]) == 2
        s = _waves(circuit)
        assert s.shape == (51, 4, 4)
        # At DC the lossless traces are throughs. Only the loop copper remains.
        via = next(iter(circuit["provenance"]["via_models"].values()))
        assert abs(s[0, 2, 0]) == pytest.approx(100 / (100 + via["dc_loop_ohm"]), rel=0.01)
        assert abs(s[0, 0, 0]) == pytest.approx(
            via["dc_loop_ohm"] / (100 + via["dc_loop_ohm"]), rel=0.01
        )
        assert np.max(np.linalg.svd(s, compute_uv=False)) <= 1 + 1e-8
        np.testing.assert_allclose(s, s.transpose(0, 2, 1), atol=1e-9)
        assert np.max(abs(s[:, 1, 0])) > 1e-3
        # Unit differential drive on ports 1 and 2. Project the far voltage
        # sum and difference independently of the implementation's transform.
        p, n = s[:, 2, 0] - s[:, 2, 1], s[:, 3, 0] - s[:, 3, 1]
        dd21, cd21 = (p - n) / 2, (p + n) / 2
        dd11 = (s[:, 0, 0] - s[:, 0, 1] - s[:, 1, 0] + s[:, 1, 1]) / 2
        for name, values in (("sdd21", dd21), ("scd21", cd21), ("sdd11", dd11)):
            row = circuit["sweep"]["mixed_mode"][name]
            np.testing.assert_allclose(
                np.array(row["real"]) + 1j * np.array(row["imag"]), values, atol=1e-12
            )
        assert circuit["metrics"] == pytest.approx(
            {
                "max_sdd21_loss_db": -20 * np.log10(min(abs(dd21))),
                "max_sdd11_abs": max(abs(dd11)),
                "max_scd21_abs": max(abs(cd21)),
            }
        )
        if extra:
            assert summary["skew_ps"] == pytest.approx(28.54, rel=0.02)
            assert abs(cd21[-1]) == pytest.approx(sin(pi * 900e6 * 28.54e-12), rel=0.02)
        else:
            assert max(abs(cd21)) < 1e-9
        out = tmp_path / f"pair-{extra}.s4p"
        board.write_route_touchstone(report, out, analysis="path", circuit=True)
        header = out.read_text(encoding="ascii").split("#")[0]
        assert "P_near, N_near, P_far, N_far" in header and ", ".join(PORTS) in header
        assert circuit["scope"] in header and "mutual coupling omitted" in header
        capture = Capture(
            path=out.name,
            sha256=sha256(out.read_bytes()).hexdigest(),
            prediction_sha256=circuit["result_sha256"],
            absolute_error=None,
            port_order=["near1", "near2", "far1", "far2"],
        )
        f, parsed, ref = read_s4p(tmp_path, capture, "numerical")
        np.testing.assert_array_equal(f, circuit["sweep"]["frequency_hz"])
        np.testing.assert_allclose(parsed, s)
        assert ref == 50
        assert "最大 |Scd21|" in render_html(report)


@pytest.mark.parametrize(
    "case, reason",
    [
        ("band", "outside_auto_via_band"),
        ("boundary", "outside_auto_via_band"),
        ("ground", "no_direct_return"),
        ("asymmetric", "asymmetric_via_pair"),
        ("return", "asymmetric_via_pair"),
        ("slot", "reference_gap"),
        ("wrong_leg", "missing_port"),
        ("reversed_n", "pair_direction"),
        ("disabled", "via_model_coverage"),
        ("budget", "window_budget_exceeded"),
    ],
)
def test_abstain_and_preserve_existing_export(tmp_path, case, reason):
    task = _fixture(
        tmp_path, 6, ground=case != "ground", asymmetric=case == "asymmetric", slot=case == "slot"
    )
    req = task["analyses"]["path"]
    if case in ("band", "boundary"):
        req["sweep"]["stop_hz"] = 1.05e9 if case == "band" else 1e9
    if case == "return":
        path = Path(task["project"])
        path.write_text(
            path.read_text(encoding="utf8").replace("(at 40 18.7)", "(at 40 19.7)"), encoding="utf8"
        )
    if case == "wrong_leg":
        req["circuit"]["ports"][:2] = PORTS[1::-1]
    if case == "reversed_n":
        req["circuit"]["ports"][1::2] = PORTS[3::-2]
    if case == "disabled":
        req["circuit"]["auto_via_model"] = False
    if case == "budget":
        req["max_windows"] = 1
    report, circuit = _solve(task)
    assert report["status"] == circuit["status"] == "abstain"
    assert reason in circuit["quality"]["reasons"], circuit["quality"]
    assert not circuit["quality"]["passed"]
    assert circuit["metrics"] is circuit["sweep"] is None
    assert any(m["kind"] == "route_circuit" and m["reason"] == reason for m in report["markers"])
    assert "未生成差分四端口响应" in render_html(report)
    dest = tmp_path / "keep.s4p"
    dest.write_bytes(b"keep")
    with pytest.raises(ValueError, match="unavailable"):
        board.write_route_touchstone(report, dest, analysis="path", circuit=True)
    assert dest.read_bytes() == b"keep"


def test_contract_cli_and_local_only_review(tmp_path):
    design = tmp_path / "design"
    design.mkdir()
    task = _fixture(design, extra=5)
    req = task["analyses"]["path"]
    schema = board.schema_for("request")
    jsonschema.validate(task, schema)
    source = design / "pair.json"
    source.write_text(json.dumps(task), encoding="utf8")
    dest, result = tmp_path / "pair.s4p", tmp_path / "report.json"
    assert main([str(source), "--touchstone", str(dest), "--circuit", "-o", str(result)]) == 0
    report = json.loads(result.read_bytes())
    assert report["analyses"]["path"]["result"]["circuit"]["status"] == "ok"
    assert dest.is_file()
    with pytest.raises(ValueError, match="s4p"):
        board.write_route_touchstone(report, tmp_path / "pair.s2p", analysis="path", circuit=True)
    with pytest.raises(ValueError):
        board.write_route_touchstone(report, dest, analysis="path", window="D1")

    for bad in (
        {"ports": PORTS[:-1]},
        {"ports": [*PORTS[:3], PORTS[0]]},
        {"ports": PORTS[:2], "source": "tree", "model": "ideal_junction_tree"},
    ):
        req["circuit"] = bad
        with pytest.raises(ValidationError):
            board.BoardTask.model_validate(task)
        with pytest.raises(jsonschema.ValidationError):
            jsonschema.validate(task, schema)
    req.pop("circuit")
    old = board.solve(task)
    local = old["analyses"]["path"]["result"]
    assert local["status"] == "partial" and not local["summary"]["whole_route_si_evaluated"]
    assert "circuit" not in local and "circuit_status" not in local["summary"]
    with pytest.raises(ValueError, match="unavailable"):
        board.write_route_touchstone(old, dest, analysis="path", circuit=True)


def test_reversed_broadband_path_permutes_all_physical_ports(tmp_path):
    task = _fixture(tmp_path, extra=5)
    req = task["analyses"]["path"]
    req["reference_ohm"] = 60
    req["loss"] = {
        "model": "broadband",
        "rho_ohm_m": 1.724e-8,
        "faces": 1,
        "return_factor": 0.2,
        "tan_delta": 0.018,
        "reference_hz": 1e9,
        "source": "Example laminate",
    }
    _, forward = _solve(task)
    req["circuit"]["ports"] = PORTS[2:] + PORTS[:2]
    _, reverse = _solve(task)
    assert forward["status"] == reverse["status"] == "ok"
    order = [2, 3, 0, 1]
    np.testing.assert_allclose(_waves(reverse), _waves(forward)[:, order, :][:, :, order], atol=1e-10)
    assert forward["provenance"]["differential_reference_ohm"] == 120
    assert forward["provenance"]["common_reference_ohm"] == 30


def test_four_port_export_rechecks_waves_even_after_digest_update(tmp_path):
    report, circuit = _solve(_fixture(tmp_path))
    dest = tmp_path / "invalid.s4p"
    circuit["sweep"]["s_real"][1][1][1] = 1.2
    for entry in (circuit, report["analyses"]["path"]["result"], report):
        entry["result_sha256"] = digest({k: v for k, v in entry.items() if k != "result_sha256"})
    with pytest.raises(ValueError, match="passive"):
        board.write_route_touchstone(report, dest, analysis="path", circuit=True)
    assert not dest.exists()


def test_native_pair_matches_python(tmp_path, native_core):
    task = _fixture(tmp_path, 6, 5)
    _, baseline = _solve(task)
    with native_core.activate():
        _, native = _solve(task)
    assert native["status"] == "ok", native["quality"]
    np.testing.assert_allclose(_waves(native), _waves(baseline), rtol=0.01, atol=1e-8)


def test_diagonal_coupling_and_mid_path_length_tuning(tmp_path):
    # A longer N path between coupled sections. Both pad locations stay fixed.
    # The stretched 45-degree dogleg adds exactly 5 mm through the two ramps.
    h = 2.5 / (np.sqrt(2) - 1)
    p = [(5, 10), (14, 10), (22, 18), (32, 18), (60, 18)]
    n = [(5, 11), (14, 11), (22, 19), (29, 19), (29 + h, 19 + h), (45 - h, 19 + h), (45, 19), (60, 19)]
    task = coupon(tmp_path, 4, [("P", "F.Cu", p), ("N", "F.Cu", n[::-1])])
    path = Path(task["project"])
    rows = [path.read_text(encoding="utf8").rstrip()[:-1]]
    rows.extend(_connector("J1", "F.Cu", [p[0], n[0]]))
    rows.extend(_connector("J2", "F.Cu", [p[-1], n[-1]]))
    path.write_text("\n".join([*rows, ")"]), encoding="utf8")
    task["analyses"]["path"].update(nets=["P", "N"], circuit={"ports": PORTS.copy()})
    report, circuit = _solve(task)
    assert circuit["status"] == "ok", circuit["quality"]
    summary = report["analyses"]["path"]["result"]["summary"]
    assert summary["skew_mm"] == pytest.approx(5, rel=0.01)
    assert circuit["quality"]["unitarity_max_abs"] < 1e-8
    assert circuit["metrics"]["max_scd21_abs"] == pytest.approx(0.081, rel=0.02)
    by_id = {w["id"]: w for w in summary["windows"]}
    ordered = [by_id[x["window"]] for x in circuit["sections"] if x["kind"] == "coupled"]
    assert [w["gap_mm"] for w in ordered] == pytest.approx([0.76, 1 / np.sqrt(2) - 0.24, 0.76, 0.76])
    assert [w["start_mm"][0] for w in ordered] == sorted(w["start_mm"][0] for w in ordered)
