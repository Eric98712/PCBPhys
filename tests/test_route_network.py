"""Independent circuit checks, explicit model cards and Touchstone separation."""

from __future__ import annotations

import copy
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from pcbphys import board
from pcbphys.board.__main__ import main
from pcbphys.board.route_network import _order, _safe
from pcbphys.contract import digest

EX = Path(__file__).resolve().parents[1] / "examples/board/assembly"
VIA = "face080000000021"


def job(stem="tree"):
    d = json.loads((EX / (stem + ".json")).read_bytes())
    a = d["analyses"]["path"]
    c = a["circuit"]
    return d, a, c, next(iter(c["vias"].values()))


def run(d):
    return board.solve(d, base_dir=EX)["analyses"]["path"]["result"]


def waves(r):
    return np.asarray(r["sweep"]["s_real"]) + 1j * np.asarray(r["sweep"]["s_imag"])


def abcd(r, stem):
    """Hand-wired fixture ABCD model. No topology, lengths or pi values from the solve."""
    line = next(x for x in r["links"].values() if x["kind"] == "line")
    z = line["z0_ohm"]
    t = line["flight_ps"] * 1e-12 / line["length_mm"]
    omega = 2j * np.pi * np.arange(201) * 5e6

    def chain(a, b, c, d):
        ones = np.ones_like(omega)
        return np.stack([v * ones for v in (a, b, c, d)], axis=1).reshape(-1, 2, 2)

    def section(length):
        delta = length * t * omega
        return chain(np.cosh(delta), z * np.sinh(delta), np.sinh(delta) / z, np.cosh(delta))

    def shunt(y):
        return chain(1, 0, y, 1)

    caps = shunt(omega * 0.25e-12)
    via = caps @ chain(1, 0.002 + omega * 1.1e-9, 0, 1) @ caps
    if stem == "tree":
        branch = section(8.89) @ shunt(0.001 + omega * 4.7e-12) @ section(8.89)
        # Far end open, so the branch input admittance is C/A.
        tee = shunt(branch[:, 1, 0] / branch[:, 0, 0])
        total = section(11.43) @ tee @ section(19.304) @ via @ section(21.59)
    else:
        total = section(15) @ via @ section(15)
    a, b, c, d = total.reshape(-1, 4).T
    b, c = b / 50, c * 50
    return chain(a + b - c - d, 2 * (a * d - b * c), 2, -a + b - c + d) / (a + b + c + d)[:, None, None]


@pytest.mark.parametrize("stem", ["tree", "via-route"])
def test_hand_wired_abcd_compares_all_four_complex_parameters(stem):
    r = run(job(stem)[0])["circuit"]
    assert r["quality"]["passed"]
    np.testing.assert_allclose(waves(r), abcd(r, stem), rtol=0, atol=1e-11)


def test_port_reversal_only_permutes_the_physical_ports():
    d, _a, c, _ = job()
    x = waves(run(d)["circuit"])
    assert np.max(abs(x[:, 0, 0] - x[:, 1, 1])) > 0.1
    c["ports"].reverse()
    reverse = run(d)["circuit"]
    assert reverse["port_order"] == c["ports"]
    np.testing.assert_allclose(waves(reverse), x[:, ::-1, ::-1], atol=1e-12)
    c["loads"]["R1.1"], c["loads"]["TP1.1"] = c["loads"]["TP1.1"], c["loads"]["R1.1"]
    assert np.max(abs(waves(run(d)["circuit"]) - waves(reverse))) > 0.01


def test_branch_terminal_can_become_a_port_without_losing_its_former_sibling():
    d, a, c, _ = job()
    c["loads"][c["ports"][1]] = c["loads"].pop("TP1.1")
    c["ports"][1] = "TP1.1"
    a["sweep"]["stop_hz"] = 5e8
    r = run(d)["circuit"]
    assert r["status"] == "ok"
    assert r["path"][-1] == r["pad_nodes"]["TP1.1"]
    assert r["pad_nodes"]["face080000000032"] in r["branches"]
    assert r["quality"]["max_singular_value"] <= 1 + 1e-9


@pytest.mark.parametrize("points", [201, 401, 801, 2001])
def test_deep_notch_is_not_hidden_by_alignment_with_the_frequency_grid(points, native_core):
    d, a, c, _ = job()
    c["loads"][c["ports"][1]] = c["loads"].pop("TP1.1")
    c["ports"][1] = "TP1.1"
    a["sweep"]["points"] = points

    def check():
        r = run(d)["circuit"]
        q = r["quality"]
        assert r["status"] == "abstain" and r["sweep"] is None
        assert q["notch_probes"] and q["notch_loss_change_db"] > 0.1
        assert "unresolved_insertion_loss_peak" in q["reasons"]
        return q["min_s21_hz"]

    expected = check()
    with native_core.activate():
        assert check() == pytest.approx(expected, rel=1e-6)


def test_pure_reactive_network_is_unitary_and_loss_changes_insertion():
    d, a, c, m = job()
    m["series_ohm"] = 0
    c["loads"]["R1.1"] = {"kind": "shunt", "capacitance_pf": 4.7}
    ideal = run(d)["circuit"]
    assert ideal["quality"]["unitarity_max_abs"] < 1e-9
    assert ideal["status"] == "ok"
    a["loss"] = {
        "model": "broadband",
        "rho_ohm_m": 1.724e-8,
        "faces": 1,
        "return_factor": 0.2,
        "tan_delta": 0.018,
        "reference_hz": 1e9,
        "source": "Illustrative board",
    }
    lossy = run(d)["circuit"]
    assert lossy["quality"]["unitarity_max_abs"] is None
    assert lossy["quality"]["max_singular_value"] <= 1 + 1e-9
    assert lossy["metrics"]["max_insertion_loss_db"] > ideal["metrics"]["max_insertion_loss_db"]


@pytest.mark.parametrize(
    "case,reason",
    [
        ("extra_load", "load_coverage"),
        ("missing_load", "load_coverage"),
        ("port", "missing_port"),
        ("extra_via", "via_model_coverage"),
        ("missing_via", "via_model_coverage"),
        ("band", "outside_via_band"),
        ("long_return", "electrically_long_via"),
        ("mesh", "cross_section_mesh"),
        ("undersampled", "frequency_midpoint_change"),
        ("coarse", "coarse_frequency_grid"),
    ],
)
def test_unresolved_or_undersampled_circuit_withholds_numerics(case, reason):
    d, a, c, m = job()
    if case == "extra_load":
        c["loads"]["ghost"] = {"kind": "open"}
    elif case == "missing_load":
        c["loads"].pop("R1.1")
    elif case == "port":
        c["ports"][0] = "another-pad"
    elif case == "extra_via":
        c["vias"]["ghost"] = m
    elif case == "missing_via":
        c["vias"] = {}
    elif case == "band":
        m["valid_to_hz"] = 1e8
    elif case == "long_return":
        m["valid_to_hz"] = a["sweep"]["stop_hz"] = 2e9
    elif case == "mesh":
        a["settings"]["modal_rtol"] = 1e-12
    elif case == "undersampled":
        a["sweep"]["points"] = 10
    else:
        a["sweep"]["points"] = 2
    item = board.solve(d, base_dir=EX)["analyses"]["path"]
    r = item["result"]
    assert r["status"] == "partial"
    assert r["circuit"]["metrics"] is None and r["circuit"]["sweep"] is None
    assert reason in r["circuit"]["quality"]["reasons"]
    assert any(m["kind"] == "route_circuit" and reason in m["reasons"] for m in item["markers"])
    assert (r["summary"]["windows_ok"] == 0) == (case == "mesh")


@pytest.mark.parametrize(
    "case",
    [
        "same_net",
        "zero_clearance",
        "no_units",
        "same_ports",
        "port_load",
        "open_cap",
        "empty_shunt",
        "band",
        "negative_r",
        "missing_via_source",
        "no_basis",
        "duplicate_barrel",
        "wrong_layer_type",
        "duplicate_layer",
        "huge_sweep",
        "unknown",
        "nan",
    ],
)
def test_invalid_assumptions_are_rejected_before_running(case):
    d, a, c, m = job()
    probe = a["barrels"][0]
    if case == "same_net":
        a["net"] = "GND"
    elif case == "zero_clearance":
        a["clearance_mm"] = 0
    elif case == "no_units":
        d.pop("thickness_unit")
    elif case == "same_ports":
        c["ports"][0] = c["ports"][1]
    elif case == "port_load":
        c["loads"]["J1.1"] = {"kind": "open"}
    elif case == "open_cap":
        c["loads"]["TP1.1"]["capacitance_pf"] = 0.1
    elif case == "empty_shunt":
        c["loads"]["TP1.1"]["kind"] = "shunt"
    elif case == "band":
        m["valid_to_hz"] = 0
    elif case == "negative_r":
        m["series_ohm"] = -0.01
    elif case == "missing_via_source":
        m.pop("source")
    elif case == "no_basis":
        probe.pop("plating_um")
    elif case == "duplicate_barrel":
        a["barrels"].append(probe)
    elif case == "wrong_layer_type":
        probe["reference_layers"] = ["15", "16"]
    elif case == "duplicate_layer":
        probe["reference_layers"] = [15, 15]
    elif case == "huge_sweep":
        a["sweep"]["points"] = 16385
    elif case == "unknown":
        a["guess_loads"] = True
    elif case == "nan":
        m["series_nh"] = float("nan")
    with pytest.raises(ValueError):
        board.BoardTask.model_validate(d)


def test_loops_disconnections_and_singular_denominators_are_not_regularized():
    with pytest.raises(ValueError):
        _order({"a": {"nodes": ["p", "q"]}, "b": {"nodes": ["p", "q"]}}, ["p", "q"])
    with pytest.raises(ValueError):
        _order({"a": {"nodes": ["p", "q"]}, "b": {"nodes": ["t", "x"]}}, ["p", "q"])
    with pytest.raises(ArithmeticError):
        _safe(np.array([1 + 1j, 1e-14]))


@pytest.fixture(scope="module")
def report():
    return board.solve_file(EX / "tree.json")


def test_conditional_and_local_export_do_not_alias_strict_si(report, tmp_path):
    out = tmp_path / "part.s2p"
    with pytest.raises(ValueError):
        board.write_touchstone(report, out, analysis="path")
    for opts in ({}, {"circuit": True, "window": "W1"}, {"window": "W99"}):
        with pytest.raises(ValueError):
            board.write_route_touchstone(report, out, analysis="path", **opts)
    with pytest.raises(ValueError):
        board.write_route_touchstone(report, out.with_suffix(".s4p"), analysis="path", circuit=True)
    assert not out.exists()
    r = report["analyses"]["path"]["result"]
    w = next(p for t in r["runs"] for p in t["windows"] if p["id"] == "W1")
    for opts, source, label in [
        ({"circuit": True}, r["circuit"], "CONDITIONAL CIRCUIT"),
        ({"window": "W1"}, w["result"], "LOCAL WINDOW W1"),
    ]:
        board.write_route_touchstone(report, out, analysis="path", **opts)
        text = out.read_text(encoding="ascii")
        assert label in text and source["result_sha256"] in text and r["board_sha256"] in text
        data = np.loadtxt(out, comments=["!", "#"])
        np.testing.assert_array_equal(data[:, 0], source["sweep"]["frequency_hz"])
        np.testing.assert_array_equal(
            (data[:, 1::2] + 1j * data[:, 2::2]).reshape(-1, 2, 2).transpose(0, 2, 1), waves(source)
        )


def test_scikit_rf_reads_exported_two_ports(report, tmp_path):
    rf = pytest.importorskip("skrf")
    p = tmp_path / "model.s2p"
    board.write_route_touchstone(report, p, analysis="path", circuit=True)
    n = rf.Network(str(p))
    np.testing.assert_allclose(n.s, waves(report["analyses"]["path"]["result"]["circuit"]), atol=1e-15)
    np.testing.assert_allclose(n.z0, 50)


def sign(r):
    r["result_sha256"] = digest({k: v for k, v in r.items() if k != "result_sha256"})


@pytest.mark.parametrize(
    "case",
    [
        "board_digest",
        "route_digest",
        "circuit_digest",
        "via_source",
        "passivity",
        "port_order",
        "grid",
        "window",
        "spec",
    ],
)
def test_inconsistent_exports_leave_the_old_file_untouched(report, tmp_path, case):
    bad = copy.deepcopy(report)
    r = bad["analyses"]["path"]["result"]
    c = r["circuit"]
    w = next(p for t in r["runs"] for p in t["windows"] if p["id"] == "W1")
    if case == "board_digest":
        bad["name"] = "different"
    elif case == "route_digest":
        r["status"] = "abstain"
    elif case == "circuit_digest":
        c["sweep"]["s_real"][0][0][1] = 0.99
    elif case == "via_source":
        c["board_sha256"] = "9" * 64
    elif case == "passivity":
        c["sweep"]["s_real"][0][0][0] = 1.01
    elif case == "port_order":
        c["port_order"] = list(reversed(c["port_order"]))
    elif case == "grid":
        c["sweep"]["frequency_hz"][10] += 1
    elif case == "window":
        w["end_mm"] = [0, 0]
    elif case == "spec":
        w["result"]["geometry"]["reference_net"] = "RETURN"
        sign(w["result"])
    if case != "circuit_digest":
        sign(c)
    if case != "route_digest":
        sign(r)
    if case != "board_digest":
        sign(bad)
    out = tmp_path / "keep.s2p"
    out.write_bytes(b"previous")
    opts = {"window": "W1"} if case in {"window", "spec"} else {"circuit": True}
    with pytest.raises(ValueError):
        board.write_route_touchstone(bad, out, analysis="path", **opts)
    assert out.read_bytes() == b"previous"


def test_cli_failure_does_not_substitute_a_window_for_an_unavailable_circuit(tmp_path):
    d, _, c, _ = job()
    c["vias"] = {}
    design = tmp_path / "source"
    design.mkdir()
    (design / "Tree.epcb2").write_bytes((EX / "Tree.epcb2").read_bytes())
    task = design / "task.json"
    task.write_text(json.dumps(d), encoding="utf8")
    out = tmp_path / "existing.s2p"
    out.write_bytes(b"old")
    dst = tmp_path / "result.json"
    assert main([str(task), "--touchstone", str(out), "--circuit", "-o", str(dst)]) == 3
    row = json.loads(dst.read_bytes())["analyses"]["path"]
    assert row["status"] == "partial" and row["result"]["summary"]["windows_ok"] == 6
    assert out.read_bytes() == b"old"


def _analytic_route_record():
    """A test-only audit input for the original archive, which predates route decks."""
    from benchmarks.external.route_spice import _deck

    examples = {}
    for stem in ("tree", "via-route"):
        report = board.solve_file(EX / (stem + ".json"))
        route = report["analyses"]["path"]["result"]
        circuit = route["circuit"]
        line = next(link for link in circuit["links"].values() if link["kind"] == "line")
        z, delay = line["z0_ohm"], line["flight_ps"] / line["length_mm"]
        error = abs(waves(circuit) - abcd(circuit, stem))
        examples[stem] = {
            "status": report["status"],
            "board_sha256": report["board"]["board_sha256"],
            "board_code_sha256": board.code_hash(),
            "request_sha256": report["provenance"]["input_sha256"],
            "backend": "python",
            "windows": route["summary"]["windows_ok"],
            "z0_ohm": z,
            "ps_per_mm": delay,
            "deck_sha256": [sha256(_deck(stem, i, z, delay).encode()).hexdigest() for i in (1, 2)],
            "ac_points_per_direction": len(error) - 1,
            "circuit_metrics": circuit["metrics"],
            "dc_closed_form_max_abs": float(error[0].max()),
            "max_abs_ac_by_port": error[1:].max(axis=0).tolist(),
            "max_abs": float(error.max()),
        }
    routes = {
        "format": "pcbphys.route.spice/1",
        "hardware_validation": "not_established",
        "ngspice_version": "synthetic-ABCD",
        "examples": examples,
    }
    sign(routes)
    return {"routes": routes, "backend": "python", "transients": {"ngspice": "synthetic-ABCD"}}


def test_rehashed_ngspice_evidence_cannot_hide_a_bad_direction():
    from tools import physics_audit, physics_replay, release

    data = json.loads((physics_replay.DEST / "reference.json").read_bytes())
    for name in release.ROUTE_FILES:
        assert (physics_replay.ROOT / name).is_file()
    if "routes" not in data:
        # Only the known, signed pre-route archive gets an independent fixture.
        # A lost section in any newer archive must still fail this test.
        assert physics_audit._signed(data)
        assert (
            data["result_sha256"] == "3de37589ab2fd8fee73f2f836b365c58c12ffe616d020b6e75e802259d5b3f87"
        )
        data = _analytic_route_record()
        physics_audit._routes(data)
        data["routes"]["examples"]["tree"]["board_code_sha256"] = "0" * 64
        sign(data["routes"])
    # Source edits invalidate the archived identity, as the production audit
    # must enforce. Exercise numeric tampering with a synthetic in-memory copy
    # bound to today's code/request, retaining every archived AC/DC value,
    # board hash and metric. Never rewrite or refresh the historical evidence.
    identities = {
        stem: digest(board.load_task(EX / (stem + ".json")).model_dump())
        for stem in data["routes"]["examples"]
    }
    if any(
        e["board_code_sha256"] != board.code_hash() or e["request_sha256"] != identities[stem]
        for stem, e in data["routes"]["examples"].items()
    ):
        with pytest.raises(ValueError, match="route fixtures"):
            physics_audit._routes(data)
    for stem, e in data["routes"]["examples"].items():
        e["board_code_sha256"] = board.code_hash()
        e["request_sha256"] = identities[stem]
    sign(data["routes"])
    physics_audit._routes(data)
    for i, j in ((1, 0), (0, 1)):
        bad = copy.deepcopy(data)
        bad["routes"]["examples"]["tree"]["max_abs_ac_by_port"][i][j] = 1e-4
        sign(bad["routes"])
        with pytest.raises(ValueError, match="route AC discrepancy"):
            physics_audit._routes(bad)


def test_default_open_load_has_stable_identity_across_api_inputs(tmp_path):
    d, _, _, _ = job()
    spec = board.BoardTask.model_validate(d)
    direct = board.solve(d, base_dir=EX)
    assert direct == board.solve(spec, base_dir=EX) == board.solve_file(EX / "tree.json")
    assert direct["provenance"]["input_sha256"] == digest(spec.model_dump())
    board.write_route_touchstone(direct, tmp_path / "api.s2p", analysis="path", circuit=True)
