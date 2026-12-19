"""Four-drive extraction controls. The selected reference records are public fixtures."""

import json
from xml.etree import ElementTree as ET

import numpy as np
import pytest
from benchmarks import coupling_multiport as multi
from benchmarks import coupling_wave as wave
from tools.multilayer_replay import read, sha

DIR = wave.REF / "fdtd"
P2 = "partial-4-coarse-p2"
REPORT = read(wave.REF.parent / "partial-4.json")


@pytest.mark.parametrize("reciprocal", [True, False])
def test_solve_mixed_incidence_without_projecting_onto_symmetry(reciprocal):
    rng = np.random.default_rng(421)

    def z():
        return rng.normal(size=(8, 4, 4)) + 1j * rng.normal(size=(8, 4, 4))

    s = z() * 0.08
    if reciprocal:
        s = s + s.transpose(0, 2, 1)
    a = z() * 0.01
    a[:, np.arange(4), np.arange(4)] = 1
    b = s @ a
    assert abs(b - s).max() > 1e-3
    out, q = multi.recover(a, b)
    np.testing.assert_allclose(out, s, rtol=0, atol=1e-15)
    assert q["max_condition"] < 1.2 and q["max_reconstruction_abs"] < 1e-15


@pytest.mark.parametrize("issue", ["short", "swap", "dependent", "corrupt", "no_points", "shape"])
def test_degenerate_ill_scaled_or_permuted_drives(issue):
    a = np.eye(4)[None, ...]
    b = a.copy()
    if issue == "short":
        a = a[:, :, :3]
    if issue == "swap":
        a = a[:, :, [0, 2, 1, 3]]
    if issue == "dependent":
        a[:] = 1
    if issue == "corrupt":
        b[0, 1, 1] = np.inf
    if issue == "no_points":
        a, b = a[:0], b[:0]
    if issue == "shape":
        a, b = a[0], b[0]
    with pytest.raises(ValueError):
        multi.recover(a, b)


def test_same_clocks_and_only_excitation_changed():
    x, meta, c, _ = multi._launch(DIR, "partial-4", "coarse", 1, REPORT)
    y, other, cc, _ = multi._launch(DIR, "partial-4", "coarse", 2, REPORT)
    assert c == cc and meta["drive"] == 1 and other["drive"] == 2
    for drive, raw in enumerate((x, y)):
        a, b, ac, bc = raw
        for incident in (a, ac):
            np.testing.assert_allclose(incident[:, drive], 1, atol=1e-15, rtol=0)
            assert abs(np.delete(incident, drive, axis=1)).max() < 0.01
        assert abs(b - bc).max() < 1e-4
    one, _, _ = wave._one(DIR, "partial-4", "coarse", REPORT)
    idx = np.searchsorted(multi.F, wave.F)
    for i, p in enumerate(wave.PORTS):
        np.testing.assert_allclose(
            wave._ri(x[1][idx, i]), one["ports"][p]["outgoing_ri"], atol=1e-12, rtol=0
        )


def test_missing_launch_never_inferred(tmp_path):
    with pytest.raises(FileNotFoundError):
        multi._one(tmp_path, "partial-4", "coarse", REPORT)


@pytest.mark.parametrize(
    "fault",
    [
        "swapped",
        "script",
        "probes",
        "signal",
        "clock",
        "source",
        "polarity",
        "ground",
        "digest",
        "stride",
        "different_report",
    ],
)
def test_wrong_launch_cannot_pass_replay(tmp_path, fault):
    path = tmp_path / P2
    record = read(DIR / (P2 + ".json"))
    xml = ET.parse(DIR / (P2 + ".xml"))
    with np.load(DIR / (P2 + ".npz"), allow_pickle=False) as data:
        raw = {k: data[k] for k in data}
    report = REPORT
    if fault == "swapped":
        record["driven_port"] = 3
    if fault == "script":
        record["geometry_script_sha256"] = "0" * 64
    if fault == "probes":
        xml.find(".//ProbeBox[@Name='port_it_1']").set("Weight", "-1")
    if fault == "signal":
        xml.find("FDTD/Excitation").set("fc", "4e+09")
    if fault == "clock":
        raw["port_it_2"][:, 0] -= record["time_step_s"] * 0.5
    if fault == "source":
        xml.find(".//Properties/Excitation//P1").set("X", "-6")
    if fault == "polarity":
        xml.find(".//Properties/Excitation").set("Excite", "0,0,1")
    if fault == "ground":
        xml.find("FDTD/BoundaryCond").set("zmin", "PML_8")
    if fault == "stride":
        raw["port_ut_3"] = raw["port_ut_3"][::2]
    if fault == "different_report":
        report = read(wave.REF.parent / "partial-4-wide.json")
    xml.write(path.with_suffix(".xml"))
    np.savez(path.with_suffix(".npz"), **raw)
    record["xml_sha256"] = sha(path.with_suffix(".xml"))
    record["npz_sha256"] = sha(path.with_suffix(".npz")) if fault != "digest" else "a" * 64
    path.with_suffix(".json").write_text(json.dumps(record), encoding="utf8")
    with pytest.raises((ValueError, AssertionError)):
        multi._launch(tmp_path, "partial-4", "coarse", 2, report)


def test_signed_grid_variation_exposes_reversal():
    a = np.zeros((len(multi.F), 4, 4))
    a[:, [1, 3], 0] = 0.03
    b = 0.5 * a
    old = a.copy()
    old[3, 1, 0] = 0
    cut = a.copy()
    cut[5, 3, 0] *= 0.6
    data = multi._rank(a, b, [old, b], [cut, b], [old, b])
    assert data["next"]["same_direction_points"] == len(multi.F) - 1
    assert data["next"]["min_delta_minus_observed_changes"] < 0
    assert data["fext"]["min_delta_minus_observed_changes"] == pytest.approx(0.003)


def test_ri_order_and_touchstone_preserve_nonsymmetric_matrix(tmp_path):
    pytest.importorskip("skrf")
    rng = np.random.default_rng(42)
    report = {
        "cases": {},
        "port_order": list(multi.NAMES),
        "reference_ohm": 50.0,
        "frequency_hz": multi.F.tolist(),
        "result_sha256": "a" * 64,
    }
    for key in wave.CASES:
        data = rng.normal(size=(len(multi.F), 4, 4, 2)) * 0.15
        report["cases"][key] = [
            {"mesh": "fine", "drives": [{"drive": i} for i in range(1, 5)], "s_ri": data.tolist()}
        ]
        (tmp_path / (key + "-fdtd.s4p")).write_bytes(multi.network_bytes(report, key))
    multi.verify_files(report, tmp_path)
    report["cases"]["partial-4"][0]["s_ri"][0][1][2][0] = 0
    with pytest.raises(ValueError):
        multi.verify_files(report, tmp_path)
