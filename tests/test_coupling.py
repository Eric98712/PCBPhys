"""Passivity, invariants, comparisons and adversarial geometry for two physical routes."""

import json
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
from benchmarks.coupling_reference import CASES, direct, fast, integrated, triangles
from scipy.constants import c

from pcbphys.coupling import solve
from pcbphys.coupling.export import accepted_arrays
from pcbphys.coupling.field import _asymmetric
from pcbphys.coupling.geometry import _split
from pcbphys.si import solve as symmetric
from pcbphys.si.board import UnsupportedBoard

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/coupling"


def task(key):
    return json.loads((EX / (key + ".json")).read_bytes())


def spectrum(r):
    return np.array(r["sweep"]["s_real"]) + 1j * np.array(r["sweep"]["s_imag"])


def test_no_assumed_load_reference_or_time_response():
    request = task("intrinsic")
    result = solve(request)
    assert result["status"] == "ok"
    assert result["scope"] == "intrinsic_quasi_static"
    assert result["sweep"] is result["port_order"] is result["reference_ohm"] is None
    m = result["metrics"]
    assert m["next"] is m["fext"] is None
    (row,) = result["intervals"]
    (section,) = result["sections"]
    assert row["next"] is row["fext"] is None
    assert m["line_lengths_mm"] == [12.0, 12.0]
    assert m["integrated_cm_pf"] == pytest.approx(0.0904732, rel=1e-5)
    assert m["integrated_lm_nh"] == pytest.approx(0.599343, rel=1e-5)
    assert row["cm_pf_per_m"] == pytest.approx(-section["c_f_m"][0][1] * 1e12)
    assert row["lm_nh_per_m"] == pytest.approx(section["l_h_m"][0][1] * 1e9)
    assert row["k_c"] == m["max_k_c"] and row["k_l"] == m["max_k_l"]
    with pytest.raises(ValueError):
        accepted_arrays(result)


@pytest.mark.parametrize("case", list(CASES))
def test_full_domain_charge_and_duality(case):
    model = fast(CASES[case])
    assert model.residual < 1e-8
    for a in (model.ind, model.vacuum, model.cap):
        np.testing.assert_allclose(a, a.T, rtol=0, atol=1e-20)
        assert min(np.linalg.eigvalsh(a)) > 0
    assert model.cap[0, 1] < 0 < model.ind[0, 1]
    np.testing.assert_allclose(model.ind @ model.vacuum * c**2, np.eye(2), atol=1e-13)


@pytest.mark.parametrize("case", ["short", "mirror", "laminate", "buried", "sheet"])
def test_triangle_reference(case):
    pytest.importorskip("skfem")
    m = fast(CASES[case])
    a, b, _, residual = triangles(CASES[case], 6)
    assert residual < 1e-8
    np.testing.assert_allclose(m.cap, b, rtol=0.009)
    np.testing.assert_allclose(m.vacuum, a, rtol=0.009)


def test_equal_width_limit_of_full_mesh_matches_half_space():
    case = CASES["mirror"]
    w1, w2, g, t, lo, hi, side = case
    a, b, e = _asymmetric(w1, w2, g, t, lo, hi, side, 12, 96)
    m = fast(case)
    assert e < 1e-8
    np.testing.assert_allclose(m.vacuum, a, rtol=3e-9)
    np.testing.assert_allclose(m.cap, b, rtol=3e-9)


@pytest.mark.parametrize("n", [1.0, 2.5, 4.2, 9.0])
def test_homogeneous_striplines(n):
    case = (0.4, 0.24, 0.27, 0.035, ((0.2, n),), ((0.3, n),), n)
    m = fast(case)
    np.testing.assert_allclose(m.cap, n * m.vacuum, rtol=1e-9)
    np.testing.assert_allclose(m.ind @ m.cap * c**2, n * np.eye(2), atol=1e-9)


@pytest.mark.parametrize("r", [0.1, 0.7, 2.0])
def test_uniform_scaling_invariance(r):
    original = task("intrinsic")
    item = deepcopy(original)
    for k in ("height_mm", "thickness_mm"):
        item["stackup"][k] *= r
    p = item["sections"][0]
    p["widths_mm"] = [v * r for v in p["widths_mm"]]
    p["gap_mm"] *= r
    p["length_mm"] *= r
    a, b = map(solve, (original, item))
    for key in ("k_c", "k_l", "cm_pf_per_m", "lm_nh_per_m"):
        assert a["intervals"][0][key] == pytest.approx(b["intervals"][0][key], rel=1e-8)
    for key in ("integrated_cm_pf", "integrated_lm_nh"):
        assert a["metrics"][key] * r == pytest.approx(b["metrics"][key], rel=1e-8)


@pytest.mark.parametrize(
    "case", ["partial-4", "partial-4-wide", "inner-6", "stepped-4", "varying", "contiguous", "separated"]
)
def test_four_ports_against_matrix_exponential_and_bilinear_quadrature(case):
    r = solve(task(case), base_dir=EX)
    assert r["status"] == "ok", r["quality"]
    hz, s = accepted_arrays(r)
    assert abs(s - s.transpose(0, 2, 1)).max() < 1e-12
    np.testing.assert_allclose(
        s.conj().transpose(0, 2, 1) @ s, np.broadcast_to(np.eye(4), s.shape), atol=1e-12
    )
    if hz[0] == 0:
        np.testing.assert_allclose(s[0], np.eye(4)[[2, 3, 0, 1]], atol=1e-12)
    np.testing.assert_allclose(s[::11], direct(r["sections"], 50, hz[::11]), rtol=0, atol=1e-12)
    for label, port in [("next", 1), ("fext", 3)]:
        m = r["metrics"][label]
        parts = integrated(r, port, m["frequency_hz"])
        total = 0j
        projection = 0.0
        for row in r["intervals"]:
            term = row[label]
            values = np.array([complex(*term[k]) for k in ("electric_ri", "magnetic_ri")])
            np.testing.assert_allclose(parts[row["index"]], values, atol=1e-12)
            total += sum(values)
            projection += term["projection"]
        assert total == pytest.approx(complex(*m["response_ri"]), abs=1e-12)
        assert projection == pytest.approx(m["peak_abs"], abs=1e-12)
        assert r["quality"]["diagnostics"]["reconstruction_max_abs"] < 1e-12


def test_signed_projection_retains_destructive_interference():
    a, b = (solve(task(name)) for name in ("contiguous", "separated"))
    for key in (
        "line_lengths_mm",
        "coupled_length_mm",
        "integrated_cm_pf",
        "integrated_lm_nh",
        "max_k_c",
        "max_k_l",
    ):
        assert a["metrics"][key] == b["metrics"][key]
    assert b["metrics"]["next"]["peak_abs"] < a["metrics"]["next"]["peak_abs"] / 7
    assert min(row["next"]["projection"] for row in b["intervals"]) < 0


def test_split_record_preserves_physics_and_phase():
    job = task("contiguous")
    r = solve(job)
    a, p, b = job["sections"]
    job["sections"] = [a, {**p, "length_mm": 0.1}, {**p, "length_mm": 4.9}, {**p, "length_mm": 7.0}, b]
    rr = solve(job)
    np.testing.assert_allclose(spectrum(r), spectrum(rr), atol=3e-14)
    for label in ("next", "fext"):
        for key in ("electric_ri", "magnetic_ri", "projection"):
            np.testing.assert_allclose(
                r["intervals"][0][label][key],
                np.sum([row[label][key] for row in rr["intervals"]], axis=0),
                atol=1e-13,
            )


@pytest.mark.parametrize("reverse", ["nets", "route", "both"])
def test_direction_and_line_swap_are_permutations(reverse):
    job = task("varying")
    r = solve(job)
    order = np.arange(4)
    if reverse in ("nets", "both"):
        for item in job["sections"]:
            item["widths_mm"].reverse()
            if "lengths_mm" in item:
                item["lengths_mm"].reverse()
        order = order[[1, 0, 3, 2]]
    if reverse in ("route", "both"):
        job["sections"].reverse()
        order = order[[2, 3, 0, 1]]
    m = solve(job)
    np.testing.assert_allclose(spectrum(m), spectrum(r)[:, order][:, :, order], atol=3e-13)


def test_equal_width_changing_gap_reuses_prior_modal_solution():
    job = task("varying")
    pairs = [dict(p, widths_mm=[p["widths_mm"][0]] * 2) for p in job["sections"] if p["kind"] == "pair"]
    job["sections"] = pairs
    r = solve(job)
    legacy = {
        **job,
        "format": "pcbphys.si/1",
        "loss": {"model": "lossless"},
        "settings": {"extent_h": 96.0},
    }
    legacy["segments"] = [
        {"width_mm": p["widths_mm"][0], "length_mm": p["length_mm"], "gap_mm": p["gap_mm"]}
        for p in legacy.pop("sections")
    ]
    rr = symmetric(legacy)
    assert r["status"] == rr["status"] == "ok"
    np.testing.assert_allclose(spectrum(r), spectrum(rr), atol=1e-13)


def test_kicad_projected_overlap_and_steps():
    r = solve(task("partial-4"), base_dir=EX)
    assert r["context"]["signal_layer"] == "F.Cu" and r["context"]["reference_layers"] == ["In1.Cu"]
    assert r["metrics"]["line_lengths_mm"] == [12.0, 80.0]
    assert len(r["sections"]) == 5
    (p,) = r["intervals"]
    assert p["offsets_mm"] == [0, 34] and p["widths_mm"] == [0.4, 0.24] and p["length_mm"] == 12
    assert p["gap_mm"] == 0.27 and len(p["sources"]) == 6
    assert len({a["uuid"] for a in p["sources"]}) == 4
    for i in (1, 2):
        traces = [t for t in p["sources"] if t["line"] == i]
        assert traces[0]["start_mm"][0] == 119 and traces[-1]["end_mm"][0] == 131
    stepped = solve(task("stepped-4"), base_dir=EX)
    assert [t["length_mm"] for t in stepped["intervals"]] == [11, 6, 7, 9, 7]
    assert [t["gap_mm"] for t in stepped["intervals"]] == [0.36, 0.46, 0.42, 0.32, 0.36]
    assert [t["offsets_mm"][1] for t in stepped["intervals"]] == [20, 31, 37, 44, 53]
    for label in ("integrated_cm_pf", "integrated_lm_nh", "max_k_c", "max_k_l"):
        assert r["metrics"][label] == pytest.approx(solve(task("intrinsic"))["metrics"][label])


def _row(a, b, h, w=0.25):
    return {"a": a, "b": b, "h": h, "w": w, "uuid": "example"}


@pytest.mark.parametrize("lead,tail", [(0.0, 0.0), (1.0, 6.0), (3.0, -3.0), (-1.0, -2.0), (-3.0, 5.0)])
def test_port_order_independent_leads(lead, tail):
    a = [_row(0.0, 12.0, 2.0)]
    b = [_row(lead, 12 + tail, 2.5)]
    sections, _ = _split([a, b], (1.0, 0.0), 0.0)
    assert sum(p.lengths[0] for p in sections) == 12
    assert sum(p.lengths[1] for p in sections) == 12 + tail - lead
    assert sum(s.length_mm for s in sections if s.kind == "pair") == min(12, 12 + tail) - max(0, lead)


@pytest.mark.parametrize(
    "case,expected",
    [
        ("apart", "no_parallel_overlap"),
        ("caps", "touching_traces"),
        ("inset", "staggered_inset"),
        ("very_short", "unresolved_boundary"),
        ("tiny_gap", "unresolved_gap"),
    ],
)
def test_unresolved_boundaries(case, expected):
    a = [_row(0, 5, 2, 0.5), _row(5, 10, 2, 0.2)]
    b = [_row(0, 5, 2.4, 0.2), _row(5, 10, 2.4, 0.5)]
    if case == "apart":
        b = [_row(11, 14, 3)]
    elif case in {"inset", "very_short"}:
        b = [_row(1e-6, 9, 3)]
    elif case == "tiny_gap":
        b = [_row(0, 10, 2.375001)]
    with pytest.raises(UnsupportedBoard) as e:
        _split([a, b], (1.0, 0.0), 1 if case == "inset" else 0)
    assert e.value.code == expected


@pytest.mark.parametrize("case", ["partial-4-slot", "inner-6-gap"])
def test_source_coordinates_omit_invalid_score(case):
    r = solve(task(case), base_dir=EX)
    assert r["status"] == "abstain" and r["quality"]["reasons"] == ["reference_gap"]
    assert r["context"]["affected_reference"] == "In1.Cu"
    assert r["quality"]["coordinates_mm"][0] == 125
    assert r["sections"] == r["intervals"] == []
    assert r["metrics"] is r["sweep"] is None
