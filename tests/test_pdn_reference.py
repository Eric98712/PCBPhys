"""Independent RLC mesh / open-line checks. The archived ngspice run needs no local library."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pytest
from benchmarks.external import pdn_reference as ref
from scipy.constants import mu_0

from pcbphys.contract import decode, digest
from pcbphys.pdn import impedance, load_task, solve


def _job(name="shared"):
    return load_task(ref.JOBS / (name + ".pdn"))


def test_sheet_low_and_high_frequency_limits():
    # With one-sided diffusion the low-frequency internal inductance is mu*t/3 per foil.
    plane = _job().plane
    h = plane.dielectric_mm / 1000
    t = np.asarray(plane.copper_um) * 1e-6
    low = ref.material(plane, 1e3)
    assert low.r == pytest.approx(sum(plane.rho_ohm_m / t), rel=1e-6)
    assert low.l == pytest.approx(mu_0 * (h + sum(t) / 3), rel=1e-6)
    high = ref.material(plane, 1e9)
    assert high.r == pytest.approx(2 * np.sqrt(high.omega * mu_0 * plane.rho_ohm_m / 2), rel=1e-10)
    assert high.r == pytest.approx((high.l - mu_0 * h) * high.omega, rel=1e-10)


@pytest.mark.parametrize(("name", "frequency"), [("shared", 13e6), ("budget", 1e5), ("cavity", 745e6)])
def test_finite_volume_kcl_stamps_match_discrete_transform(name, frequency):
    grid = ref.Mesh(_job(name), 19, 13)
    assert grid.dx != grid.dy
    np.testing.assert_allclose(grid.electrode().sum(axis=0), 1, atol=1e-13, rtol=0)
    assert np.count_nonzero(grid.electrode()) > len(grid.job.ports)
    np.testing.assert_allclose(grid.dct(frequency), grid.nodal(frequency), atol=1e-10, rtol=1e-8)


def test_simultaneous_shunts_and_reciprocal_area_transformers():
    source = _job()
    data = source.model_dump()
    data["shunts"].append(dict(data["shunts"][-1], id="second", l_nh=0, c_nf=230.0))
    job = type(source).model_validate(data)
    grid = ref.Mesh(job, 27, 19)
    deck = ref.spice_deck(grid, 13e6, 1)
    assert "Lterm3" not in deck and "Cterm3" in deck
    assert deck.count("Fdraw3_") == deck.count("Eavg3_") > 1
    np.testing.assert_allclose(grid.dct(13e6), grid.nodal(13e6), atol=1e-11, rtol=1e-9)


def test_stripe_integral_including_self_port():
    """Direct quadrature over a rectangle or two triangles checks the closed form's self correction."""
    job = ref.stripes(_job())
    freq = 8.4e8
    z = ref.stripe_exact(job, freq)
    m = ref.material(job.plane, freq)
    length, width = np.asarray(job.plane.size_mm) * 1e-3
    k = np.sqrt(m.series * m.parallel)
    normal = m.series / (width * k * np.sinh(k * length))
    nodes, weights = np.polynomial.legendre.leggauss(16)
    nodes, weights = (nodes + 1) / 2, weights / 2
    for i, a in enumerate(job.ports):
        for j, b in enumerate(job.ports[i:], start=i):
            left = (a.at_mm[0] - job.plane.origin_mm[0] - a.size_mm[0] / 2) * 1e-3
            right = (b.at_mm[0] - job.plane.origin_mm[0] - b.size_mm[0] / 2) * 1e-3
            x = left + nodes[:, None] * a.size_mm[0] * 1e-3
            y = right + nodes[None, :] * b.size_mm[0] * 1e-3
            w = np.outer(weights, weights)
            if i == j:
                x = left + nodes[:, None] * (y - left)
                w *= 2 * nodes[None, :]
            calc = normal * np.sum(w * np.cosh(k * x) * np.cosh(k * (length - y)))
            assert z[i, j] == pytest.approx(calc, rel=1e-12, abs=1e-12)


@pytest.mark.parametrize("loaded", [False, True])
def test_asymmetric_stripes_open_or_terminated(loaded):
    grid = ref._exact_check(loaded)
    assert grid["solver_vs_exact"]["samples"] == 540
    assert grid["solver_vs_exact"]["max_relative_complex_difference"] < 1e-5
    assert grid["max_excess_above_spatial_only_bound_ohm"] < 1e-10


def test_analytic_refuses_nonuniform_transverse_injection():
    with pytest.raises(ValueError, match="full-width"):
        ref.stripe_exact(_job(), 1e6)


def test_evidence_integrity_and_real_circuit_execution():
    raw = decode(ref.OUT.read_bytes())
    assert raw["format"] == "pcbphys.pdn.reference/1"
    assert raw["hardware_validation"] == "not_established"
    assert raw["result_sha256"] == digest({k: v for k, v in raw.items() if k != "result_sha256"})
    code = Path(ref.__file__).read_bytes().replace(b"\r\n", b"\n")
    assert raw["reference_source_sha256"] == hashlib.sha256(code).hexdigest()
    external = raw["ngspice"]
    assert external["version"] and len(external["library_sha256"]) == 64
    assert external["decks"] == 31 and external["cells_xy"] == [19, 13]
    assert {c["case"] for c in external["checks"]} == set(ref.ANCHORS)
    assert sum(c["ngspice_vs_dct"]["samples"] for c in external["checks"]) == 137
    assert max(c["ngspice_vs_dct"]["max_relative_complex_difference"] for c in external["checks"]) < 1e-7


@pytest.mark.parametrize("name", ref.ANCHORS)
def test_archived_anchor_values_and_peaks_replay(name):
    data = decode(ref.OUT.read_bytes())
    record = next(case for case in data["finite_volume"] if case["case"] == name)
    task = _job(name)
    result = solve(task, include_curves=False)
    assert result["status"] == "ok" and result["task_sha256"] == record["task_sha256"]
    assert result["code_sha256"] == record["solver_code_sha256"]
    frequencies = record["frequency_hz"]
    assert frequencies == ref.ANCHORS[name]
    response = impedance(task, frequencies)
    assert response.accepted
    z = response.z_ohm
    assert all(p.id == name for p, name in zip(task.ports, record["ports"], strict=True))
    for actual, stored in zip(task.probes, record["probes"], strict=True):
        i = record["ports"].index(actual.observe)
        j = record["ports"].index(actual.drive)
        re, im = np.array(stored["pcbphys_ohm_ri"]).T
        np.testing.assert_allclose(z[:, i, j], re + 1j * im, rtol=1e-8, atol=1e-11)
        re, im = np.array(stored["finest_mesh_ohm_ri"]).T
        errors = ref.errors(z[:, i, j], re + 1j * im)
        assert errors["max_relative_complex_difference"] < 1e-3
    levels = record["levels"]
    assert [d["pitch_mm"] for d in levels] == list(ref.LEVELS_MM)
    assert levels[-1]["solver_vs_mesh"]["max_relative_complex_difference"] < 1e-3
    assert levels[-1]["solver_vs_mesh"]["max_wrapped_phase_difference_deg"] < 0.06
    assert record["dct_vs_sparse_on_19x13"]["max_relative_complex_difference"] < 1e-7
    assert len(record["independent_peaks"]) == (len(task.probes) if name in ref.PEAK_BANDS else 0)
    for stored in record["independent_peaks"]:
        actual = next(p for p in result["probes"] if p["id"] == stored["probe"])
        reference = stored["finite_volume"]
        assert actual["peak_hz"] == pytest.approx(reference["frequency_hz"], rel=1e-3)
        assert actual["peak_mohm"] == pytest.approx(reference["magnitude_ohm"] * 1000, rel=2e-3)
