"""Independent field references, invariants, convergence and strict geometry."""

from __future__ import annotations

import itertools

import numpy as np
import pytest
from benchmarks.si_coupled_reference import modes, response, spectral_modes
from scipy.constants import c, epsilon_0
from scipy.special import ellipk

from pcbphys.si import solve
from pcbphys.si.section import extract


def cross(**overrides):
    return extract(
        **(
            {
                "kind": "microstrip",
                "width_mm": 0.4,
                "gap_mm": None,
                "height_mm": 0.2,
                "thickness_mm": 0.035,
                "er": 4.2,
                "extent": 48.0,
            }
            | overrides
        )
    )


@pytest.mark.parametrize("kind", ["stripline", "microstrip"])
@pytest.mark.parametrize("gap", [None, 0.05, 0.3, 1.0])
@pytest.mark.parametrize("thickness", [0.0, 0.035])
def test_maxwell_energy_participation_and_scaling(kind, gap, thickness):
    kw = {"kind": kind, "gap_mm": gap, "thickness_mm": thickness}
    ref = cross(**kw)
    assert max(v for k, v in ref.diagnostics.items() if k.endswith("_rel")) < 1e-8
    assert ref.c_f_m.shape == ((1, 1) if gap is None else (2, 2))
    assert np.allclose(ref.c_f_m, ref.c_f_m.T, atol=0)
    for m in (ref.c_f_m, ref.c0_f_m, ref.csub_f_m):
        assert np.linalg.eigvalsh(m).min() > 0
    if gap:
        assert ref.c_f_m[0, 1] < 0
        assert ref.c_f_m.sum(axis=1).min() > 0
    if kind == "stripline":
        np.testing.assert_allclose(ref.c_f_m, ref.c0_f_m * 4.2, atol=1e-23)
        np.testing.assert_allclose(ref.csub_f_m, ref.c_f_m, atol=1e-23)
    else:
        assert np.linalg.eigvalsh(ref.c_f_m - ref.csub_f_m).min() > 0
    # Maxwell energy derivative wrt the loaded substrate's relative permittivity.
    d = 0.001
    change = (cross(**kw, er=4.2 + d).c_f_m - cross(**kw, er=4.2 - d).c_f_m) * 4.2 / (2 * d)
    np.testing.assert_allclose(change, ref.csub_f_m, rtol=1e-6, atol=1e-18)
    scaled = cross(
        kind=kind,
        width_mm=4.0,
        gap_mm=None if gap is None else gap * 10,
        height_mm=2.0,
        thickness_mm=10 * thickness,
    )
    np.testing.assert_allclose(ref.c_f_m, scaled.c_f_m, rtol=1e-8, atol=1e-19)


@pytest.mark.parametrize("width", [0.05, 0.2, 0.5, 1.0])
def test_isolated_stripline_conformal_map(width):
    field = cross(kind="stripline", width_mm=width, er=3.6, thickness_mm=0)
    k = np.tanh(np.pi * width / (4 * 0.2))
    ref = ellipk(1 - k * k) / ellipk(k * k) / (4 * epsilon_0 * c * np.sqrt(3.6))
    z = 1 / (c * np.sqrt(field.c0_f_m[0, 0] * field.c_f_m[0, 0]))
    assert z == pytest.approx(ref, rel=0.0001)


@pytest.mark.parametrize("kind", ["stripline", "microstrip"])
@pytest.mark.parametrize("gap", [0.05, 0.2, 0.6])
def test_coupled_lines_against_separate_analytic_and_integral_references(kind, gap):
    geom = {"kind": kind, "width_mm": 0.2, "height_mm": 0.2, "gap_mm": gap, "er": 4.0}
    truth = modes(**geom)
    high = spectral_modes(**geom, order=36)
    np.testing.assert_allclose(high.z_ohm, truth.z_ohm, rtol=1e-9)
    np.testing.assert_allclose(high.eeff, truth.eeff, rtol=1e-9)
    assert truth.z_ohm[0] > truth.z_ohm[1]
    result = solve(
        {
            "format": "pcbphys.si/1",
            "name": "pair",
            "stackup": {"kind": kind, "height_mm": 0.2, "thickness_mm": 0.0, "er": 4.0},
            "segments": [{"length_mm": 50.0, "width_mm": 0.2, "gap_mm": gap}],
            "loss": {"model": "lossless"},
            "reference_ohm": 50.0,
            "sweep": {"start_hz": 0.0, "stop_hz": 4e9, "points": 101},
        }
    )
    assert result["status"] == "ok"
    orig = result["sections"][0]
    np.testing.assert_allclose(orig["z_quasistatic_ohm"], truth.z_ohm, rtol=5e-4)
    assert orig["differential_ohm"] == 2 * orig["z_quasistatic_ohm"][1]
    assert orig["common_ohm"] == orig["z_quasistatic_ohm"][0] / 2
    freq = result["sweep"]
    measured = np.array(freq["s_real"]) + 1j * np.array(freq["s_imag"])
    np.testing.assert_allclose(measured, response(truth, freq["frequency_hz"]), rtol=0, atol=0.002)
    assert result["quality"]["unitarity_max_abs"] < 1e-12
    assert result["quality"]["max_singular_value"] <= 1 + 1e-12


def test_field_converges_without_destroying_weak_coupling():
    args = {"kind": "microstrip", "width_mm": 0.2, "height_mm": 0.2, "gap_mm": 0.3, "er": 4.2}
    ref = modes(**args)
    effects = []
    for extent in (12, 24, 48, 96):
        f = cross(**args, extent=extent, thickness_mm=0)
        z = 1 / (c * np.sqrt(f.c_f_m[0].sum() * f.c0_f_m[0].sum()))
        effects.append(abs(z / ref.z_ohm[0] - 1))
    assert all(earlier > later for earlier, later in itertools.pairwise(effects))
    assert effects[-1] < 2e-4


@pytest.mark.parametrize(
    "bad",
    [
        {"kind": "cpw"},
        {"gap_mm": -1.0},
        {"gap_mm": 0.0001},
        {"width_mm": 50.0},
        {"thickness_mm": 0.3},
        {"thickness_mm": 1e-15},
        {"er": 0.9},
        {"er": 31.0},
        {"height_mm": 0.0},
        {"height_mm": float("inf")},
        {"width_mm": float("nan")},
        {"resolution": True},
        {"resolution": 6.5},
        {"resolution": 3},
        {"extent": 1.0},
    ],
)
def test_section_rejects_bad_domain(bad):
    with pytest.raises(ValueError):
        cross(**bad)
