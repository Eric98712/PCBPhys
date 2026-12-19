"""A reference independent of the 2-D assembly for signed pickup and near cancellation."""

from math import pi

import numpy as np
import pytest
from benchmarks import analog


def _quadrature(n):
    """Direct cosh kernel and Gauss integration, restricted to low modes to avoid overflow."""
    nodes, weights = np.polynomial.legendre.leggauss(24)
    weights /= 2.0
    k = np.arange(1, n + 1) * pi / analog.WIDTH

    def sample(a, b):
        return (a + b) / 2 + nodes[:, None] * (b - a) / 2

    def kernel(x, y):
        return np.cosh(k * (analog.LENGTH - x)) * np.cos(k * y) / np.sinh(k * analog.LENGTH)

    def tap(name):
        t = analog.TAPS[name]
        if len(t) == 2:
            return kernel(*t)
        x0, y0, x1, y1 = t
        values = kernel(sample(x0, x1)[:, None], sample(y0, y1)[None, :])
        return np.einsum("i,j,ijn->n", weights, weights, values)

    def contact(name):
        return weights @ np.cos(k * sample(*analog.CONTACTS[name]))

    forcing = np.array([contact(p + "+") - contact(p + "-") for p in analog.PORTS])
    observation = np.array([tap(a) - tap(b) for a, b in analog.SENSE.values()])
    coeff = (2 * analog.SHEET_OHM / (analog.WIDTH * k)) * forcing
    return (forcing / np.tanh(k * analog.LENGTH)) @ coeff.T, observation @ coeff.T


def test_analytic_averages_match_quadrature():
    expected_z, expected_h = _quadrature(24)
    z, h = analog.reference(24)
    np.testing.assert_allclose(z, expected_z, atol=1e-18, rtol=1e-13)
    np.testing.assert_allclose(h, expected_h, atol=1e-18, rtol=1e-13)


@pytest.mark.parametrize("n", [0, -1, 1.5, True])
def test_reject_invalid_mode_counts(n):
    with pytest.raises(ValueError):
        analog.reference(n)


def test_series_tail_and_signed_polarity():
    z, h = analog.reference()
    z_finer, _ = analog.reference(2 * analog.MODES)
    _, h_128 = analog.reference(128)
    tail = analog.series_tail()
    assert np.max(np.abs(z_finer - z)) * 1e6 < tail["max_z_tail_uohm_at_65536"] < 3e-6
    assert np.max(np.abs(h_128 - h)) * 1e6 < tail["max_h_tail_uohm_at_128"] + 2e-12
    np.testing.assert_allclose(z, z.T, atol=1e-18, rtol=1e-14)
    assert np.linalg.eigvalsh(z).min() > 0
    near, far, _, pads, reverse = h
    assert near[1] < 0 < far[1]
    assert near[0] > far[0] > 0
    np.testing.assert_array_equal(reverse, -near)
    np.testing.assert_allclose(pads * 1e6, [444.378805664, 468.729419735], atol=1e-8, rtol=0)


def test_drives_target_signed_near_cancellation():
    _, h = analog.reference()
    cases = analog.drives(h)
    assert len(cases) == 9
    response = {key: h @ current for key, current in cases.items()}
    np.testing.assert_array_equal(response["A_only"], -response["A_reversed"])
    np.testing.assert_allclose(response["mixed"], response["A_only"] + 0.35 * response["B_only"])
    for name, nv in (
        ("null", 0),
        ("plus_5nV", 5),
        ("minus_5nV", -5),
        ("plus_20nV", 20),
        ("minus_20nV", -20),
    ):
        assert response[name][list(analog.SENSE).index("pads")] * 1e9 == pytest.approx(nv, abs=1e-9)


def test_mesh_refinement_and_absolute_error_of_cancellation():
    z, h = analog.reference()
    cases = analog.drives(h)
    coarse = analog.assess(0.8, 2, z, h, cases)
    fine = analog.assess(0.8, 5, z, h, cases)
    assert coarse["status"] == "abstain"
    assert fine["max_z_error_uohm"] < 1.1 < coarse["max_z_error_uohm"]
    assert fine["max_h_error_uohm"] < 0.06 < coarse["max_h_error_uohm"]
    assert fine["h_uohm"][0][1] < 0 < fine["h_uohm"][1][1]
    np.testing.assert_allclose(fine["h_uohm"][0], -np.array(fine["h_uohm"][-1]))
    for label in ("null", "plus_5nV", "minus_5nV", "plus_20nV", "minus_20nV"):
        reading = fine["cases"][label]
        assert not reading["pads_sign_resolved"]
        assert reading["pads_within_absolute_floor"]
        assert abs(reading["pads_error_nv"]) < 30
        assert abs(reading["pads_error_nv"]) < abs(coarse["cases"][label]["pads_error_nv"])
