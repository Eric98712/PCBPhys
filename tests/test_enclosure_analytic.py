"""Continuum checks for variational power, signed transfer and Kelvin enclosures."""

import numpy as np
import pytest
from benchmarks import analog
from benchmarks import pad_reference as pads

from pcbphys.evaluate import solve


def _psd(matrix):
    np.testing.assert_allclose(matrix, matrix.T, rtol=0, atol=2e-14)
    assert np.linalg.eigvalsh(matrix)[0] >= -2e-14


def _contains(interval, value, radius=0.0):
    """Cover the reference's own truncation uncertainty as well as its central value."""
    lo, hi = interval
    assert np.isfinite([lo, hi]).all() and lo <= hi
    assert lo <= value - radius + 2e-14 and hi >= value + radius - 2e-14, (interval, value, radius)


def _enclosure(job, columns):
    from pcbphys.enclosure import enclose

    result = enclose(solve(job))
    assert result["available"], result.get("reason")
    assert [(col["kind"], col["id"]) for col in result["columns"]] == columns
    lo, hi = (np.asarray(result[key]) for key in ("lower_ohm", "upper_ohm"))
    assert lo.shape == hi.shape == (len(columns), len(columns))
    _psd(lo)
    _psd(hi - lo)
    assert set(result["cases"]) == {case["id"] for case in job["cases"]}
    return result["cases"], lo, hi


def test_pad_reference_against_exact_transverse_strips():
    """For full-width strips, sheet current is the piecewise-linear integral of the load."""
    width = pads.WIDTH
    rects = {
        "a": (0.0, 0.0, 1.15, width),
        "b": (4.35, 0.0, pads.LENGTH, width),
        "p": (0.08, 0.0, 0.68, width),
        "q": (4.50, 0.0, 5.19, width),
    }
    pairs = {"drive": ("a", "b"), "pickup": ("q", "p")}
    knots = np.unique([[r[0], r[2]] for r in rects.values()])

    def integral(name):
        x0, _, x1, _ = rects[name]
        return np.clip((knots - x0) / (x1 - x0), 0, 1)

    flux = np.array([integral(a) - integral(b) for a, b in pairs.values()])
    a, b = flux[:, :-1], flux[:, 1:]
    # Integrate each product exactly on the intervals where both currents are linear.
    dx = np.diff(knots)
    exact = pads.SHEET_OHM / (6 * width) * (((2 * a + b) * dx) @ a.T + ((a + 2 * b) * dx) @ b.T)
    assert exact[0, 1] < 0
    lo, hi = pads.reference(128, pads=rects, pairs=pairs)
    _psd(exact - lo)
    _psd(hi - exact)
    assert np.linalg.norm(hi - lo, ord=2) < 1e-8


def test_pad_reference_truncation_is_nested_in_every_direction():
    lo, hi = pads.reference(64)
    fine_lo, fine_hi = pads.reference()
    _psd(fine_lo - lo)
    _psd(fine_hi - fine_lo)
    _psd(hi - fine_hi)
    assert np.linalg.norm(fine_hi - fine_lo, ord=2) < 1.3e-10
    assert fine_lo[2, 0] > 0 > fine_lo[3, 0]


def test_edge_drives_include_analytic_null_and_exclude_point_measurements():
    z, h = analog.reference()
    amps = analog.drives(h)
    columns = [("port", "A"), ("port", "B"), ("observation", "pads")]
    cases, lo, hi = _enclosure(analog.task(0.8, 2, amps), columns)
    tail = analog.series_tail()["max_z_tail_uohm_at_65536"] * 1e-6
    # The omitted Z series is PSD, with largest eigenvalue <= 2 * max entry.
    _psd(z - lo[:2, :2])
    _psd(hi[:2, :2] - z - 2 * tail * np.eye(2))
    for name, current in amps.items():
        item = cases[name]
        _contains(item["power_interval_w"], current @ z @ current, tail * np.sum(np.abs(current)) ** 2)
        intervals = item["observation_interval_v"]
        for key in ("near", "far", "middle", "reversed"):
            assert intervals[key] is None
        _contains(intervals["pads"], h[list(analog.SENSE).index("pads")] @ current)
    _contains(cases["null"]["observation_interval_v"]["pads"], 0.0)
    forward = cases["A_only"]["observation_interval_v"]["pads"]
    reverse = cases["A_reversed"]["observation_interval_v"]["pads"]
    assert forward[0] > 0 > reverse[1]
    np.testing.assert_allclose(reverse, -np.array(forward[::-1]), atol=2e-14, rtol=1e-10)


def test_off_centre_area_sources_bracket_the_whole_gram_and_shrink():
    columns = [("port", key) for key in pads.PORTS] + [("observation", key) for key in pads.SENSE]
    ref_lo, ref_hi = pads.reference()
    mid = (ref_lo + ref_hi) * 0.5
    half = (ref_hi - ref_lo) * 0.5
    widths = []
    for levels in (2, 3):
        cases, lo, hi = _enclosure(pads.task(levels=levels), columns)
        # Loewner comparisons include *all* drive/probe superpositions, even
        # linear combinations that almost cancel. Elementwise ordering does not.
        _psd(ref_lo - lo)
        _psd(hi - ref_hi)
        row = [np.trace(hi - lo)]
        for name, current in pads.CASES.items():
            vector = np.array([*current, 0.0, 0.0])
            item = cases[name]
            power = item["power_interval_w"]
            _contains(power, vector @ mid @ vector, vector @ half @ vector)
            row.append(power[1] - power[0])
            for i, key in enumerate(pads.SENSE, start=2):
                # Cauchy-Schwarz for the symmetric ±half uncertainty set.
                radius = np.sqrt(half[i, i] * (vector @ half @ vector))
                voltage = item["observation_interval_v"][key]
                _contains(voltage, mid[i] @ vector, radius)
                row.append(voltage[1] - voltage[0])
        widths.append(row)
    assert np.all(np.array(widths[1]) < np.array(widths[0]))


def _parallel_shunt():
    """A wire across a resistor. The known branch current differs from the drive."""
    base = {"layer": "Cu", "net": "N"}
    length, width = 4.0, 1.5

    def box(x0, y0, x1, y1):
        return {**base, "outline_mm": [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]}

    ab = {"positive": "A", "negative": "B"}
    return {
        "format": "pcbphys.dc/1",
        "name": "Parallel shunt with asymmetric Kelvin taps",
        "layers": [{"id": "Cu", "z_mm": 0, "thickness_um": pads.THICKNESS_UM}],
        "material": {"rho20_ohm_m": pads.RHO},
        "copper": [box(0, 0, length, width)],
        "contacts": [
            {**base, "id": "A", "edge_mm": [[0, 0], [0, width]]},
            {**base, "id": "B", "edge_mm": [[length, 0], [length, width]]},
        ],
        "ports": [{"id": "drive", **ab}],
        "resistors": [{"id": "shunt", **ab, "resistance_ohm": 0.001}],
        "probes": [
            {"id": "P", **box(0.15, 0.16, 0.65, 1.25)},
            {"id": "Q", **box(2.97, 0.68, 3.83, 1.36)},
        ],
        "observations": [
            {
                "id": "pads",
                "positive": "P",
                "negative": "Q",
                "kelvin": {"resistor": "shunt", "reference_ohm": 0.0009},
            },
            {"id": "terminals", **ab, "kelvin": {"resistor": "shunt"}},
        ],
        "cases": [
            {"id": "forward", "currents_a": {"drive": 2.0}},
            {"id": "reverse", "currents_a": {"drive": -1.5}},
        ],
        "settings": {"max_edge_mm": 0.4, "levels": 2},
    }


def _shunt_expected(amps):
    r_copper = pads.SHEET_OHM * 4.0 / 1.5
    v = amps / (1 / r_copper + 1 / 0.001)
    # The voltage field is affine. Area averages are values at the two centroids.
    readout = v * (3.4 - 0.4) / 4.0
    return v, readout, readout - 0.0009 * (v / 0.001)


def test_kelvin_reference_matches_parallel_circuit_solution():
    solution = solve(_parallel_shunt())
    for item in solution.report["cases"]:
        v, reading, error = _shunt_expected(item["currents_a"]["drive"])
        assert item["port_v"]["drive"] == pytest.approx(v, abs=2e-14)
        assert item["observation_v"]["pads"] == pytest.approx(reading, abs=2e-14)
        assert item["kelvin"]["pads"]["error_v"] == pytest.approx(error, abs=2e-14)
        assert item["kelvin"]["terminals"]["error_v"] == pytest.approx(0.0, abs=2e-14)


def test_parallel_shunt_bounds_cover_terminal_zero_and_signed_pad_errors():
    columns = [("port", "drive")]
    columns += [(kind, key) for kind in ("observation", "kelvin_error") for key in ("pads", "terminals")]
    job = _parallel_shunt()
    cases, _, _ = _enclosure(job, columns)
    for case in job["cases"]:
        item = cases[case["id"]]
        amps = case["currents_a"]["drive"]
        v, reading, error = _shunt_expected(amps)
        _contains(item["power_interval_w"], amps * v)
        _contains(item["observation_interval_v"]["terminals"], v)
        _contains(item["observation_interval_v"]["pads"], reading)
        _contains(item["kelvin_error_interval_v"]["terminals"], 0.0)
        _contains(item["kelvin_error_interval_v"]["pads"], error)
