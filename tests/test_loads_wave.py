"""Numerical sensitivity of a shared-receiver comparison with independent launches."""

import numpy as np
import pytest
from benchmarks import loads_wave as wave

from pcbphys.loads.network import Reduced

F = np.linspace(0.25e9, 2e9, 29)
C = np.linspace(0.5, 5, 19)


def group(transfer, sensitivity=1e-3):
    records = []
    for mesh, scale in zip(("coarse", "medium", "fine"), (2, 1, 0), strict=True):

        def values(change):
            s = np.zeros((len(F), 4, 4, 2))
            s[:, 3, 0, 0] = transfer + change
            s[:, 3, 3, 1] = 0.2 - change
            return s.tolist()

        records.append(
            {
                "mesh": mesh,
                "s_ri": values(scale * sensitivity),
                "s_cut_ri": values((scale - 0.1) * sensitivity),
            }
        )
    return records


def test_external_phase_randomization_and_previous_mesh_are_enclosed():
    rng = np.random.default_rng(36824)

    def z(radius):
        return radius * np.exp(2j * np.pi * rng.random(len(F)))

    a, b = z(0.65), z(0.05)
    ra = np.array([a, a + z(0.01), a + z(0.02)])
    rb = np.array([b, b + z(0.001), b + z(0.002)])
    net = Reduced(F, 50, ra, rb, {})
    lo, hi = wave.bounds(net, C)
    for _ in range(250):
        alpha = a + z(0.03)
        beta = b + z(0.003)
        y = 50 * (1e-6 + 2j * np.pi * F[None, :] * C[:, None] * 1e-12)
        v = 2 * beta / ((1 - alpha) + (1 + alpha) * y)
        peak = abs(v).max(axis=1)
        assert np.all((lo <= peak) & (peak <= hi))


@pytest.mark.parametrize(
    "second,direction,rc",
    [
        (0.04, "never_higher", "resolved_lower"),
        (0.15, "never_lower", "resolved_higher"),
        (0.1, None, "unresolved"),
    ],
)
def test_clear_reversed_and_indistinguishable_cases(second, direction, rc):
    cases = {"a": group(0.1), "b": group(second)}
    out = wave.compare(F, C, cases, ("a", "b"))
    for name in ("medium", "fine"):
        p = out[name]["passive"]
        if direction:
            assert p["metrics"]["direction"] == direction
        else:
            assert p["reasons"] == ["passive_dominance_unresolved"] and p["metrics"] is None
        assert out[name]["rc"][rc] == len(C)
        report = out[name]["continuous_rc"]
        assert report[rc] == len(C) - 1
        expected = {"never_higher": "lower", "never_lower": "higher", None: None}
        assert report["direction"] == expected[direction]


def test_sensitivity_can_overturn_favorable_nominal_multiplier():
    cases = {"a": group(0.1), "b": group(0.095, 0.01)}
    row = wave.compare(F, C, cases, ("a", "b"))["fine"]
    ratio = row["passive"]["diagnostics"]["candidate_over_baseline"]
    assert ratio["nominal_factor"] < 1 < ratio["upper_factor"]
    assert row["passive"]["metrics"] is None
    assert row["rc"]["unresolved"] == len(C)


@pytest.mark.parametrize("bad", ["grid", "caps", "missing", "array", "order", "pole"])
def test_require_actual_aligned_recordings(bad):
    a, b = group(0.1), group(0.07)
    f, c = F, C
    if bad == "grid":
        f = f[::-1]
    if bad == "caps":
        c = c[::-1]
    if bad == "missing":
        a.pop()
    if bad == "array":
        b[-1]["s_cut_ri"][0][1][1][0] = np.nan
    if bad == "order":
        b.reverse()
    if bad == "pole":
        a[0]["s_ri"][0][3][3] = [1, 0]
    with pytest.raises((ValueError, ArithmeticError)):
        wave.compare(f, c, {"a": a, "b": b}, ("a", "b"))


def test_interval_includes_a_strong_peak_between_endpoint_samples():
    f = np.array([0.5e9, 1e9])
    q = 0.08 - 2j * np.pi * f[1] * 2e-12 * 50
    a = np.array([[0, (1 - q) / (1 + q)]] * 3)
    b = np.array([[0, 0.01]] * 3)
    net = Reduced(f, 50, a, b, {})

    def peak(cap):
        y = 50 * (1e-6 + 2j * np.pi * f * cap * 1e-12)
        return float(np.max(abs(2 * b[0] / (1 - a[0] + (1 + a[0]) * y))))

    lo, hi = wave.interval_peaks(net, [0.5, 5])
    assert len(hi) == 1 and lo[0] <= min(peak(0.5), peak(5))
    assert hi[0] >= peak(2) > 5 * max(peak(0.5), peak(5))
    assert hi[0] == pytest.approx(peak(2), abs=1e-9)
    lo2, hi2 = wave.interval_peaks(net, [2])
    assert lo2[0] <= peak(2) <= hi2[0]


def test_all_interior_capacitors_in_both_complex_parameter_disks_are_enclosed():
    rng = np.random.default_rng(536)

    def unit():
        return np.exp(2j * np.pi * rng.random(len(F)))

    a, b = 0.70 * unit(), 0.03 * unit()
    net = Reduced(
        F,
        50,
        np.asarray([a, a + 0.03 * unit(), a + 0.02 * unit()]),
        np.asarray([b, b + 0.002 * unit(), b + 0.004 * unit()]),
        {},
    )
    low, high = wave.interval_peaks(net, C)
    for _ in range(150):
        cap = rng.uniform(C[:-1], C[1:])
        y = 50 * (1e-6 + 2j * np.pi * F[None, :] * cap[:, None] * 1e-12)
        alpha, beta = a + 0.05 * unit(), b + 0.006 * unit()
        peak = abs(2 * beta / (1 - alpha + (1 + alpha) * y)).max(axis=1)
        assert np.all((low <= peak) & (peak <= high))


@pytest.mark.parametrize("bad", [[], [3, 2], [1, 1], [np.inf], [np.nan], [-1]])
def test_invalid_ranges_do_not_count_as_closed_intervals(bad):
    net = wave.reduced(F, *group(0.1)[-2:])
    with pytest.raises(ValueError):
        wave.interval_peaks(net, bad)
