"""Nested probes must be directly transformed and preserve the original samples."""

from copy import deepcopy

import numpy as np
import pytest
from benchmarks import coupling_multiport as multi
from benchmarks import loads_frequency as freq
from benchmarks import loads_terminations as term

KEY = "partial-4"
FOLDER = term.REF / "fdtd"


@pytest.fixture(scope="module")
def original():
    report = term.read(term.REF.parent / (KEY + ".json"))
    return multi._one(FOLDER, KEY, "coarse", report)


def test_nested_dft_is_not_linear_interpolation(original):
    row, full, _, short, _ = original
    f = np.linspace(multi.F[0], multi.F[-1], 281)
    s, cut = freq.matrices(FOLDER, KEY, row, f, 2)
    np.testing.assert_allclose(s[::2], full, rtol=0, atol=1e-11)
    np.testing.assert_allclose(cut[::2], short, rtol=0, atol=1e-11)
    assert abs(s[1::2] - (full[1:] + full[:-1]) / 2).max() > 1e-6
    assert abs(cut - s).max() > 1e-10


@pytest.mark.parametrize("bad", ["key", "hash", "sequence", "factor", "frequency", "count", "middle"])
def test_dft_rejects_different_input(original, bad):
    row = deepcopy(original[0])
    f = multi.F.copy()
    factor = 1
    key = KEY
    if bad == "key":
        key = "partial-4-wide"
    if bad == "hash":
        row["drives"][0]["record_sha256"] = "0" * 64
    if bad == "sequence":
        row["drives"] = row["drives"][::-1]
    if bad == "factor":
        factor = True
    if bad == "frequency":
        f[0] += 1
    if bad == "count":
        f = f[:-1]
    if bad == "middle":
        f[55] += 1
    with pytest.raises(ValueError):
        freq.matrices(FOLDER, key, row, f, factor)


def record(a, b):
    def side(v):
        return {"peaks": {key: {"peak_v_per_v": v, "frequency_hz": 1e9} for key in ("model", "fine")}}

    return {
        "case": {"index": 0},
        "baseline": side(a),
        "candidate": side(b),
        "comparison_sha256": "0" * 64,
        "solver_direction": "lower",
        "solver_reasons": [],
        "reference_window_v_per_v": [b - a - 0.01, b - a + 0.01],
        "reference_direction": "lower" if b < a else "higher",
        "comparison": "opposed" if b > a else "agreed",
        "peak_delta_v_per_v": {"fine": b - a},
    }


def test_flip_is_preserved_and_abstentions_are_separate():
    early = record(0.2, 0.1)
    late = record(0.21, 0.27)
    trial = freq.diagnose(early, late)
    assert trial["nominal_fine_flip"] and trial["original_vs_dense_reference"] == "opposed"
    early["solver_direction"] = None
    refused = freq.diagnose(early, record(0.3, 0.55))
    stats = freq.summarize([trial, refused])
    assert stats["cases"] == stats["nominal_fine_flips"] == 2
    assert stats["original_accepted_fine_flips"] == 1
    assert stats["original_vs_dense_reference"] == {
        "solver_abstained": 1,
        "agreed": 0,
        "opposed": 1,
        "reference_unresolved": 0,
    }
    assert stats["largest_missed_fraction"]["fine"] == pytest.approx(0.45 / 0.55)
    assert stats["largest_missed_fraction_original_accepted"]["fine"] == pytest.approx(0.17 / 0.27)


def test_decreased_or_unpaired_peak():
    with pytest.raises(ValueError):
        freq.diagnose(record(0.2, 0.1), record(0.19, 0.13))
    with pytest.raises(ValueError):
        freq.diagnose(record(0.2, 0.1), dict(record(0.2, 0.13), case={}))


@pytest.mark.parametrize("k", [0, 1, 7, 8, 9, 299, 300, 303, 1112, 1119, 1120])
def test_peak_windows_reference_actual_samples(k):
    f = np.linspace(250e6, 2e9, 1121)
    h = (1j - 1) * np.arange(1121) / 2000
    h[k] = 2j
    view = freq.peak_window(f, h)
    first = view["start_index"]
    assert first % 8 == 0
    assert first + view["peak_index"] == k
    assert view["start_hz"] == f[first] and view["step_hz"] == 1562500
    assert len(view["magnitude_v_per_v"]) == 33
    np.testing.assert_array_equal(view["magnitude_v_per_v"], abs(h[first : first + 33]))


@pytest.mark.parametrize(
    "f,h",
    [
        (np.arange(32), np.ones(32)),
        (np.arange(34), np.ones(34)),
        (np.arange(33), np.ones(32)),
        (np.arange(33) ** 2, np.ones(33)),
        (np.arange(33), np.full(33, np.nan)),
    ],
)
def test_no_stretched_or_invalid_peak_window(f, h):
    with pytest.raises(ValueError):
        freq.peak_window(f, h)
