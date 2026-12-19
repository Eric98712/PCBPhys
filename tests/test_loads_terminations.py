"""Tests of the simultaneous-voltage reference, with no invented full-wave records."""

from copy import deepcopy

import numpy as np
import pytest
from benchmarks import loads_terminations as t

from pcbphys.contract import digest


def cases():
    return list(t.conditions(t.read(t.PLAN)))


def test_fixed_factorial():
    p = cases()
    assert t.sha(t.PLAN) == t.PLAN_HASH
    assert len({digest(c) for c in p}) == len(p) == 36
    assert {c["source_ohm"] for c in p} == {15, 50}
    assert all(c["unknown"]["min_pf"] == c["unknown"]["max_pf"] for c in p)
    assert {c["unknown"]["min_pf"] for c in p} == {0.5, 2, 5}
    assert {c["other_victim"]["r_ohm"] for c in p} == {50, 300, 10000}
    assert {(c["far1"]["r_ohm"], c["far1"]["c_pf"]) for c in p} == {(50, 0), (1e6, 2)}


@pytest.mark.parametrize("source", [15, 50, 2000])
@pytest.mark.parametrize("z", [25.0, 50.0, 95.0])
def test_wire_to_receiver_with_shunts(source, z):
    # Direct short between port 1 and port 4: a singular I+S is legitimate.
    f = np.array([0, 1e6, 1e9, 2e9])
    s = np.zeros((len(f), 4, 4))
    s[:, 3, 0] = s[:, 0, 3] = 1
    case = dict(cases()[0], source_ohm=source)
    h, q = t.nodal(f, s, case, z)
    expected = 1 / (1 + source * (1e-6 + 2j * np.pi * f * 0.5e-12))
    np.testing.assert_allclose(h, expected, rtol=1e-12, atol=1e-13)
    assert q["max_residual_v_per_v"] < 1e-12


@pytest.mark.parametrize("index", [0, 5, 10, 16, 19, 21, 30, 35])
def test_arbitrary_lossy_and_nonreciprocal_against_wave_termination(index):
    case = cases()[index]
    rng = np.random.default_rng(6521 + index)
    f = np.linspace(1e6, 2e9, 11)
    s = (rng.normal(size=(len(f), 4, 4)) + 1j * rng.normal(size=(len(f), 4, 4))) * 0.075
    h, _ = t.nodal(f, s, case)
    r = case["source_ohm"]
    wanted = []
    for hz, sm in zip(f, s, strict=True):

        def shunt(v, hz=hz):
            y = 50 * (1 / v["r_ohm"] + 2j * np.pi * hz * 1e-12 * v["c_pf"])
            return (1 - y) / (1 + y)

        fix = dict(case["unknown"], c_pf=case["unknown"]["min_pf"])
        g = np.diag([(r - 50) / (r + 50), shunt(case["other_victim"]), shunt(case["far1"]), shunt(fix)])
        a = np.linalg.solve(np.eye(4) - g @ sm, [50 / (r + 50), 0, 0, 0])
        wanted.append((a + sm @ a)[3])
    np.testing.assert_allclose(h, wanted, rtol=1e-12, atol=1e-14)


@pytest.mark.parametrize(
    "failure", ["reversed", "frequency", "missing", "shape", "nan", "load", "receiver", "pole"]
)
def test_nodal_refusal(failure):
    c = deepcopy(cases()[0])
    f = np.array([1.0, 2.0, 3.0])
    s = np.zeros((len(f), 4, 4))
    if failure == "reversed":
        f = f[::-1]
    if failure == "frequency":
        f[0] = np.nan
    if failure == "missing":
        f = f[:0]
    if failure == "shape":
        s = s[:, :, :3]
    if failure == "nan":
        s[0, 1, 3] = np.nan
    if failure == "load":
        c["unknown"]["min_pf"] = 0.25
    if failure == "receiver":
        c["receiver"] = "near2"
    if failure == "pole":
        r = c["source_ohm"]
        s[:, 0, 0] = (r + 50) / (r - 50)
    with pytest.raises((ValueError, ArithmeticError)):
        t.nodal(f, s, c)


@pytest.mark.parametrize(
    "fast,lo,hi,kind",
    [
        (None, -1, 0, "solver_abstained"),
        (None, 1, 2, "solver_abstained"),
        ("lower", -1, 0, "reference_unresolved"),
        ("higher", 0, 1, "reference_unresolved"),
        ("higher", -1, 1, "reference_unresolved"),
        ("higher", -2, -1, "opposed"),
        ("lower", 1, 1, "opposed"),
        ("lower", -5, -2, "agreed"),
        ("higher", 2, 4, "agreed"),
    ],
)
def test_four_outcomes(fast, lo, hi, kind):
    assert t.decision(fast, lo, hi) == kind


def test_direction_guard():
    for lo, hi in [(1, 0), (0, np.inf), (np.nan, 1)]:
        with pytest.raises(ValueError):
            t.sign(lo, hi)
    with pytest.raises(ValueError):
        t.decision("abstain", 0, 1)
    with pytest.raises(ValueError):
        t.summary([])


def test_curve_changes_cannot_be_hidden_by_identical_peaks():
    f = np.array([1e9, 2e9])
    s = np.zeros((2, 4, 4), complex)
    s[:, 3, 0] = [0.1, 0.04]
    m = {"model": s, "coarse": s, "medium": 1j * s, "fine": s, "cut": -s}
    x = t._one(f, m, cases()[0], 1e-12)
    peak = x["peaks"]["fine"]["peak_v_per_v"]
    assert peak > 0
    for item in x["peaks"].values():
        assert item["peak_v_per_v"] == pytest.approx(peak)
    assert x["observed_allowance_v_per_v"] == pytest.approx((np.sqrt(2) + 2) * peak + 1e-12)
