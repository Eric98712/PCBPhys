"""Native field equivalence, cross references, ABI failure and cache isolation."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from benchmarks.coupling_reference import CASES
from scipy.constants import c, epsilon_0
from scipy.special import ellipk

from pcbphys.core import NativeCore, current
from pcbphys.coupling import coating
from pcbphys.coupling import field as pair_field
from pcbphys.coupling.coating import _coated
from pcbphys.coupling.field import _asymmetric
from pcbphys.coupling.schema import Coating, Pair, Separate
from pcbphys.si import section
from pcbphys.si.analysis import _cached
from pcbphys.si.field_native import FieldKernel, _address, _Lapack, _plies, _Result, _Spec
from pcbphys.si.schema import Stackup

BASE = {
    "kind": "microstrip",
    "width_mm": 0.4,
    "height_mm": 0.2,
    "er": 4.2,
    "thickness_mm": 0.035,
    "gap_mm": 0.27,
}
PLIES = ((0.2, 4.2),)
LOWER = ((0.08, 4.2), (0.12, 3.8))
UPPER = ((0.07, 3.6), (0.18, 4.4))
STACKS = (
    {},
    {"lower_plies": LOWER},
    {"kind": "stripline"},
    {"kind": "stripline", "upper_plies": UPPER, "lower_plies": LOWER, "side_er": 4.0},
)


def equivalent(actual, expected, *, tolerance=1e-8):
    # Scale a weak off-diagonal by geometric-mean self energy.
    assert actual.shape == expected.shape
    assert np.array_equal(actual, actual.T)
    assert np.linalg.eigvalsh(actual)[0] > 0
    scale = np.sqrt(np.outer(expected.diagonal(), expected.diagonal()))
    assert np.max(abs(actual - expected) / scale) < tolerance


@pytest.mark.parametrize("stack", STACKS)
@pytest.mark.parametrize("gap", [None, 0.04, 0.3])
@pytest.mark.parametrize("t", [0.0, 0.035])
def test_mirror(native_core, stack, gap, t):
    spec = {**BASE, **stack, "thickness_mm": t, "gap_mm": gap}
    ref = section.extract(**spec)
    with native_core.activate():
        new = section.extract(**spec)
    for key in ("c0_f_m", "c_f_m", "csub_f_m"):
        matrix = getattr(new, key)
        assert not matrix.flags.writeable
        equivalent(matrix, getattr(ref, key))
    for key, value in new.diagnostics.items():
        if key.endswith("_rel"):
            assert 0 <= value < 1e-8
        else:
            assert value == ref.diagnostics[key]


@pytest.mark.parametrize("width", [0.05, 0.2, 0.5, 1.0])
def test_independent_zero_thickness_stripline(native_core, width):
    spec = {**BASE, "kind": "stripline", "thickness_mm": 0, "gap_mm": None, "width_mm": width}
    r = native_core.field.extract(**spec)
    k = np.tanh(np.pi * width / (4 * spec["height_mm"]))
    z = 1 / (c * np.sqrt(r.c0_f_m[0, 0] * r.c_f_m[0, 0]))
    expected = ellipk(1 - k * k) / ellipk(k * k) / (4 * epsilon_0 * c * np.sqrt(spec["er"]))
    assert z == pytest.approx(expected, rel=1e-4)


@pytest.mark.parametrize("case", CASES)
def test_unequal_and_equal_full_domains(native_core, case):
    args = (*CASES[case], 12, 96.0)
    ref_air, ref_c, _ = _asymmetric(*args)
    air, cap, residual = native_core.field.asymmetric(*args)
    equivalent(air, ref_air)
    equivalent(cap, ref_c)
    assert residual < 1e-8
    assert not air.flags.writeable and not cap.flags.writeable
    if case == "mirror":
        half = native_core.field.extract(**{**BASE, "gap_mm": args[2], "extent": 96.0})
        equivalent(air, half.c0_f_m)
        equivalent(cap, half.c_f_m)


@pytest.mark.parametrize(
    "widths,gap,d",
    [
        ((0.2,), None, 0.015),
        ((0.24, 0.4), 0.027, 0.015),
        ((0.24, 0.4), 0.03, 0.015),
        ((0.24, 0.4), 0.27, 0.035),
        ((0.24, 0.4), 0.27, 0.055),
        ((0.4, 0.4), 0.27, 0.015),
    ],
)
def test_q2_coating(native_core, widths, gap, d):
    args = widths, gap, 0.035, d, 3.4, LOWER, 8, 48
    ref, _ = _coated(*args)
    cap, err = native_core.field.coated(*args)
    equivalent(cap, ref)
    assert 0 <= err < 1e-7
    assert not cap.flags.writeable


def test_sliver_does_not_leak_a_score(native_core):
    with pytest.raises(ArithmeticError):
        native_core.field.coated((0.24, 0.4), 0.27, 0.035, 0.03500001, 3.4, PLIES, 12, 96)


def test_maxwell_inverse_and_rejection(native_core):
    kernel = native_core.field
    a = np.array([[12.0, -1.0], [-1.0, 20.0]]) * 1e-12
    reversed_ports = a[::-1, ::-1]
    ind = kernel.inductance(reversed_ports, reversed_ports * 2)
    np.testing.assert_allclose(ind @ reversed_ports * c**2, np.eye(2), atol=1e-14)
    # The low-level helper can also overwrite a caller-owned vacuum matrix.
    work = reversed_ports.copy()
    assert kernel._inverse(work.ctypes.data, a.ctypes.data, work.ctypes.data) == 0
    np.testing.assert_array_equal(work, ind)
    for bad in (
        np.ones((2, 2)),
        -a,
        np.abs(a),
        a * np.nan,
        np.array([[1.0, -0.2], [-0.3, 1.0]]),
    ):
        with pytest.raises(ArithmeticError):
            kernel.inductance(bad, a)
        with pytest.raises(ArithmeticError):
            kernel.inductance(a, bad)
    for bad in (np.eye(3), a.astype(complex)):
        with pytest.raises(ValueError):
            kernel.inductance(a, bad)


def test_coupling_runs_native_geometries(monkeypatch, native_core):
    stack = Stackup(kind="microstrip", height_mm=0.2, thickness_mm=0.035, er=4.2)
    coat = Coating(model="rectangular_conformal", thickness_mm=0.015, er=3.4, source="assumption")
    pieces = [
        Pair(kind="pair", widths_mm=[0.4, 0.24], gap_mm=0.27, length_mm=12),
        Pair(kind="pair", widths_mm=[0.24, 0.4], gap_mm=0.27, length_mm=12),
        Separate(kind="separate", widths_mm=[0.4, 0.24], lengths_mm=[0, 12]),
        Separate(kind="separate", widths_mm=[0.4, 0.24], lengths_mm=[3, 12]),
    ]
    refs = [pair_field.field(stack, p, 8, 48, coat) for p in pieces]

    def forbidden(*args, **kwargs):
        raise AssertionError("Native field dispatch reached the Python numerical solver")

    monkeypatch.setattr(section, "_modes", forbidden)
    monkeypatch.setattr(pair_field, "_mesh", forbidden)
    monkeypatch.setattr(coating, "_interior", forbidden)
    core = NativeCore(native_core.path)
    with core.activate():
        measured = [pair_field.field(stack, p, 8, 48, coat) for p in pieces]
        assert _asymmetric.cache_info() == core.field.cache_info()["asymmetric"]
        assert _coated.cache_info() == core.field.cache_info()["coated"]
    for a, b in zip(measured, refs, strict=True):
        equivalent(a.vacuum, b.vacuum)
        equivalent(a.cap, b.cap)
        equivalent(a.ind, b.ind)
    info = core.field.cache_info()
    assert info["asymmetric"].hits == 1 and info["asymmetric"].misses == 1
    assert info["coated"].hits == 2 and info["coated"].misses == 3


def test_separate_backend_caches(native_core):
    core = NativeCore(native_core.path)
    args = ("microstrip", 0.4, 0.25, 0.2, 0.035, 4.2, 8, 48.0)
    ref = _cached(*args)
    with core.activate():
        fresh = _cached(*args)
        assert fresh is not ref
        equivalent(fresh.c_f_m, ref.c_f_m)
        assert _cached(*args) is fresh
        assert _cached.cache_info().hits == 1
    assert _cached(*args) is ref
    assert current() is None


def test_nearly_exact_grading_knee_has_no_sliver():
    # One ULP above w=2h used to add a tiny element and change C by >20%.
    a = section.extract(**BASE)
    b = section.extract(**{**BASE, "width_mm": np.nextafter(0.4, 1.0)})
    assert b.diagnostics["half_section_x_nodes"] == a.diagnostics["half_section_x_nodes"]
    equivalent(b.c_f_m, a.c_f_m)
    assert b.c_f_m[0, 0] * 1e12 == pytest.approx(124.396912, abs=1e-5)


def test_exact_keys_and_vacuum_reuse(native_core):
    f = FieldKernel(native_core)
    original = f.extract(**BASE)
    s0 = f.cache_info()["modal"]
    assert s0.currsize > 0 and s0.bytes <= s0.max_bytes
    change = {**BASE, "er": 4.8}
    altered = f.extract(**change)
    s1 = f.cache_info()["modal"]
    assert s1.misses == s0.misses
    assert s1.vacuum_hits - s0.vacuum_hits == 2
    assert s1.mode_hits > s0.mode_hits and s1.face_hits > s0.face_hits
    np.testing.assert_array_equal(altered.c0_f_m, original.c0_f_m)
    assert altered.c_f_m[0, 0] > original.c_f_m[0, 0]
    assert s1.hits == s1.vacuum_hits + s1.mode_hits + s1.face_hits
    near = f.extract(**{**BASE, "width_mm": np.nextafter(0.4, 1.0)})
    equivalent(near.c_f_m, original.c_f_m)
    assert f.cache_info()["modal"].misses > s1.misses
    for case in (
        {"width_mm": np.nextafter(0.4, 1.0)},
        {"thickness_mm": 0.03},
        {"gap_mm": 0.25},
        {"height_mm": 0.18},
        {"kind": "stripline"},
        {"kind": "stripline", "side_er": 4.3},
        {"resolution": 8},
        {"extent": 20},
        {"lower_plies": LOWER},
    ):
        spec = {**BASE, **case}
        result = f.extract(**spec)
        equivalent(result.c_f_m, section.extract(**spec).c_f_m)
    f.clear_cache()
    cleared = f.cache_info()["modal"]
    assert not any((cleared.hits, cleared.misses, cleared.currsize, cleared.bytes))
    cold = f.extract(**change)
    np.testing.assert_array_equal(altered.c_f_m, cold.c_f_m)
    assert cold.diagnostics == altered.diagnostics


def test_lru_budget_and_host_isolation(native_core):
    first = FieldKernel(native_core, cache_bytes=4096)
    second = FieldKernel(native_core, cache_bytes=256)
    for i in range(4):
        spec = {**BASE, "width_mm": 0.35 + i * 0.01, "resolution": 6}
        a, b = first.extract(**spec), second.extract(**spec)
        equivalent(a.c_f_m, b.c_f_m)
    before = first.cache_info()["modal"]
    assert before.evictions > 0 and before.bytes <= 4096
    assert second.cache_info()["modal"].bytes <= 256
    second.clear_cache()
    assert first.cache_info()["modal"] == before
    for budget in (0, -1, True, 257 << 20):
        with pytest.raises(ValueError):
            FieldKernel(native_core, cache_bytes=budget)


def test_concurrent_field_requests_and_clear(native_core):
    f = FieldKernel(native_core)
    specs = [{**BASE, "resolution": 8, "er": 3.2 + i / 10} for i in range(5)]
    refs = [section.extract(**s) for s in specs]

    def solve(index):
        if index % 7 == 0:
            f.clear_cache()
        i = index % len(specs)
        result = f.extract(**specs[i])
        equivalent(result.c_f_m, refs[i].c_f_m)
        equivalent(result.c0_f_m, refs[i].c0_f_m)

    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(solve, range(28)))
    stats = f.cache_info()["modal"]
    assert stats.bytes <= stats.max_bytes and stats.currsize <= stats.maxsize


def make_spec():
    return _Spec(
        kind=1,
        resolution=8,
        lower_count=1,
        lower=_plies(PLIES),
        width_a_mm=0.4,
        height_mm=0.2,
        copper_mm=0.035,
        wall_er=1,
        extent_h=48,
        epsilon_0=epsilon_0,
    )


@pytest.mark.parametrize(
    "name,value",
    [
        ("kind", 0),
        ("lower", None),
        ("lower_count", 65),
        ("upper_count", 1),
        ("resolution", 49),
        ("extent_h", 5.9),
        ("wall_er", 3.5),
        ("width_a_mm", np.nan),
        ("gap_mm", 0.27),
        ("copper_mm", 0.21),
        ("coat_mm", 0.1),
        ("epsilon_0", np.inf),
    ],
)
def test_c_abi_rejects_invalid_fields(native_core, name, value):
    f = native_core.field
    s, r = make_spec(), _Result()
    setattr(s, name, value)
    assert f._solve(s, f._routines, r) == 1
    assert f._cached(s, f._cache, r) == 1


def test_c_abi_stateless_cached_and_missing_blas(native_core):
    f = native_core.field
    s, a, b = make_spec(), _Result(), _Result()
    assert f._solve(None, f._routines, a) == 1
    assert f._solve(s, None, a) == 1
    assert f._solve(s, _Lapack(), a) == 1
    assert f._solve(s, f._routines, None) == 1
    assert f._cached(s, None, b) == 1
    assert f._clear(None) == 1 and f._stats(f._cache, None) == 1
    assert f._solve(s, f._routines, a) == 0
    assert f._cached(s, f._cache, b) == 0
    np.testing.assert_array_equal(a.c[:], b.c[:])
    assert a.strips == b.strips == 1 and a.c[0] > 0
    with pytest.raises(RuntimeError):
        _address(object(), "dgesdd", "ciid")
    from scipy.linalg import cython_lapack

    with pytest.raises(RuntimeError, match="LP64"):
        _address(cython_lapack, "dgesdd", "ciid")
