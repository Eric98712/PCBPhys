"""PCBPhys field ABI 1. Use SciPy's Cython LP64 routines without a DLL-name dependency."""

from __future__ import annotations

import ctypes as ct
import re
import weakref
from collections import namedtuple
from functools import lru_cache

import numpy as np
from scipy.constants import epsilon_0

from .section import Section, _compute

# The LP64 interface uses char *, 32-bit int * and double * respectively.
_ROUTINES = {
    "dpotrf": "cidii",
    "dpotrs": "ciididii",
    "dtrtrs": "ccciididii",
    "dgesdd": "ciididdididiii",
    "dgemm": "cciiiddididdi",
}


class _Lapack(ct.Structure):
    _fields_ = [(name, ct.c_void_p) for name in _ROUTINES]


_ModalInfo = namedtuple(
    "ModalInfo",
    "hits misses maxsize currsize bytes max_bytes evictions mode_hits face_hits vacuum_hits",
)


class _Stats(ct.Structure):
    _fields_ = [(name, ct.c_uint64) for name in _ModalInfo._fields]


def _address(module, name, signature):
    # Only accept a full match of the C signature. In particular, passing a
    # 64-bit integer interface would allow LAPACK to write beyond the buffers.
    capsule = getattr(module, "__pyx_capi__", {}).get(name)
    if capsule is None:
        raise RuntimeError(f"SciPy does not provide the required C API for {name}")
    read_name = ct.PYFUNCTYPE(ct.c_char_p, ct.py_object)(("PyCapsule_GetName", ct.pythonapi))
    read_pointer = ct.PYFUNCTYPE(ct.c_void_p, ct.py_object, ct.c_char_p)(
        ("PyCapsule_GetPointer", ct.pythonapi)
    )
    raw = read_name(capsule)
    actual = re.sub(
        r"__pyx_t_\d+scipy_\d+linalg_\d+cython_(?:lapack|blas)_d\b",
        "double",
        (raw or b"").decode("ascii"),
    ).replace(" ", "")
    types = {"c": "char*", "i": "int*", "d": "double*"}
    expected = "void(" + ",".join(types[k] for k in signature) + ")"
    if actual != expected or ct.sizeof(ct.c_int) != 4:
        raise RuntimeError(f"Expected the SciPy LP64 C API for {name}, got {actual}")
    return read_pointer(capsule, raw)


def _lapack():
    from scipy.linalg import cython_blas, cython_lapack

    return _Lapack(
        *(
            _address(cython_blas if name == "dgemm" else cython_lapack, name, signature)
            for name, signature in _ROUTINES.items()
        )
    )


class _Ply(ct.Structure):
    _fields_ = [("height_mm", ct.c_double), ("er", ct.c_double)]


class _Spec(ct.Structure):
    _fields_ = (
        [(name, ct.c_uint32) for name in ("kind", "resolution", "lower_count", "upper_count")]
        + [
            ("lower", ct.POINTER(_Ply)),
            ("upper", ct.POINTER(_Ply)),
        ]
        + [
            (name, ct.c_double)
            for name in (
                "width_a_mm",
                "width_b_mm",
                "gap_mm",
                "height_mm",
                "copper_mm",
                "wall_er",
                "extent_h",
                "epsilon_0",
                "coat_mm",
                "coat_er",
            )
        ]
    )


class _Result(ct.Structure):
    _fields_ = [
        ("strips", ct.c_uint32),
        ("x_nodes", ct.c_uint32),
        ("layered", ct.c_uint32),
        ("c0", ct.c_double * 4),
        ("c", ct.c_double * 4),
        ("csub", ct.c_double * 4),
        ("charge_balance_rel", ct.c_double),
        ("energy_charge_rel", ct.c_double),
        ("interface_residual_rel", ct.c_double),
    ]

    @property
    def residual(self):
        return max(self.charge_balance_rel, self.energy_charge_rel, self.interface_residual_rel)

    def matrix(self, values):
        a = np.array(values[: self.strips**2], dtype=float).reshape(self.strips, self.strips)
        if not np.isfinite(a).all() or (a.diagonal() <= 0).any():
            raise ArithmeticError("Invalid native field matrix")
        a.flags.writeable = False
        return a


def _plies(values):
    if not values:
        return None
    return (_Ply * len(values))(*(_Ply(h, er) for h, er in values))


class FieldKernel:
    """Native half-domain, full-domain and coating solvers with isolated caches."""

    def __init__(self, core, *, cache_bytes=32 << 20):
        if type(cache_bytes) is not int or not 1 <= cache_bytes <= 256 << 20:
            raise ValueError("Expected a positive field cache budget up to 256 MiB")
        try:
            abi = core.lib.pcbphys_field_abi
            abi.argtypes, abi.restype = [], ct.c_uint32
            if abi() != 1:
                raise ValueError("Unsupported PCBPhys field ABI")
            self._solve = core.lib.pcbphys_field_solve
            self._inverse = core.lib.pcbphys_field_inductance
            create = core.lib.pcbphys_field_cache_create
            destroy = core.lib.pcbphys_field_cache_destroy
            self._stats = core.lib.pcbphys_field_cache_info
            self._clear = core.lib.pcbphys_field_cache_clear
            self._cached = core.lib.pcbphys_field_solve_cached
        except AttributeError as exc:
            raise ValueError("PCBPhys core has no field ABI 1") from exc
        self._solve.argtypes = [ct.POINTER(_Spec), ct.POINTER(_Lapack), ct.POINTER(_Result)]
        self._solve.restype = ct.c_int
        self._inverse.argtypes = [ct.c_void_p] * 3
        self._inverse.restype = ct.c_int
        self._routines = _lapack()
        create.argtypes = [ct.POINTER(_Lapack), ct.c_uint64, ct.POINTER(ct.c_void_p)]
        create.restype = ct.c_int
        destroy.argtypes, destroy.restype = [ct.c_void_p], None
        self._stats.argtypes = [ct.c_void_p, ct.POINTER(_Stats)]
        self._clear.argtypes = [ct.c_void_p]
        self._cached.argtypes = [ct.POINTER(_Spec), ct.c_void_p, ct.POINTER(_Result)]
        for call in (self._stats, self._clear, self._cached):
            call.restype = ct.c_int
        self._cache = ct.c_void_p()
        if create(self._routines, cache_bytes, self._cache):
            raise RuntimeError("Unable to initialize field cache")
        weakref.finalize(self, destroy, self._cache)
        self.asymmetric = lru_cache(maxsize=192)(self._asymmetric)
        self.coated = lru_cache(maxsize=192)(self._coated)

    def cache_info(self):
        s = _Stats()
        if self._stats(self._cache, s):
            raise RuntimeError("Unable to read field cache statistics")
        return {
            "asymmetric": self.asymmetric.cache_info(),
            "coated": self.coated.cache_info(),
            "modal": _ModalInfo(*(getattr(s, key) for key in _ModalInfo._fields)),
        }

    def clear_cache(self):
        self.asymmetric.cache_clear()
        self.coated.cache_clear()
        if self._clear(self._cache):
            raise RuntimeError("Unable to clear field cache")

    def extract(self, **kwargs) -> Section:
        """The same validation and keyword inputs as si.section.extract, even outside activate()."""
        return _compute(self, **kwargs)

    def inductance(self, vacuum, cap):
        if any(m.shape != (2, 2) or np.iscomplexobj(m) for m in (vacuum, cap)):
            raise ValueError("Expected two real 2x2 Maxwell matrices")
        c0, c = (np.require(m, dtype=np.float64, requirements=["C", "A"]) for m in (vacuum, cap))
        out = np.empty((2, 2), dtype=np.float64)
        if self._inverse(c0.ctypes.data, c.ctypes.data, out.ctypes.data):
            raise ArithmeticError("Nonphysical Maxwell matrix")
        return out

    def _run(self, kind, n, extent, widths, gap, height, copper, lower, upper, wall, coat=0, coat_er=0):
        spec = _Spec(
            kind,
            n,
            len(lower),
            len(upper),
            _plies(lower),
            _plies(upper),
            widths[0],
            widths[1] if len(widths) == 2 else 0,
            gap or 0,
            height,
            copper,
            wall,
            extent,
            epsilon_0,
            coat,
            coat_er,
        )
        out = _Result()
        status = self._cached(spec, self._cache, out)
        if status == 1:
            raise ValueError("Invalid PCBPhys field specification")
        if status == 3:
            raise ArithmeticError("Native field workspace exhausted")
        if status or out.strips != len(widths) or not 0 <= out.residual < 1e-7:
            raise ArithmeticError("Native field mesh, factorization or residual check failed")
        return out

    def symmetric(self, width, gap, height, copper, lower, upper, wall, n, extent) -> Section:
        widths = (width, width) if gap is not None else (width,)
        out = self._run(1, n, extent, widths, gap, height, copper, lower, upper, wall)
        return Section(
            out.matrix(out.c0),
            out.matrix(out.c),
            out.matrix(out.csub),
            {
                "method": "graded_p2_laminated_dtn" if out.layered else "graded_p2_layer_dtn",
                "resolution": n,
                "extent_h": float(extent),
                "half_section_x_nodes": out.x_nodes,
                "charge_balance_rel": out.charge_balance_rel,
                "energy_charge_rel": out.energy_charge_rel,
                "interface_residual_rel": out.interface_residual_rel,
            },
        )

    def _asymmetric(self, width_a, width_b, gap, copper, lower, upper, wall, n, extent):
        height = sum(h for h, _ in lower)
        out = self._run(2, n, extent, (width_a, width_b), gap, height, copper, lower, upper, wall)
        return out.matrix(out.c0), out.matrix(out.c), out.residual

    def _coated(self, widths, gap, copper, thickness, er, plies, n, extent):
        height = sum(h for h, _ in plies)
        out = self._run(3, n, extent, widths, gap, height, copper, plies, (), 1.0, thickness, er)
        return out.matrix(out.c), out.residual
