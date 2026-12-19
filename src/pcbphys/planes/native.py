"""Per-host ownership of immutable C++ FEM reductions. No task-selected libraries."""

from __future__ import annotations

import ctypes as ct
import weakref
from functools import lru_cache

import numpy as np

from ..pdn.cavity import Unsupported

_P = ct.c_void_p
_N = ct.c_size_t
_D = ct.c_double


class _Mesh(ct.Structure):
    _fields_ = [(key, _N) for key in ("nodes", "cells", "ports", "steps")] + [
        ("xy", _P),
        ("xy_count", _N),
        ("triangles", _P),
        ("index_count", _N),
        ("port", _P),
        ("labels", _N),
    ]


class _Info(ct.Structure):
    _fields_ = [("area", _D), ("residual", _D), ("modes", _N), ("check_modes", _N), ("k2", _D * 192)]


class _Curve(ct.Structure):
    _fields_ = [("count", _N), ("hz", _P), ("mohm", _P), ("radius", _P)]


class _Change(ct.Structure):
    _fields_ = [("peaks", (_D * 6) * 5), ("frequency", _D * 4), ("magnitude", _D * 4)]


_FAILURE = {
    2: ("fem_numerical", "Native field or termination checks failed"),
    3: ("resource_budget", "Reduce the mesh or frequency budget"),
    4: ("unresolved_peak", "No isolated dominant interior peak within the numerical guard"),
    5: ("peak_switch", "The same dominant peak could not be followed through all perturbations"),
}


def _check(status):
    if status in _FAILURE:
        raise Unsupported(*_FAILURE[status])
    if status:
        raise RuntimeError(f"Invalid C++ polygon or sensitivity input (status {status})")


def _array(value, dtype):
    return np.require(value, dtype=dtype, requirements=["A", "C"])


class _Model:
    def __init__(self, geometry, create, free, solve):
        xy, cells, tags = geometry.mesh()
        xy, cells, tags = _array(xy, np.float64), _array(cells, np.uint32), _array(tags, np.int32)
        self.nodes, self.cells, self.ports = len(xy), len(cells), len(geometry.patches)
        mesh = _Mesh(
            self.nodes,
            self.cells,
            self.ports,
            geometry.steps,
            xy.ctypes.data,
            xy.size,
            cells.ctypes.data,
            cells.size,
            tags.ctypes.data,
            tags.size,
        )
        info = _Info()
        self.ptr = _P()
        _check(create(ct.byref(mesh), ct.byref(info), ct.byref(self.ptr)))
        if not self.ptr.value:
            raise RuntimeError("Empty native FEM model")
        self.release = weakref.finalize(self, free, self.ptr)
        if not (
            0 <= info.check_modes <= info.modes <= self.ports * geometry.steps
            and info.area > 0
            and 0 <= info.residual <= 1e-8
        ):
            raise RuntimeError("Inconsistent native FEM metadata")
        self.area, self.residual = info.area, info.residual
        self.low_k2 = np.array(info.k2[: info.modes], dtype=float)
        self.check_modes = info.check_modes
        self.run = solve

    def solve(self, z, y, shunt, check_order):
        z, y, shunt = (_array(x, np.complex128) for x in (z, y, shunt))
        n, p = z.size, self.ports
        if z.shape != (n,) or y.shape != (n,) or shunt.shape != (n, p) or not 1 <= n <= 4096:
            raise ValueError("Invalid polygon frequency block dimensions")
        loaded = np.empty((n, p, p), complex)
        short = np.empty_like(loaded) if check_order else None
        residual = _D()
        _check(
            self.run(
                self.ptr,
                n,
                z.ctypes.data,
                y.ctypes.data,
                2 * n,
                shunt.ctypes.data,
                2 * shunt.size,
                loaded.ctypes.data,
                2 * loaded.size,
                short.ctypes.data if check_order else None,
                2 * short.size if check_order else 0,
                ct.byref(residual),
            )
        )
        return loaded, short, residual.value


class PlaneKernel:
    def __init__(self, core):
        lib = core.lib
        try:
            for name in ("abi", "create", "destroy", "solve", "sensitivity"):
                getattr(lib, "pcbphys_planes_" + name)
        except AttributeError as exc:
            raise ValueError(
                "Selected core lacks polygon plane support. Rebuild from the current sources."
            ) from exc
        abi = lib.pcbphys_planes_abi
        abi.argtypes, abi.restype = [], ct.c_uint32
        if abi() != 1:
            raise ValueError("Unsupported polygon FEM ABI")
        create, free = lib.pcbphys_planes_create, lib.pcbphys_planes_destroy
        create.argtypes = [ct.POINTER(_Mesh), ct.POINTER(_Info), ct.POINTER(_P)]
        create.restype = ct.c_int
        free.argtypes, free.restype = [_P], None
        solve = lib.pcbphys_planes_solve
        solve.argtypes = [_P, _N, _P, _P, _N, _P, _N, _P, _N, _P, _N, ct.POINTER(_D)]
        solve.restype = ct.c_int
        self.model = lru_cache(maxsize=8)(lambda g: _Model(g, create, free, solve))
        self._change = lib.pcbphys_planes_sensitivity
        self._change.argtypes = [ct.POINTER(_Curve), _N, _D, ct.POINTER(_Change)]
        self._change.restype = ct.c_int

    def clear_cache(self):
        self.model.cache_clear()

    def sensitivity(self, curves, fraction):
        buffers = [tuple(_array(v, np.float64) for v in c) for c in curves]
        if len(buffers) != 5 or any(
            f.ndim != 1 or f.shape != a.shape or f.shape != r.shape for f, a, r in buffers
        ):
            raise ValueError("Expected five sampled curves with equal-length columns")
        rows = (_Curve * 5)(
            *(_Curve(len(f), f.ctypes.data, a.ctypes.data, r.ctypes.data) for f, a, r in buffers)
        )
        out = _Change()
        _check(self._change(rows, 5, fraction, ct.byref(out)))
        return [tuple(p) for p in out.peaks], tuple(out.frequency), tuple(out.magnitude)
