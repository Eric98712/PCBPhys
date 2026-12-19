"""Pinned native factorization for all source columns and feedback iterations."""

from __future__ import annotations

import ctypes as ct

import numpy as np


def _check(status):
    if status == 1:
        raise ValueError("Invalid native thermal array, index or conductance")
    if status:
        raise ArithmeticError(f"Native thermal network could not be solved (status {status})")


def _api(core):
    try:
        lib = core.lib
        abi = lib.pcbphys_thermal_abi
        abi.restype, abi.argtypes = ct.c_uint32, []
        if abi() != 1:
            raise ValueError("Expected thermal ABI 1")
        for symbol in ("create", "destroy", "solve", "project"):
            getattr(lib, f"pcbphys_thermal_{symbol}")
    except AttributeError as exc:
        raise ValueError(
            "Missing thermal support in this core. Rebuild with PCBPhys 0.7 or later"
        ) from exc
    return lib


def project(core, points, grid, capacity):
    """Clip P1 elements against non-overlapping grid cells in the active core."""
    size, ptr = ct.c_size_t, ct.c_void_p
    run = _api(core).pcbphys_thermal_project
    run.restype = ct.c_int
    run.argtypes = [size, ptr, size, size, ptr, ptr, size, ptr, ptr, ptr, ct.POINTER(size)]
    packed = np.require(points, dtype=np.float64, requirements=["C", "A"])
    if packed.shape != (len(packed), 3, 2) or not 0 < capacity <= 3_000_000:
        raise ValueError("Invalid P1 thermal projection dimensions")
    cols = np.empty(capacity, np.int64)
    rows = np.empty_like(cols)
    area = np.empty(capacity)
    used = size()
    _check(
        run(
            len(packed),
            packed.ctypes.data,
            grid.nx,
            grid.ny,
            grid.x.ctypes.data,
            grid.y.ctypes.data,
            capacity,
            cols.ctypes.data,
            rows.ctypes.data,
            area.ctypes.data,
            ct.byref(used),
        )
    )
    return cols[: used.value], rows[: used.value], area[: used.value]


class NativeFactor:
    def __init__(self, core, edges, sink):
        size, ptr = ct.c_size_t, ct.c_void_p
        api = _api(core)
        create = api.pcbphys_thermal_create
        create.restype = ct.c_int
        create.argtypes = [size, size, ptr, ptr, ptr, ptr, ct.POINTER(ptr)]
        self._solve = api.pcbphys_thermal_solve
        self._solve.restype, self._solve.argtypes = ct.c_int, [ptr, size, ptr, size, ptr, size]
        self._destroy = api.pcbphys_thermal_destroy
        self._destroy.restype, self._destroy.argtypes = None, [ptr]
        self.model = ptr()
        a, b, g = edges
        self.n = len(sink)
        if a.ndim != 1 or b.shape != a.shape or g.shape != a.shape or sink.shape != (self.n,):
            raise ValueError("Invalid native thermal network dimensions")
        arrays = [
            np.require(x, dtype=dtype, requirements=["C", "A"])
            for x, dtype in ((a, np.int64), (b, np.int64), (g, np.float64), (sink, np.float64))
        ]
        _check(create(self.n, len(g), *(x.ctypes.data for x in arrays), ct.byref(self.model)))

    def close(self):
        if self.model:
            self._destroy(self.model)
            self.model = ct.c_void_p()

    def __call__(self, rhs):
        if rhs.ndim != 2 or rhs.shape[0] != self.n:
            raise ValueError("Expected thermal powers [nodes, cases]")
        power = np.require(rhs.T, dtype=np.float64, requirements=["C", "A"])
        rise = np.empty_like(power)
        _check(
            self._solve(
                self.model, len(power), power.ctypes.data, power.size, rise.ctypes.data, rise.size
            )
        )
        return rise.T
