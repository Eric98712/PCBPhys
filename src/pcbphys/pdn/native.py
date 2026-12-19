"""Explicit opt-in to a locally trusted shared library, never selected from job data."""

from __future__ import annotations

import ctypes as ct
import hashlib
from pathlib import Path

import numpy as np


class _Basis(ct.Structure):
    _fields_ = [
        ("ports", ct.c_uint32),
        ("low_count", ct.c_uint32),
        ("order", ct.c_uint32),
        ("area", ct.c_double),
        ("cutoff", ct.c_double),
        ("first_omitted", ct.c_double),
        ("low_k2", ct.c_void_p),
        ("low_weights", ct.c_void_p),
        ("moments", ct.c_void_p),
        ("high_diagonal", ct.c_void_p),
        ("omitted_energy", ct.c_void_p),
    ]


def _basis(expansion):
    arrays = tuple(
        np.require(getattr(expansion, name), dtype=np.float64, requirements=["A", "C"])
        for name in ("low_k2", "low_weights", "moments", "high_diagonal", "omitted_energy")
    )
    dynamic, _, moments, _, omitted = arrays
    count, order, p = dynamic.size, len(moments), omitted.size
    pairs = p * (p + 1) // 2
    if (
        [a.shape for a in arrays] != [(count,), (count, pairs), (order, pairs), (p,), (p,)]
        or not 1 <= order <= 16
        or not 1 <= p <= 16
        or count > 2048
    ):
        raise ValueError("Invalid spatial basis dimensions")
    native = _Basis(
        p,
        count,
        order,
        expansion.area,
        expansion.cutoff,
        expansion.first_omitted,
        *(a.ctypes.data for a in arrays),
    )
    # The tuple owns every buffer for the full call, including across threads.
    return expansion, native, arrays


class NativeTermination:
    """Native backend accepted as solver= by solve/impedance. No auto-discovery."""

    def __init__(self, path: str | Path, *, adaptive: bool = True):
        file = Path(path).resolve(strict=True)
        if not file.is_file() or file.suffix.lower() not in {".so", ".dll", ".dylib"}:
            raise ValueError("Provide the path to a trusted PCBPhys PDN shared library")
        self.backend = "cpp17/2:" + hashlib.sha256(file.read_bytes()).hexdigest()
        self.lib = ct.CDLL(str(file))
        self.lib.pcbphys_pdn_abi.argtypes = []
        self.lib.pcbphys_pdn_abi.restype = ct.c_uint32
        if self.lib.pcbphys_pdn_abi() != 2:
            raise ValueError("Unsupported PCBPhys PDN C ABI")
        self.run = self.lib.pcbphys_pdn_terminate
        self.run.argtypes = [ct.c_uint32, ct.c_uint32, *([ct.c_void_p] * 4), ct.POINTER(ct.c_double)]
        self.run.restype = ct.c_int
        self._cached = (None, None, ())
        self._block = self.lib.pcbphys_pdn_block
        self._block.argtypes = [
            ct.POINTER(_Basis),
            ct.c_uint32,
            *([ct.c_void_p] * 5),
            ct.POINTER(ct.c_double),
        ]
        self._block.restype = ct.c_int
        self.sweep = None
        if adaptive and hasattr(self.lib, "pcbphys_pdn_scan_abi"):
            from .adaptive import NativeSweep

            self.sweep = NativeSweep(self.lib)

    def clear_cache(self):
        """Drop cached geometry and buffers. Finish all calls before unloading a DLL."""
        self._cached = (None, None, ())
        if self.sweep is not None:
            self.sweep.model.cache_clear()

    def block(self, expansion, sheet_z, area_y, shunt):
        basis = self._cached
        if basis[0] is not expansion:
            basis = self._cached = _basis(expansion)
        z, y, d = (
            np.require(v, dtype=np.complex128, requirements=["A", "C"]) for v in (sheet_z, area_y, shunt)
        )
        f, p = z.size, basis[1].ports
        if not 1 <= f <= 4096 or z.shape != (f,) or y.shape != (f,) or d.shape != (f, p):
            raise ValueError("Incompatible frequency block dimensions")
        out = np.empty((f, p, p), dtype=np.complex128)
        error = np.empty(out.shape)
        residual = ct.c_double()
        status = self._block(
            ct.byref(basis[1]),
            f,
            z.ctypes.data,
            y.ctypes.data,
            d.ctypes.data,
            out.ctypes.data,
            error.ctypes.data,
            ct.byref(residual),
        )
        if status:
            raise ArithmeticError(f"Native PDN block failed with status {status}")
        return out, error, residual.value

    def __call__(self, spread, shunt, common):
        s, y, a = (
            np.require(v, dtype=np.complex128, requirements=["A", "C"]) for v in (spread, shunt, common)
        )
        if s.ndim != 3:
            raise ValueError("Expected a frequency block of square matrices")
        f, p, q = s.shape
        if not (1 <= f <= 4096 and 1 <= p == q <= 16 and y.shape == (f, p) and a.shape == (f,)):
            raise ValueError("Incompatible native network dimensions")
        out = np.empty_like(s)
        residual = ct.c_double()
        status = self.run(
            f, p, s.ctypes.data, y.ctypes.data, a.ctypes.data, out.ctypes.data, ct.byref(residual)
        )
        if status:
            raise ArithmeticError(f"Native PDN solve failed with status {status}")
        return out, residual.value
