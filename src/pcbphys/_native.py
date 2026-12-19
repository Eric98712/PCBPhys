"""Shared, typed C ABI helpers for incremental transmission-line sessions."""

from __future__ import annotations

import ctypes as ct
import weakref
from contextlib import contextmanager
from threading import Lock

import numpy as np

PTR, SIZE, REAL, UINT = ct.c_void_p, ct.c_size_t, ct.c_double, ct.c_uint32


class _Reuse(ct.Structure):
    _fields_ = [
        (name, ct.c_uint64) for name in ("calculated", "reused", "joined", "rebuilds", "bypasses")
    ]


def bind(lib, name, args, result=ct.c_int):
    try:
        fn = getattr(lib, "pcbphys_" + name)
    except AttributeError as exc:
        raise ValueError("PCBPhys core is missing " + name) from exc
    fn.restype, fn.argtypes = result, args
    return fn


def check(status, task="native transmission-line calculation"):
    if status:
        if status == 1:
            raise ValueError("Invalid parameters or buffers in " + task)
        if status == 5:
            raise ArithmeticError("Native workspace exhausted in " + task)
        raise ArithmeticError("Numerical failure in " + task)


def real(value, shape=None):
    if np.iscomplexobj(value):
        raise ValueError("Expected a real buffer")
    a = np.require(value, dtype=np.float64, requirements=["A", "C"])
    if shape is not None and a.shape != shape:
        raise ValueError("Inconsistent buffer dimensions")
    return a


def frequencies(value):
    a = real(value)
    if a.ndim != 1 or not 1 <= a.size <= 65536:
        raise ValueError("Expected 1 to 65536 frequencies")
    return a


def _dispose(handles, destroy):
    while handles:
        destroy(handles.popitem()[1])


class Sessions:
    """A small fixed set of independently invalidated numerical grids.

    Hold the lock across the foreign call. ctypes releases the GIL and a
    second worker must not overwrite or dispose the same tree mid-solve.
    """

    def __init__(self, lib, family, lanes):
        self._lanes = frozenset(lanes)
        self._family = family
        self._lock = Lock()
        self._create = bind(lib, family + "_create", [], PTR)
        self._destroy = bind(lib, family + "_destroy", [PTR], None)
        self._read = bind(lib, family + "_stats", [PTR, ct.POINTER(_Reuse)])
        self._handles = {}
        weakref.finalize(self, _dispose, self._handles, self._destroy)

    @contextmanager
    def use(self, lane):
        if lane not in self._lanes:
            raise ValueError("Unknown incremental solver lane")
        with self._lock:
            if lane not in self._handles:
                handle = self._create()
                if not handle:
                    raise ArithmeticError("Native session allocation failed")
                self._handles[lane] = handle
            yield self._handles[lane]

    def clear(self):
        with self._lock:
            _dispose(self._handles, self._destroy)

    def stats(self):
        with self._lock:
            data = {}
            for name, handle in self._handles.items():
                out = _Reuse()
                check(self._read(handle, out))
                data[name] = {key: getattr(out, key) for key, _ in out._fields_}
            return {self._family: data}
