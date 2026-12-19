"""Unequal two-line propagation and reciprocity attribution over the shared C ABI."""

from __future__ import annotations

import ctypes as ct

import numpy as np

from .._native import PTR, REAL, SIZE, UINT, Sessions, bind, check, frequencies, real
from .network import Modes
from .schema import Pair


class _Modes(ct.Structure):
    _fields_ = [
        ("voltage", REAL * 4),
        ("current", REAL * 4),
        ("seconds", REAL * 2),
        ("l", REAL * 4),
        ("cap", REAL * 4),
        ("length_m", REAL),
    ]


def _chain(items):
    if not 1 <= len(items) <= 128:
        raise ValueError("Expected 1 to 128 distributed sections")
    data = (_Modes * len(items))()
    for out, m in zip(data, items, strict=True):
        for key in ("voltage", "current", "l", "cap"):
            getattr(out, key)[:] = real(getattr(m, key), (2, 2)).ravel()
        out.seconds[:] = real(m.seconds, (2,))
        out.length_m = m.length_m
    return data


class CouplingKernel:
    def __init__(self, core):
        lib = core.lib
        self.sessions = Sessions(
            lib, "coupling", ("nominal", "mesh", "extent", "load", "load_mesh", "load_extent")
        )
        ptr = ct.POINTER(_Modes)
        self._modes = bind(lib, "coupling_modes", [PTR, PTR, REAL, REAL, REAL, REAL, UINT, UINT, ptr])
        self._scatter = bind(lib, "coupling_scatter", [PTR, ptr, SIZE, PTR, SIZE, PTR, SIZE])
        self._decompose = bind(
            lib, "coupling_decompose", [ptr, ptr, SIZE, PTR, SIZE, PTR, SIZE, PTR, PTR, SIZE, PTR]
        )

    def stats(self):
        return self.sessions.stats()

    def clear(self):
        self.sessions.clear()

    def modes(self, part, field, zref, max_er, diagonal):
        ind, cap = (real(x, (2, 2)) for x in (field.ind, field.cap))
        m = _Modes()
        check(
            self._modes(
                ind.ctypes.data,
                cap.ctypes.data,
                *part.lengths,
                zref,
                max_er,
                isinstance(part, Pair),
                diagonal,
                m,
            ),
            "coupled voltage and current modes",
        )

        def matrix(data):
            return np.array(data).reshape(2, 2)

        return Modes(
            matrix(m.voltage),
            matrix(m.current),
            np.array(m.seconds),
            matrix(m.l),
            matrix(m.cap),
            m.length_m,
        )

    def scattering(self, chain, hz, lane):
        f = frequencies(hz)
        data = _chain(chain)
        out = np.empty((f.size, 4, 4), dtype=np.complex128)
        with self.sessions.use(lane) as session:
            check(
                self._scatter(
                    session, data, len(data), f.ctypes.data, len(f), out.ctypes.data, out.size * 2
                ),
                "coupled four-port propagation",
            )
        return out

    def decompose(self, chain, diagonal, hz, s, ports):
        f = frequencies(hz)
        source = np.require(s, dtype=np.complex128, requirements=["C", "A"])
        receivers = np.asarray(ports)
        if (
            receivers.shape != f.shape
            or not np.isin(receivers, [1, 3]).all()
            or len(diagonal) != len(chain)
            or source.shape != (f.size, 4, 4)
            or len(chain) * f.size > 1048576
        ):
            raise ValueError("Invalid four-port attribution input")
        ids = np.require(receivers, dtype=np.uint32, requirements=["C", "A"])
        primary, aux = _chain(chain), _chain(diagonal)
        out = np.empty((len(chain), f.size, 2), dtype=np.complex128)
        checks = np.empty(2)
        check(
            self._decompose(
                primary,
                aux,
                len(chain),
                f.ctypes.data,
                f.size,
                source.ctypes.data,
                2 * source.size,
                ids.ctypes.data,
                out.ctypes.data,
                2 * out.size,
                checks.ctypes.data,
            ),
            "distributed coupling contribution",
        )
        return out, float(checks[0]), float(checks[1])
