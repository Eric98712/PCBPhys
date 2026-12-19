"""C ABI for the exact polynomial and prescribed-current radiation kernels."""

import numpy as np

from .._native import PTR, REAL, SIZE, UINT, bind, check, real


class TransientKernel:
    def __init__(self, core):
        if bind(core.lib, "transients_abi", [], UINT)() != 1:
            raise ValueError("Unsupported transients ABI")
        self._bounce = bind(
            core.lib,
            "transients_bounce",
            [
                SIZE,
                SIZE,
                PTR,
                PTR,
                SIZE,
                PTR,
                SIZE,
                PTR,
                SIZE,
                PTR,
                SIZE,
                PTR,
                SIZE,
            ],
        )
        self._radiation = bind(
            core.lib,
            "transients_radiation",
            [
                SIZE,
                PTR,
                SIZE,
                PTR,
                SIZE,
                PTR,
                SIZE,
                PTR,
                SIZE,
            ],
        )
        self._impedance = bind(
            core.lib,
            "transients_impedance",
            [
                UINT,
                REAL,
                REAL,
                REAL,
                PTR,
                SIZE,
                PTR,
                SIZE,
            ],
        )
        self._spectrum = bind(
            core.lib, "transients_spectrum", [SIZE, PTR, SIZE, PTR, SIZE, PTR, SIZE, PTR, SIZE]
        )

    def spectrum(self, knots, a, orders):
        t, n = real(knots), real(orders)
        if (
            t.ndim != 1
            or n.ndim != 1
            or not 1 <= len(n) <= 1024
            or not np.all((n >= 1) & (n <= 1e6) & (n == np.rint(n)))
        ):
            raise ValueError("Select positive integer harmonic orders")
        coeff = real(a, (len(t) - 1, 4))
        order = np.require(n, dtype=np.uint32, requirements=["C", "A"])
        result = np.empty(len(order), np.complex128)
        check(
            self._spectrum(
                len(t) - 1,
                t.ctypes.data,
                t.size,
                coeff.ctypes.data,
                coeff.size,
                order.ctypes.data,
                order.size,
                result.ctypes.data,
                2 * result.size,
            ),
            "periodic current spectrum",
        )
        return result

    def impedance(self, kind, r, l, c, hz):
        f = real(hz)
        if f.ndim != 1:
            raise ValueError("Expected a frequency vector")
        z = np.empty(f.size, np.complex128)
        check(
            self._impedance(kind, r, l, c, f.ctypes.data, f.size, z.ctypes.data, 2 * z.size),
            "equivalent device",
        )
        return z

    def bounce(self, r, l, dt, coefficients):
        a = real(coefficients)
        if a.ndim != 3 or a.shape[2] != 4:
            raise ValueError("Expected four polynomial coefficients per port and interval")
        m, n = a.shape[:2]
        r, l, dt = real(r, (n, n)), real(l, (n, n)), real(dt, (m,))
        v, x = np.empty_like(a), np.empty_like(a)
        check(
            self._bounce(
                n,
                m,
                r.ctypes.data,
                l.ctypes.data,
                r.size,
                dt.ctypes.data,
                dt.size,
                a.ctypes.data,
                a.size,
                v.ctypes.data,
                v.size,
                x.ctypes.data,
                x.size,
            ),
            "transient return",
        )
        return v, x

    def radiation(self, path, observer, hz):
        p, o, f = real(path), real(observer, (3,)), real(hz)
        if p.ndim != 2 or p.shape[1] != 3 or f.ndim != 1:
            raise ValueError("Expected XYZ vertices and a frequency vector")
        e = np.empty((f.size, 3), np.complex128)
        check(
            self._radiation(
                len(p),
                p.ctypes.data,
                p.size,
                o.ctypes.data,
                o.size,
                f.ctypes.data,
                f.size,
                e.ctypes.data,
                2 * e.size,
            ),
            "far field",
        )
        return e
