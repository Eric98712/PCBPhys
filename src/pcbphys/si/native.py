"""Bindings for quasi-TEM projection, RLGC, step, TDR and sampling kernels."""

from __future__ import annotations

import ctypes as ct

import numpy as np

from .._native import PTR, REAL, SIZE, UINT, Sessions, bind, check, frequencies, real
from ..eye.native import _doubles, _Line, _lines, _Medium, _medium
from .network import Line
from .time import Grid


class _Grid(ct.Structure):
    _fields_ = [*_doubles("dt_s sigma_s bandwidth_hz"), ("samples", UINT), ("nfft", UINT)]


class _Victim(ct.Structure):
    _fields_ = _doubles("near_ohm near_pf far_ohm far_pf")


class _Checks(ct.Structure):
    _fields_ = _doubles("period_ps frequency_step_hz highest_bin_hz wrap_change_abs precursor_max_abs")


class _NetworkChecks(ct.Structure):
    _fields_ = _doubles("max_singular_value reciprocity_max_abs unitarity_max_abs")


class _Peaks(ct.Structure):
    _fields_ = [
        *_doubles("max_through_v max_reflected_fraction max_differential_reflected_fraction"),
        ("signed_v", REAL * 4),
        ("at", UINT * 4),
    ]


class _Reading(ct.Structure):
    _fields_ = _doubles(
        "min_v max_v uniform_mean_v worst_at_ps worst_signed_v worst_abs_v "
        "mesh_v extent_v decimation_v period_v observed_change_v"
    )


class SignalKernel:
    def __init__(self, core):
        lib = core.lib
        self.sessions = Sessions(
            lib,
            "signal",
            ("sweep", "mid", "mesh", "extent", "step", "step_mesh", "step_extent", "transfer"),
        )
        prefix = [ct.POINTER(_Medium), ct.POINTER(_Line)]
        buffers = [PTR, SIZE, PTR, SIZE]
        self._project = bind(
            lib, "signal_project", [UINT, REAL, REAL, REAL, REAL, PTR, SIZE, ct.POINTER(_Line)]
        )
        self._rlgc = bind(lib, "signal_rlgc", [*prefix, *buffers])
        self._modal = bind(lib, "signal_modal", [PTR, *prefix, SIZE, *buffers])
        self._ports = bind(lib, "signal_ports", [UINT, SIZE, *buffers])
        self._inspect = bind(lib, "signal_inspect", [UINT, SIZE, PTR, SIZE, ct.POINTER(_NetworkChecks)])
        self._grid = bind(lib, "signal_grid", [REAL, REAL, REAL, ct.POINTER(_Grid)])
        self._step = bind(
            lib,
            "signal_step",
            [PTR, *prefix, SIZE, ct.POINTER(_Grid), ct.POINTER(_Victim), PTR, SIZE, ct.POINTER(_Checks)],
        )
        self._peaks = bind(lib, "signal_peaks", [PTR, SIZE, SIZE, REAL, ct.POINTER(_Peaks)])
        self._tdr = bind(lib, "signal_tdr", [PTR, SIZE, REAL, PTR])
        self._sample = bind(
            lib,
            "signal_window",
            [PTR, PTR, PTR, PTR, SIZE, REAL, REAL, REAL, REAL, ct.POINTER(_Reading)],
        )

    def clear(self):
        self.sessions.clear()

    def stats(self):
        return self.sessions.stats()

    def project(self, field, seg, stack):
        n = 1 if seg.gap_mm is None else 2
        data = real([field.c0_f_m, field.c_f_m, field.csub_f_m], (3, n, n))
        out = _Line()
        check(
            self._project(
                n,
                seg.length_mm,
                seg.width_mm,
                stack.thickness_mm,
                stack.max_er,
                data.ctypes.data,
                data.size,
                out,
            ),
            "modal projection",
        )
        return Line(
            out.length_mm,
            out.width_mm,
            out.thickness_mm,
            *(np.array(x[:n]) for x in (out.cm, out.sub, out.lm)),
        )

    def modal(self, lines, hz, ref, loss, lane):
        f = frequencies(hz)
        n = lines[0].cm.size
        data, medium = _lines([lines], n), _medium(n, ref, loss)
        out = np.empty((3, len(f), n), dtype=np.complex128)
        with self.sessions.use(lane) as session:
            check(
                self._modal(
                    session,
                    medium,
                    data,
                    len(lines),
                    f.ctypes.data,
                    len(f),
                    out.ctypes.data,
                    2 * out.size,
                ),
                "modal cascade",
            )
        return tuple(out)

    def single_ended(self, modal):
        waves = np.require(modal, dtype=np.complex128, requirements=["A", "C"])
        if waves.ndim != 3 or waves.shape[0] != 3:
            raise ValueError("Expected modal left, through and right waves")
        _, count, n = waves.shape
        if n not in (1, 2) or not 1 <= count <= 65536:
            raise ValueError("Invalid modal wave dimensions")
        s = np.empty((count, 2 * n, 2 * n), dtype=np.complex128)
        check(
            self._ports(n, count, waves.ctypes.data, 2 * waves.size, s.ctypes.data, 2 * s.size),
            "single-ended waves",
        )
        return s

    def inspect(self, network, lossless):
        s = np.require(network, dtype=np.complex128, requirements=["A", "C"])
        if s.ndim != 3 or s.shape[1] != s.shape[2] or s.shape[1] not in (2, 4):
            raise ValueError("Expected two- or four-port matrices")
        out = _NetworkChecks()
        check(
            self._inspect(s.shape[1], len(s), s.ctypes.data, 2 * s.size, out),
            "passivity and reciprocity",
        )
        return {
            "max_singular_value": out.max_singular_value,
            "reciprocity_max_abs": out.reciprocity_max_abs,
            "unitarity_max_abs": out.unitarity_max_abs if lossless else None,
        }

    def rlgc(self, line, hz, loss):
        f = frequencies(hz)
        n = line.cm.size
        material = _medium(n, 50, loss)  # RLGC is independent of the port reference.
        data = _lines([[line]], n)
        result = np.empty((f.size, 4, n, n))
        check(self._rlgc(material, data, f.ctypes.data, f.size, result.ctypes.data, result.size), "RLGC")
        keys = ("r_ohm_m", "l_h_m", "g_s_m", "c_f_m")
        return [
            {"frequency_hz": float(x), **dict(zip(keys, a, strict=True))}
            for x, a in zip(f, result.tolist(), strict=True)
        ]

    def grid(self, edge, delay_ps):
        out = _Grid()
        status = self._grid(edge.rise_ps, delay_ps, edge.window_ps or 0, out)
        if status == 2:
            if edge.window_ps is not None and edge.window_ps < 2 * delay_ps + 3 * edge.rise_ps:
                raise ArithmeticError("Step window must include a round trip and three rise times")
            raise ArithmeticError(
                "Post-trigger record exceeds 32768 intervals. Use a slower edge or shorter route"
            )
        check(status, "time grid")
        if not 449 <= out.samples <= 33025 or not 1 <= out.nfft <= 262144:
            raise ArithmeticError("Invalid native step grid")
        times = (np.arange(out.samples) - 256) * (edge.rise_ps / 64)
        return Grid(times, out.dt_s, out.nfft, out.sigma_s, out.bandwidth_hz)

    def waveforms(self, lines, job, grid, check_wrap, lane):
        n = job.lines
        medium = _medium(n, job.reference_ohm, job.loss)
        route = _lines([lines], n)
        load = None
        if job.victim:
            a, b = job.victim.near, job.victim.far
            load = _Victim(a.resistance_ohm, a.capacitance_pf, b.resistance_ohm, b.capacitance_pf)
        count = len(grid.times_ps)
        if not 449 <= count <= 33025 or not 1 <= grid.nfft <= 262144:
            raise ValueError("Invalid waveform dimensions")
        spec = _Grid(grid.dt_s, grid.sigma_s, grid.bandwidth_hz, count, grid.nfft)
        waves = np.empty((2 if n == 1 else 8 if load is not None else 6, count))
        details = _Checks() if check_wrap else None
        with self.sessions.use(lane) as session:
            check(
                self._step(
                    session,
                    medium,
                    route,
                    len(lines),
                    spec,
                    load,
                    waves.ctypes.data,
                    waves.size,
                    details,
                ),
                "Gaussian step or victim termination",
            )
        checks = {}
        if details is not None:
            checks = {k: getattr(details, k) for k, _ in details._fields_}
            checks.update(dt_ps=grid.dt_s * 1e12, samples_per_rise=64)
        return waves, checks

    def peaks(self, waves, edge):
        a = real(waves)
        if a.ndim != 2:
            raise ValueError("Expected wave matrix")
        out = _Peaks()
        check(self._peaks(a.ctypes.data, *a.shape, edge.incident_v, out), "step peaks")
        result = {
            "max_reflected_fraction": out.max_reflected_fraction,
            "max_through_v": out.max_through_v,
        }
        if len(a) >= 6:
            result.update(
                max_differential_reflected_fraction=out.max_differential_reflected_fraction,
                next_peak_v=abs(out.signed_v[0]),
                fext_peak_v=abs(out.signed_v[1]),
            )
        if len(a) == 8:
            result.update(
                loaded_near_peak_v=abs(out.signed_v[2]), loaded_far_peak_v=abs(out.signed_v[3])
            )
        return result, out

    def tdr(self, rho, zref):
        a = real(rho)
        if a.ndim != 1:
            raise ValueError("Expected a vector of reflection samples")
        out = np.empty_like(a)
        check(self._tdr(a.ctypes.data, a.size, zref, out.ctypes.data), "TDR")
        if np.isfinite(out).all():
            return out.tolist()
        return [value if np.isfinite(value) else None for value in out.tolist()]

    def read_window(self, t, wave, mesh, extent, period, window):
        from ..stream.sampling import budget, clip

        time = real(t)
        if time.ndim != 1 or not time.size:
            raise ValueError("Expected a real time grid")
        if window.start_ps < time[0] or window.stop_ps > time[-1]:
            clip(time, window)  # Use the common model-exclusion reason and message.
        buffers = [time, *(real(v, time.shape) for v in (wave, mesh, extent))]
        r = _Reading()
        check(
            self._sample(
                *(v.ctypes.data for v in buffers),
                time.size,
                period,
                window.start_ps,
                window.stop_ps,
                1,
                r,
            ),
            "sampling window",
        )
        delta = r.observed_change_v
        sign = "positive" if r.min_v > delta else "negative" if r.max_v < -delta else "unresolved"
        return {
            **window.model_dump(),
            **{k: getattr(r, k) for k, _ in r._fields_[:6]},
            "sign_over_window": sign,
            "changes": {k: getattr(r, k) for k, _ in r._fields_[6:10]},
            "observed_change_v": delta,
            "worst_case_budget": budget(r.worst_abs_v, delta, window.limit_v),
        }
