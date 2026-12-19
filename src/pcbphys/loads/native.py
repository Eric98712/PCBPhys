"""C++17 ABI 1 for frozen four-port load studies and continuous C searches.

The same binary is pinned to a LoadStudy at construction; no evaluation
loads a library named by an input task. Native code retains no array views.
"""

from __future__ import annotations

import ctypes as ct
from dataclasses import dataclass

import numpy as np

from ..si.board import UnsupportedBoard
from ..si.network import modal_network, single_ended
from .network import RC, Reduced

D, U, I, N = ct.c_double, ct.c_uint32, ct.c_int32, ct.c_size_t
P = ct.POINTER(D)


def _fields(ctype, names):
    return [(name, ctype) for name in names.split()]


class _Fixed(ct.Structure):
    _fields_ = _fields(D, "z source far_r far_c other_r other_c") + [("receiver", U)]


class _Network(ct.Structure):
    _fields_ = _fields(N, "count each_ri") + [("z", D)] + _fields(P, "freq alpha beta")


class _Point(ct.Structure):
    _fields_ = [
        ("peak", D),
        ("frequency", D),
        ("transfer", D * 2),
        ("pf", D),
        ("reflection", D * 2),
    ]

    def export(self, *, disk=False):
        out = {
            "peak_v_per_v": self.peak,
            "frequency_hz": self.frequency,
            "transfer_ri": list(self.transfer),
        }
        if disk:
            out["reflection_ri"] = list(self.reflection)
        else:
            out["c_pf"] = self.pf
        return out


class _Scan(ct.Structure):
    _fields_ = _fields(_Point, "worst low high") + _fields(D, "mesh extent margin midpoint")

    def checks(self, net):
        return {
            **net.checks,
            "mesh_v_per_v": self.mesh,
            "extent_v_per_v": self.extent,
            "closure_margin_lower": self.margin,
            "midpoint_worst_increase_v_per_v": self.midpoint,
            "sensitivity_v_per_v": self.mesh + self.extent + self.midpoint,
        }


class _Curve(ct.Structure):
    _fields_ = _fields(N, "count each_ri") + [("field", D)] + _fields(P, "freq n u v")


class _Witness(ct.Structure):
    _fields_ = _fields(_Point, "left right") + _fields(D, "lower upper") + [("sign", I)]

    def export(self):
        return {
            "c_pf": self.left.pf,
            "direction": "lower" if self.sign < 0 else "higher",
            "baseline": self.left.export(),
            "candidate": self.right.export(),
            "delta_v_per_v": self.right.peak - self.left.peak,
            "delta_window_v_per_v": [self.lower, self.upper],
        }


class _Pair(ct.Structure):
    _fields_ = (
        [("witnesses", _Witness * 2)]
        + _fields(D, "lower upper")
        + _fields(U, "checked resolved unresolved witness_count")
        + [("sign", I)]
    )


class _Factor(ct.Structure):
    _fields_ = _fields(D, "upper critical nominal") + [("unresolved", U)]

    def export(self):
        return {
            "unresolved_points": self.unresolved,
            "upper_factor": None if self.unresolved else self.upper,
            "critical_frequency_hz": None if self.unresolved else self.critical,
            "nominal_factor": None if self.unresolved else self.nominal,
        }


class _Dominance(ct.Structure):
    _fields_ = _fields(_Factor, "forward reverse") + _fields(U, "positive dc_tie") + [("sign", I)]


class _Transient(ct.Structure):
    _fields_ = (
        _fields(N, "nfft bins samples each_ri")
        + _fields(P, "times nominal coarse smaller")
        + _fields(D, "dt sigma rise incident z near_r near_c far_r lo nominal_pf hi")
        + _fields(D, "start stop wrap_floor atol resolution")
        + _fields(U, "far_port max_intervals")
    )


class _Sample(ct.Structure):
    _fields_ = _fields(D, "pf peak_v observed_change_v peak_at_ps")


class _Interval(ct.Structure):
    _fields_ = _fields(D, "lo_pf hi_pf chord_change_v upper_v screened_upper_v time_screen")


class _Range(ct.Structure):
    _fields_ = _fields(
        D, "determinant_floor peak_lower_v peak_upper_v screened_floor_v screened_ceiling_v screen"
    ) + _fields(U, "intervals peak_index screened_index")


def _array(value, dtype, shape):
    a = np.require(value, dtype=dtype, requirements=["C", "A"])
    if a.shape != shape:
        raise ValueError(f"Expected load array of shape {shape}, got {a.shape}")
    return a


def _freq(values):
    f = np.asarray(values)
    if f.ndim != 1 or not 1 <= len(f) <= 32769 or np.iscomplexobj(f):
        raise ValueError("Expected a real one-dimensional load frequency grid")
    return _array(f, np.float64, f.shape)


def _ptr(values):
    return values.ctypes.data_as(P)


def _network(net):
    f = _freq(net.f)
    a, b = (_array(v, np.complex128, (3, len(f))) for v in (net.alpha, net.beta))
    data = _Network(len(f), 2 * a.size, net.z, _ptr(f), _ptr(a), _ptr(b))
    # ctypes structure fields keep pointer objects, not necessarily the
    # Python array references created by NumPy's data_as.
    data._keepalive = (f, a, b)
    return data


def _curve(curve):
    f = _freq(curve.f)
    n, u, v = (_array(a, np.complex128, f.shape) for a in (curve.n, curve.u, curve.v))
    data = _Curve(len(f), 2 * n.size, curve.field, _ptr(f), _ptr(n), _ptr(u), _ptr(v))
    data._keepalive = (f, n, u, v)
    return data


@dataclass(frozen=True)
class _NativeCurve(RC):
    kernel: LoadKernel

    def window(self, lo, hi):
        return self.kernel.window(self, lo, hi)[0]

    def point(self, c):
        return self.kernel.window(self, c, c)[1]


class LoadKernel:
    def __init__(self, core):
        lib = core.lib
        self.identity = core.identity
        try:
            abi = lib.pcbphys_loads_abi
            abi.argtypes, abi.restype = [], U
            if abi() != 1:
                raise ValueError("Unsupported load kernel ABI")
            ptr = ct.POINTER

            def bind(name, *args):
                fn = getattr(lib, f"pcbphys_loads_{name}")
                fn.argtypes = [*args, ct.POINTER(ct.c_char), N]
                fn.restype = ct.c_int
                return fn

            self._reduce = bind("reduce", ptr(_Fixed), P, N, N, P, N, P, P, N, P)
            self._rc = bind("rc", ptr(_Network), D, D, D, P, N, ptr(_Scan))
            self._disk = bind("disk", ptr(_Network), D, ptr(_Scan))
            self._window = bind("window", ptr(_Curve), D, D, P, ptr(_Point))
            self._compare_rc = bind("compare_rc", ptr(_Curve), ptr(_Curve), D, D, U, ptr(_Pair))
            self._compare_disk = bind("compare_disk", ptr(_Network), ptr(_Network), D, ptr(_Dominance))
            self._range = bind(
                "caprange", ptr(_Transient), ptr(_Sample), N, ptr(_Interval), N, ptr(_Range)
            )
        except AttributeError as exc:
            raise ValueError("Missing C++17 unknown-load kernel") from exc

    @staticmethod
    def _call(fn, *args):
        detail = ct.create_string_buffer(256)
        code = fn(*args, detail, len(detail))
        if code:
            message = detail.value.decode("utf-8", "replace") or "Unknown-load calculation failed"
            if code == 1:
                raise ValueError(message)
            if code == 4:
                raise UnsupportedBoard("capacitance_subdivision_limit", message)
            if code == 5:
                raise UnsupportedBoard("capacitance_time_screen", message)
            raise ArithmeticError(message)

    def reduce_ports(self, f, s, z, case):
        f = _freq(f)
        s = np.require(s, dtype=np.complex128, requirements=["C", "A"])
        if s.shape[-3:] != (len(f), 4, 4) or not 1 <= s.size // (16 * len(f)) <= 128:
            raise ValueError("Invalid frequency grid or four-port matrix")
        args = _Fixed(
            z,
            case.source_ohm,
            case.far1.r_ohm,
            case.far1.c_pf,
            case.other_victim.r_ohm,
            case.other_victim.c_pf,
            1 if case.receiver == "near2" else 3,
        )
        a = np.empty(s.shape[:-2], dtype=np.complex128)
        b = np.empty_like(a)
        checks = (D * 2)()
        self._call(
            self._reduce,
            args,
            _ptr(f),
            len(f),
            a.size // len(f),
            _ptr(s),
            2 * s.size,
            _ptr(a),
            _ptr(b),
            2 * a.size,
            checks,
        )
        info = {"max_fixed_condition_inf": checks[0], "max_fixed_residual": checks[1]}
        return Reduced(f, z, a, b, info)

    def parallel_rc(self, net, load):
        data = _network(net)
        coeff = np.empty((3, data.count), np.complex128)
        out = _Scan()
        self._call(
            self._rc,
            data,
            load.r_ohm or 0.0,
            load.min_pf,
            load.max_pf,
            _ptr(coeff),
            2 * coeff.size,
            out,
        )
        endpoints = [out.low.export()]
        if load.min_pf != load.max_pf:
            endpoints.append(out.high.export())
        curve = _NativeCurve(net.f, *coeff, out.mesh + out.extent, self)
        return {"worst": out.worst.export(), "endpoints": endpoints}, out.checks(net), curve

    def passive_disk(self, net, load):
        out = _Scan()
        self._call(self._disk, _network(net), load.max_reflection, out)
        metrics = {"worst": out.worst.export(disk=True), "matched_receiver": out.low.export(disk=True)}
        return metrics, out.checks(net), None

    def window(self, curve, lo, hi):
        bounds, point = (D * 2)(), _Point()
        self._call(self._window, _curve(curve), lo, hi, bounds, point)
        return tuple(bounds), point.export()

    def compare_range(self, left, right, load, *, budget=255):
        if type(budget) is not int or not 1 <= budget <= 4095:
            raise ValueError("Expected a budget of 1 to 4095 interval checks")
        out = _Pair()
        self._call(self._compare_rc, _curve(left), _curve(right), load.min_pf, load.max_pf, budget, out)
        checks = {
            "checked_intervals": out.checked,
            "budget": budget,
            "resolved_intervals": out.resolved,
            "unresolved_intervals": out.unresolved,
            "witnesses": [item.export() for item in out.witnesses[: out.witness_count]],
        }
        if not out.sign:
            why = "load_reversal" if out.witness_count > 1 else "load_direction_unresolved"
            return None, [why], checks
        metrics = {
            "direction": "lower" if out.sign < 0 else "higher",
            "delta_window_v_per_v": [out.lower, out.upper],
        }
        return metrics, [], checks

    def compare_disk(self, left, right, rho):
        out = _Dominance()
        self._call(self._compare_disk, _network(left), _network(right), rho, out)
        checks = {
            "positive_points_including_midpoints": out.positive,
            "dc_tie": bool(out.dc_tie),
            "short_allowed": rho == 1.0,
            "candidate_over_baseline": out.forward.export(),
            "baseline_over_candidate": out.reverse.export(),
        }
        if not out.sign:
            return None, ["passive_dominance_unresolved"], checks
        bound = out.forward if out.sign < 0 else out.reverse
        metrics = {
            "direction": "never_higher" if out.sign < 0 else "never_lower",
            "smaller_over_larger_max": bound.upper,
            "critical_frequency_hz": bound.critical,
        }
        return metrics, [], checks

    def caprange(self, req, model, grid, wrap_floor):
        """Supply three physical networks. The full adaptive search runs in C++."""
        job = model.job
        bins = int(grid.bandwidth_hz * grid.dt_s * grid.nfft) + 1
        freq = np.arange(bins) / (grid.dt_s * grid.nfft)
        matrices = []
        for lines in (model.lines, model.coarse, model.small_domain):
            modal = modal_network(lines, freq, job.reference_ohm, job.loss, lane="transfer")
            matrices.append(_array(single_ended(modal), np.complex128, (bins, 4, 4)))
        times = _array(grid.times_ps, np.float64, (len(grid.times_ps),))
        load = job.victim
        args = _Transient(
            grid.nfft,
            bins,
            len(times),
            matrices[0].size * 2,
            _ptr(times),
            *map(_ptr, matrices),
            grid.dt_s,
            grid.sigma_s,
            job.edge.rise_ps,
            job.edge.incident_v,
            job.reference_ohm,
            load.near.resistance_ohm,
            load.near.capacitance_pf,
            load.far.resistance_ohm,
            req.min_pf,
            load.far.capacitance_pf,
            req.max_pf,
            req.window.start_ps,
            req.window.stop_ps,
            wrap_floor,
            job.settings.step_atol,
            req.resolution_v,
            int(req.window.port == "far"),
            req.max_intervals,
        )
        pts = (_Sample * (req.max_intervals + 1))()
        cells = (_Interval * req.max_intervals)()
        out = _Range()
        self._call(self._range, args, pts, len(pts), cells, len(cells), out)
        budget, limit = "not_requested", req.window.limit_v
        if limit is not None:
            budget = (
                "within"
                if out.screened_ceiling_v <= limit
                else "exceeded"
                if out.screened_floor_v > limit
                else "uncertain"
            )

        def export(rows):
            return [{k: getattr(row, k) for k, _ in row._fields_} for row in rows]

        result = {
            "peak_lower_v": out.peak_lower_v,
            "peak_upper_v": out.peak_upper_v,
            "peak_witness_pf": pts[out.peak_index].pf,
            "peak_at_ps": pts[out.peak_index].peak_at_ps,
            "screened_witness_pf": pts[out.screened_index].pf,
            "screened_floor_v": out.screened_floor_v,
            "screened_ceiling_v": out.screened_ceiling_v,
            "worst_case_budget": budget,
            "points": export(pts[: out.intervals + 1]),
            "intervals": export(cells[: out.intervals]),
        }
        return result, out.determinant_floor, out.screen
