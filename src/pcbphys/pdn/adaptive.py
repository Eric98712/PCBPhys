"""Optional C++17 adaptive scan extension. The base block ABI remains independent."""

from __future__ import annotations

import ctypes as ct
import weakref
from functools import lru_cache, partial

import numpy as np

from .cavity import Unsupported
from .schema import PdnTask
from .sweep import MAX_POINTS, Samples

_D = ct.c_double
_U = ct.c_uint32
_Array = ct.POINTER(_D)


def _fields(type_, names):
    return [(name, type_) for name in names.split()]


class _Plane(ct.Structure):
    _fields_ = _fields(_D, "x y width height gap er loss power_copper return_copper rho")


class _Port(ct.Structure):
    _fields_ = _fields(_D, "x y width height")


class _Shunt(ct.Structure):
    _fields_ = [("port", _U), *_fields(_D, "r l c")]


class _Probe(ct.Structure):
    _fields_ = [
        *_fields(_U, "observe drive count"),
        ("knots", _Array),
        *_fields(_D, "value step"),
    ]


class _Summary(ct.Structure):
    _fields_ = [
        *_fields(_U, "decision peak worst ambiguous"),
        ("witness", ct.c_int32),
        ("change", _D),
    ]


class _Result(ct.Structure):
    _fields_ = [
        *_fields(_U, "points probes base iterations count nx ny"),
        *_fields(_D, "residual reciprocity last_change adjacent_drop ratio_increase"),
        ("hz", _Array),
        ("samples", _Array),
        ("summaries", ct.POINTER(_Summary)),
        ("storage", ct.c_void_p),
    ]


_EXCLUSIONS = {
    10: ("thin_gap", "Thin parallel-plane or port-size condition failed"),
    11: ("modal_budget", "Increase the spatial budget or reduce the frequency band"),
    12: ("frequency_budget", "Split the sweep into smaller bands"),
    13: ("peak_budget", "Split the band to isolate peaks and fast phase rotations"),
    14: ("frequency_seeds", "Unresolved resonance seeds"),
    15: ("network_failure", "Could not obtain a finite plane and termination response"),
    16: ("passivity_or_residual", "Network passivity, reciprocity or residual check failed"),
}


def _check(status):
    if status in _EXCLUSIONS:
        raise Unsupported(*_EXCLUSIONS[status])
    if status:
        raise RuntimeError(f"C++ PDN scan rejected its inputs or failed (status {status})")


class _Model:
    def __init__(self, pointer, free):
        self.pointer = pointer
        self.release = weakref.finalize(self, free, pointer)


def _model(create, free, plane, ports, stop, modes):
    rectangles = (_Port * len(ports))(*[_Port(*row) for row in ports])
    ptr = ct.c_void_p()
    _check(create(ct.byref(_Plane(*plane)), rectangles, len(ports), stop, modes, ct.byref(ptr)))
    if not ptr.value:
        raise RuntimeError("Native solver returned an empty model")
    return _Model(ptr, free)


def _arguments(job):
    idx = {p.id: i for i, p in enumerate(job.ports)}
    branches = (_Shunt * len(job.shunts))()
    for i, b in enumerate(job.shunts):
        branches[i] = _Shunt(idx[b.port], b.r_mohm, b.l_nh, b.c_nf or 0.0)
    probes = (_Probe * len(job.probes))()
    for i, p in enumerate(job.probes):
        args = idx[p.observe], idx[p.drive]
        if isinstance(p.target_mohm, list):
            knots = (_D * (2 * len(p.target_mohm)))(*(a for k in p.target_mohm for a in (k.hz, k.mohm)))
            # ctypes keeps each array alive via the pointer stored in the structure.
            probes[i] = _Probe(*args, len(p.target_mohm), knots, 0, 0)
        elif p.target_mohm is not None:
            probes[i] = _Probe(*args, 0, None, p.target_mohm, 0)
        else:
            probes[i] = _Probe(*args, 0, None, p.budget_mv, p.step_a)
    return branches, probes


def _unpack(out, job):
    n, p = out.points, out.probes
    if not (
        2 <= out.base <= n <= MAX_POINTS
        and p == len(job.probes)
        and 3 <= out.iterations <= 8
        and out.hz
        and out.samples
        and out.summaries
        and out.storage
    ):
        raise RuntimeError("Inconsistent native PDN result dimensions")
    # Copy before releasing the independent C snapshot. No live array points into a DLL.
    f = np.ctypeslib.as_array(out.hz, shape=(n,)).copy()
    values = np.ctypeslib.as_array(out.samples, shape=(n, p, 4)).copy()
    z = values[:, :, 0] + 1j * values[:, :, 1]
    bounds, goals = values[:, :, 2], values[:, :, 3]
    if not (
        f[0] == job.sweep.start_hz
        and f[-1] == job.sweep.stop_hz
        and np.all(f[1:] > f[:-1])
        and np.all(np.isfinite(z))
        and np.all(bounds >= 0)
        and np.all(np.isfinite(goals))
        and np.all(goals > 0)
        and 0 <= out.residual <= 1e-9
    ):
        raise Unsupported("network_failure", "Invalid native numerical data")
    checks = {
        "max_scaled_residual": out.residual,
        "reciprocity_error_ohm": out.reciprocity,
        "passivity_check": "shifted_hermitian_cholesky",
        "frequency_backend": "cpp17_adaptive_v1",
        "base_points": out.base,
        "points": n,
        "peak_iterations": out.iterations,
        "peak_last_change_relative": out.last_change,
        "peak_adjacent_drop_relative": out.adjacent_drop,
        "peak_rtol": job.settings.peak_rtol,
        "largest_ratio_increase_over_base": out.ratio_increase,
        "dynamic_modes": out.count,
        "highest_mode_xy": [out.nx, out.ny],
        "continuous_band_proof": False,
    }
    changes = []
    decisions = []
    for i in range(p):
        v = out.summaries[i]
        if not (
            v.decision <= 2
            and v.peak < n
            and v.worst < n
            and -1 <= v.witness < n
            and v.ambiguous <= n
            and np.isfinite(v.change)
        ):
            raise RuntimeError("Inconsistent native PDN summary indices")
        changes.append(v.change)
        decisions.append((("pass", "fail", "inconclusive")[v.decision], v.ambiguous, v.witness))
    return Samples(f, z, bounds, goals), checks, changes, decisions


class NativeSweep:
    """Immutable, bounded model cache. Each call owns an independent snapshot."""

    def __init__(self, lib):
        abi = lib.pcbphys_pdn_scan_abi
        abi.argtypes, abi.restype = [], _U
        if abi() != 1:
            raise ValueError("Unsupported PCBPhys adaptive scan ABI")
        create, free = lib.pcbphys_pdn_model_new, lib.pcbphys_pdn_model_free
        create.argtypes = [ct.POINTER(_Plane), ct.POINTER(_Port), _U, _D, _U, ct.POINTER(ct.c_void_p)]
        create.restype = ct.c_int
        free.argtypes, free.restype = [ct.c_void_p], None
        self.model = lru_cache(maxsize=8)(partial(_model, create, free))
        self.scan = lib.pcbphys_pdn_scan
        self.scan.argtypes = [
            ct.c_void_p,
            ct.POINTER(_Shunt),
            _U,
            ct.POINTER(_Probe),
            _U,
            _D,
            _U,
            _D,
            ct.POINTER(_Result),
        ]
        self.scan.restype = ct.c_int
        self.free = lib.pcbphys_pdn_scan_free
        self.free.argtypes, self.free.restype = [ct.POINTER(_Result)], None

    def __call__(self, job: PdnTask):
        p = job.plane
        plane = (*p.origin_mm, *p.size_mm, p.dielectric_mm, p.er, p.tan_delta, *p.copper_um, p.rho_ohm_m)
        ports = tuple((*v.at_mm, *v.size_mm) for v in job.ports)
        # Hold the reference even if another thread evicts the model while the GIL is released.
        model = self.model(plane, ports, job.sweep.stop_hz, job.settings.modes)
        branches, probes = _arguments(job)
        result = _Result()
        try:
            _check(
                self.scan(
                    model.pointer,
                    branches,
                    len(branches),
                    probes,
                    len(probes),
                    job.sweep.start_hz,
                    job.sweep.points_per_decade,
                    job.settings.peak_rtol,
                    ct.byref(result),
                )
            )
            return _unpack(result, job)
        finally:
            if result.storage:
                self.free(ct.byref(result))
