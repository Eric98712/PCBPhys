"""Optional C++17 channel backend. Library selection belongs to the host process."""

from __future__ import annotations

import ctypes as ct
import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..si.network import Line
from ..si.schema import Broadband, Lossless
from .signal import UnresolvedEye, eye_metrics, prbs7


def _doubles(names):
    return [(name, ct.c_double) for name in names.split()]


class _Line(ct.Structure):
    _fields_ = [
        *_doubles("length_mm width_mm thickness_mm"),
        ("lm", ct.c_double * 2),
        ("cm", ct.c_double * 2),
        ("sub", ct.c_double * 2),
    ]


class _Medium(ct.Structure):
    _fields_ = [
        *_doubles("reference_ohm rho_ohm_m return_factor tan_delta reference_hz low_hz high_hz"),
        ("modes", ct.c_uint32),
        ("faces", ct.c_uint32),
    ]


class _Drive(ct.Structure):
    _fields_ = [
        *_doubles("bitrate_bps rise_ps incident_v"),
        ("min_samples_per_ui", ct.c_uint32),
    ]


class _Plan(ct.Structure):
    _fields_ = [
        *_doubles("spacing_hz tail_fraction"),
        ("samples_per_ui", ct.c_uint32),
        ("bins", ct.c_uint32),
        ("lower_bins", ct.c_uint32),
    ]


class _Section(ct.Structure):
    _fields_ = _doubles("nominal_ohm mesh_ohm extent_ohm flight_ps")


class _Change(ct.Structure):
    _fields_ = _doubles("waveform_v height_v signed_height_v width_ui")


class _Result(ct.Structure):
    _fields_ = [
        *_doubles("min_high_v max_low_v left_ui right_ui"),
        *_doubles("nominal_flight_ps dc_transmission period_mean_v"),
        *_doubles("max_singular_value unitarity_max_abs mesh_s_change_abs extent_s_change_abs"),
        ("change", _Change * 5),
        ("min_high_bit", ct.c_uint32),
        ("max_low_bit", ct.c_uint32),
        ("missed_bits", ct.c_uint32),
    ]


@dataclass(frozen=True)
class Sampling:
    bits: np.ndarray
    samples_per_ui: int
    frequency_hz: np.ndarray
    check_bins: int
    tail_abs: float


def _status(code):
    if code == 0:
        return
    if code == 1:
        raise ValueError("Invalid native SI parameters or array shape")
    if code == 3:
        raise UnresolvedEye(
            "sampling_budget",
            "Resolving the edge at 32 samples per rise would exceed 4096 samples per UI",
        )
    if code == 4:
        raise UnresolvedEye("no_ac_harmonics", "Input bandwidth lies below the PRBS fundamental")
    if code == 5:
        raise UnresolvedEye("native_resource", "Unable to allocate native SI workspace")
    raise ArithmeticError("Native SI numerical failure")


def _drive(job):
    edge = job.channel.edge
    return _Drive(job.bitrate_bps, edge.rise_ps, edge.incident_v, job.samples_per_ui)


def _medium(modes, ref, loss):
    value = _Medium(reference_ohm=ref, modes=modes)
    if isinstance(loss, Broadband):
        for name in (
            "rho_ohm_m",
            "return_factor",
            "tan_delta",
            "reference_hz",
            "low_hz",
            "high_hz",
            "faces",
        ):
            setattr(value, name, getattr(loss, name))
    elif not isinstance(loss, Lossless):
        raise TypeError("Unknown transmission line loss model")
    return value


def _lines(groups, modes):
    n = len(groups[0])
    if not 1 <= n <= 128 or modes not in (1, 2) or any(len(g) != n for g in groups):
        raise ValueError("Invalid section or mode count")
    lines = (_Line * (len(groups) * n))()
    for i, group in enumerate(groups):
        for k, line in enumerate(group):
            native = lines[i * n + k]
            native.length_mm = line.length_mm
            native.width_mm = line.width_mm
            native.thickness_mm = line.thickness_mm
            for target, values in ((native.lm, line.lm), (native.cm, line.cm), (native.sub, line.sub)):
                if values.shape != (modes,) or np.iscomplexobj(values):
                    raise ValueError("Expected real modal parameters with consistent dimensions")
                target[:modes] = values
    return lines


class NativeEye:
    """An explicitly selected library. No board, waveform or model state is retained."""

    def __init__(self, path: str | Path):
        file = Path(path).resolve(strict=True)
        if not file.is_file() or file.suffix.lower() not in {".dll", ".so", ".dylib"}:
            raise ValueError("Provide the path to a trusted PCBPhys SI shared library")
        self.backend = "cpp17/si1:" + hashlib.sha256(file.read_bytes()).hexdigest()
        self.lib = ct.CDLL(str(file))
        try:
            abi = self.lib.pcbphys_si_abi
            abi.restype = ct.c_uint32
            abi.argtypes = []
            if abi() != 1:
                raise ValueError("Unsupported PCBPhys SI C ABI")
            self._plan = self.lib.pcbphys_si_make_plan
            self._network = self.lib.pcbphys_si_network
            self._eye = self.lib.pcbphys_si_eye
        except AttributeError as exc:
            raise ValueError("Expected a PCBPhys SI shared library with ABI 1") from exc
        self._plan.argtypes = [ct.POINTER(_Drive), ct.POINTER(_Plan)]
        prefix = [ct.POINTER(_Medium), ct.POINTER(_Line), ct.c_size_t]
        self._network.argtypes = [*prefix, ct.c_void_p, ct.c_size_t, ct.c_void_p, ct.c_size_t]
        self._eye.argtypes = [
            *prefix,
            ct.POINTER(_Drive),
            ct.POINTER(_Result),
            ct.POINTER(_Section),
            ct.c_size_t,
            ct.c_void_p,
            ct.c_size_t,
        ]
        for func in (self._plan, self._network, self._eye):
            func.restype = ct.c_int

    def plan(self, job) -> Sampling:
        p = _Plan()
        _status(self._plan(_drive(job), p))
        if (
            p.samples_per_ui not in (64, 128, 256, 512, 1024, 2048, 4096)
            or not 0 <= p.lower_bins <= p.bins < 65536
            or not p.bins
        ):
            raise ArithmeticError("Invalid native sampling plan")
        return Sampling(
            prbs7(),
            p.samples_per_ui,
            p.spacing_hz * np.arange(p.bins + 1),
            p.lower_bins,
            p.tail_fraction,
        )

    def network(self, lines: list[Line], frequency_hz, reference_ohm: float, loss) -> np.ndarray:
        """Complex power-wave S[frequency,out,in]. Near conductors precede far conductors."""
        if not lines or np.iscomplexobj(frequency_hz):
            raise ValueError("Expected at least one line and real frequencies")
        f = np.require(frequency_hz, dtype=np.float64, requirements=["A", "C"])
        if f.ndim != 1 or not 1 <= f.size <= 65536:
            raise ValueError("Expected a vector with 1 to 65536 frequencies")
        modes = lines[0].lm.size
        data = _lines([lines], modes)
        medium = _medium(modes, reference_ohm, loss)
        out = np.empty((f.size, 2 * modes, 2 * modes), dtype=np.complex128)
        _status(
            self._network(medium, data, len(data), f.ctypes.data, f.size, out.ctypes.data, 2 * out.size)
        )
        return out

    def waveforms(self, job, model, plan, checks):
        """Evaluate the nominal and perturbed periods on the same fixed clock."""
        channel = model.job
        data = _lines((model.lines, model.coarse, model.small_domain), channel.lines)
        material = _medium(channel.lines, channel.reference_ohm, channel.loss)
        drive = _drive(job)
        r = _Result()
        sections = (_Section * len(model.lines))()
        period = np.empty(127 * plan.samples_per_ui)
        _status(
            self._eye(
                material,
                data,
                len(data),
                drive,
                r,
                sections,
                len(sections),
                period.ctypes.data,
                period.size,
            )
        )
        metrics = eye_metrics(
            r.min_high_v,
            r.max_low_v,
            r.min_high_bit,
            r.max_low_bit,
            r.missed_bits,
            None if r.missed_bits else r.left_ui,
            None if r.missed_bits else r.right_ui,
            job.ui_ps,
        )
        labels = ("mesh", "extent", "lower_band", "sampling_0", "sampling_1")
        checks.update(
            max_singular_value=r.max_singular_value,
            reciprocity_max_abs=0.0,  # reciprocal two-ports by construction
            unitarity_max_abs=None if material.faces else r.unitarity_max_abs,
            dc_transmission=r.dc_transmission,
            nominal_flight_ps=r.nominal_flight_ps,
            period_mean_v=r.period_mean_v,
            period_mean_expected_v=r.dc_transmission * drive.incident_v / 254,
            mesh_s_change_abs=r.mesh_s_change_abs,
            extent_s_change_abs=r.extent_s_change_abs,
            sensitivity={
                label: {field: getattr(delta, field) for field, _ in _Change._fields_}
                for label, delta in zip(labels, r.change, strict=True)
            },
        )
        values = [(s.nominal_ohm, s.mesh_ohm, s.extent_ohm, s.flight_ps) for s in sections]
        return period, metrics, values
