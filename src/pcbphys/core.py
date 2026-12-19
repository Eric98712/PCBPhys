"""Opt-in C++17 backend shared by the PCBPhys entry points.

A trusted host supplies the binary. Tasks cannot select libraries. The active
backend is local to an execution context and always restored, even on error.
"""

from __future__ import annotations

import ctypes as ct
import hashlib
import json
import sys
from contextlib import contextmanager
from contextvars import ContextVar
from functools import cached_property, lru_cache
from pathlib import Path
from threading import RLock

_active: ContextVar[NativeCore | None] = ContextVar("pcbphys_core", default=None)
_ABI = {"core": 1, "field": 1, "loads": 1, "si": 1, "pdn": 2, "pdn_scan": 1}
_SYMBOLS = {
    "signal": "create destroy stats project rlgc modal ports inspect grid step peaks tdr window",
    "coupling": "create destroy stats modes scatter decompose",
    "field": "solve inductance cache_create cache_destroy cache_info cache_clear solve_cached",
    "loads": "reduce rc disk window compare_rc compare_disk caprange",
    "dc": "solve refine fields upper flux",
    "si": "make_plan network eye",
    "pdn": "terminate block model_new model_free scan scan_free",
    "kicad": "records",
}


def current() -> NativeCore | None:
    return _active.get()


def provenance() -> dict:
    core = current()
    return {} if core is None else {"backend": core.identity}


@contextmanager
def backend(core):
    """Pin baseline and candidate to the same backend, including reference-only studies."""
    token = _active.set(core)
    try:
        yield core
    finally:
        _active.reset(token)


def run_cli(parser, argv, handler, *subcommands) -> int:
    """Parse trusted host options before opening any task or reading any JSONL."""
    help_text = "Use a trusted unified C++17 PCBPhys shared library for this process"
    parser.add_argument("--core", type=Path, help=help_text)
    for command in subcommands:
        command.add_argument("--core", dest="sub_core", type=Path, help=help_text)
    args = parser.parse_args(argv)
    local = getattr(args, "sub_core", None)
    path = local or args.core
    if not path:
        return handler(args, parser)
    if (local and args.core) or getattr(args, "native", None) or getattr(args, "eye_native", None):
        parser.error("Choose a single --core library or the separate --native/--eye-native options")
    try:
        host = NativeCore(path)
    except (OSError, ValueError, RuntimeError) as exc:
        print(json.dumps({"status": "invalid", "detail": str(exc)[:500]}), file=sys.stderr)
        return 2
    with host.activate():
        return handler(args, parser)


class _Kernel(cached_property):
    """Publish one ABI binding per host, even on concurrent first use in Python 3.12+."""

    def __get__(self, instance, owner=None):
        if instance is None:
            return self
        with instance._lock:
            return super().__get__(instance, owner)


class NativeCore:
    """Own a checked library, per-host section caches and bounded incremental state."""

    def __init__(self, path: str | Path):
        self.path = Path(path).resolve(strict=True)
        if not self.path.is_file() or self.path.suffix.lower() not in {".dll", ".so", ".dylib"}:
            raise ValueError("Provide a trusted PCBPhys core shared library")
        self.identity = "cpp17/core1:" + hashlib.sha256(self.path.read_bytes()).hexdigest()
        self.lib = ct.CDLL(str(self.path))
        self._hashes = {}
        self._lock = RLock()
        try:
            for family, version in _ABI.items():
                abi = getattr(self.lib, f"pcbphys_{family}_abi")
                abi.restype, abi.argtypes = ct.c_uint32, []
                if abi() != version:
                    raise ValueError(f"Unsupported PCBPhys {family} ABI")
            for family, symbols in _SYMBOLS.items():
                for symbol in symbols.split():
                    getattr(self.lib, f"pcbphys_{family}_{symbol}")
        except AttributeError as exc:
            raise ValueError("Expected a unified PCBPhys core library (ABI 1)") from exc

    def snapshot(self, key, builder):
        """One source snapshot per host. Restart after changing solver code."""
        with self._lock:
            if key not in self._hashes:
                self._hashes[key] = builder()
            return self._hashes[key]

    def activate(self):
        """Dispatch in this context only. No fallback to a different numerical backend."""
        return backend(self)

    @_Kernel
    def field(self):
        from .si.field_native import FieldKernel

        return FieldKernel(self)

    @_Kernel
    def symmetric(self):
        from .si.analysis import _extract_section

        @lru_cache(maxsize=256)
        def extract(*args, **kwargs):
            with self.activate():
                return _extract_section(*args, **kwargs)

        return extract

    @_Kernel
    def dc(self):
        from .dc_native import DcKernel

        return DcKernel(self)

    @_Kernel
    def loads(self):
        from .loads.native import LoadKernel

        return LoadKernel(self)

    @_Kernel
    def signal(self):
        from .si.native import SignalKernel

        return SignalKernel(self)

    @_Kernel
    def coupling(self):
        from .coupling.native import CouplingKernel

        return CouplingKernel(self)

    @_Kernel
    def eye(self):
        from .eye.native import NativeEye

        eye = NativeEye(self.path)
        eye.backend = self.identity
        return eye

    @_Kernel
    def pdn(self):
        from .pdn.native import NativeTermination

        pdn = NativeTermination(self.path)
        pdn.backend = self.identity
        return pdn

    @_Kernel
    def planes(self):
        from .planes.native import PlaneKernel

        return PlaneKernel(self)

    @_Kernel
    def transients(self):
        from .bounce.native import TransientKernel

        return TransientKernel(self)

    @_Kernel
    def geometry(self):
        from .incremental import GeometryCache

        return GeometryCache(self)

    def cache_info(self) -> dict:
        """Per-instance counts. Never part of a numerical result or its hash."""
        stats = {"symmetric": self.symmetric.cache_info(), **self.field.cache_info()}
        return {
            **{k: dict(v._asdict()) for k, v in stats.items()},
            **self.geometry.stats(),
            **self.signal.stats(),
            **self.coupling.stats(),
            **self.dc.stats(),
        }

    def clear_cache(self) -> None:
        """Reset initialized kernels between jobs. Evaluators own their own result caches."""
        with self._lock:
            loaded = self.__dict__.copy()
        if "symmetric" in loaded:
            loaded["symmetric"].cache_clear()
        for key in ("field", "pdn", "planes"):
            if key in loaded:
                loaded[key].clear_cache()
        for key in ("geometry", "signal", "coupling", "dc"):
            if key in loaded:
                loaded[key].clear()
