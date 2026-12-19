"""Bindings between each paired timing run, its driver, core sources and binary."""

from __future__ import annotations

import os
from hashlib import sha256
from pathlib import Path

from pcbphys.contract import digest

ROOT = Path(__file__).resolve().parents[1]
HEADERS = (
    "pcbphys.hpp",
    "pcbphys_core.h",
    "core/checked.hpp",
    "core/coupling.hpp",
    "core/export.h",
    "core/fft.hpp",
    "core/incremental.hpp",
    "core/pcbphys_coupling.h",
    "core/pcbphys_signal.h",
    "core/records.h",
    "core/sampling.hpp",
    "core/signal.hpp",
    "dc/pcbphys_dc.h",
    "field/field_detail.hpp",
    "field/pcbphys_field.h",
    "loads/common.hpp",
    "loads/pcbphys_loads.h",
    "pdn/adaptive.hpp",
    "pdn/pcbphys_pdn.h",
    "pdn/pcbphys_scan.h",
    "pdn/plane_pair.hpp",
    "si/channel.hpp",
    "si/pcbphys_si.h",
    "si/period.hpp",
    "planes/pcbphys_planes.h",
    "thermal/pcbphys_thermal.h",
    "transients/pcbphys_transients.h",
)


def code(path):
    return sha256(Path(path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def sources():
    root = ROOT / "native"
    manifest = root / "sources.txt"
    paths = [root / item for item in manifest.read_text(encoding="ascii").splitlines()]
    paths.extend(root / item for item in HEADERS)
    paths.extend([manifest, ROOT / "tools/build_core.py", root / "CMakeLists.txt"])
    return digest({p.relative_to(ROOT).as_posix(): code(p) for p in paths})


def provenance(driver):
    return {
        "driver_sha256": code(driver),
        "identity_script_sha256": code(__file__),
        "native_sources_sha256": sources(),
        "hardware_validation": "not_established",
        "thread_limits": {
            name: os.getenv(name)
            for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")
        },
    }
