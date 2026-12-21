"""Package the curated local work product and check all archived file hashes."""

from __future__ import annotations

import argparse
import hashlib
import io
import tempfile
import tomllib
import zipfile
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[1]
VERSION = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
BASE = f"PCBPhys-{VERSION}"
WHEEL = f"dist/pcbphys-{VERSION}-py3-none-any.whl"
# The original pre-public desktop archive lacks the later distribution files.
# Permit only these exact bytes. A repacked file must pass the current gates.
LEGACY_060 = "39dba860db9f1222eca0f3cde4b6f13a36ea9520e9b20dc8cd33c559a07b2e46"
PUBLIC_060 = "2f079664a7ef8e7492ff0a1d357a3ad59ad4ce29c4488caee8da843987512c26"
PUBLIC_FILES = {
    "LICENSE",
    "THIRD_PARTY.md",
    "CONTRIBUTING.md",
    "GUIDE.md",
    "README.en.md",
    ".gitattributes",
    "examples/compare_routes.py",
    "tests/test_public_example.py",
    "docs/spacing.svg",
    "tools/readme_figure.py",
}
# The optional unified solver is source-only. List even the test programs so
# no local CAD data, dependency trees or machine-specific builds are shipped.
CORE_FILES = {
    "native/CMakeLists.txt",
    "native/sources.txt",
    "native/pcbphys.hpp",
    "native/pcbphys_core.h",
    *(
        f"native/{group}/{name}"
        for group, names in {
            "core": (
                "abi.cpp checked.hpp coupling.cpp coupling.hpp coupling_api.cpp examples/line.cpp "
                "export.h fft.cpp fft.hpp incremental.hpp pcbphys_coupling.h pcbphys_signal.h "
                "ports.cpp records.cpp records.h sampling.cpp sampling.hpp signal.cpp signal.hpp "
                "signal_api.cpp tests/test_buffers.c tests/test_core.cpp"
            ),
            "dc": "dc.cpp pcbphys_dc.h tests/test_dc.c",
            "field": (
                "cache.cpp coating.cpp field.cpp field_detail.hpp modes.cpp pcbphys_field.h "
                "tests/test_lapack.cpp"
            ),
            "loads": "caprange.cpp common.hpp frequency.cpp pcbphys_loads.h tests/test_loads.c",
            "planes": "planes.cpp pcbphys_planes.h test_planes.c",
            "thermal": "thermal.cpp pcbphys_thermal.h test_thermal.c",
            "transients": "transients.cpp pcbphys_transients.h test_transients.c",
        }.items()
        for name in names.split()
    ),
    *(
        f"src/pcbphys/{name}.py"
        for name in (
            "_native",
            "core",
            "coupling/native",
            "dc_mesh",
            "dc_native",
            "incremental",
            "loads/native",
            "si/field_native",
            "si/native",
        )
    ),
    "tests/conftest.py",
    "tests/test_core_evidence.py",
    "tests/test_core_incremental.py",
    *(f"tests/test_{name}_native.py" for name in ("core", "signal", "coupling", "dc", "field", "load")),
    "tools/build_core.py",
    "tools/core_audit.py",
    "benchmarks/core_meta.py",
    *(f"benchmarks/{name}_native.py" for name in ("core", "field", "dc", "load")),
    *(f"docs/native-{name}.md" for name in ("core", "field", "dc", "loads")),
    *(f"artifacts/core/{name}.json" for name in ("signal", "field", "dc", "loads")),
}
# Keep even the examples opt-in. The surrounding folders can contain private
# projects, user-specific simulation tasks or reports made from a real design.
REVIEW_FILES = {
    "examples/jlceda/Probe/Probe.eprj3",
    "examples/jlceda/review.jsonl",
    *(f"examples/jlceda/{name}.jlc" for name in ("control", "pair", "plane", "slot", "step")),
    *(
        f"examples/jlceda/Probe/pcb/{name}.epcb2"
        for name in ("Control", "Pair", "Plane", "Slot", "Step")
    ),
    *(f"examples/pdn/{name}.pdn" for name in ("budget", "cavity", "shared")),
    *(
        f"examples/eye/{name}.eye"
        for name in (
            "buried-6",
            "buried-6-gap",
            "closed",
            "control",
            "lossy",
            "split",
            "step",
            "surface-4",
        )
    ),
    "native/pdn/CMakeLists.txt",
    "native/pdn/pcbphys_pdn.cpp",
    "native/pdn/pcbphys_pdn.h",
    "native/pdn/test_pdn.cpp",
    "native/pdn/plane_pair.cpp",
    "native/pdn/plane_pair.hpp",
    "native/pdn/example_plane.cpp",
    "native/pdn/test_plane.cpp",
    "native/pdn/adaptive.cpp",
    "native/pdn/adaptive.hpp",
    "native/pdn/scan_api.cpp",
    "native/pdn/pcbphys_scan.h",
    "native/pdn/test_scan.c",
    "native/pdn/test_adaptive.cpp",
    *(
        f"native/si/{name}"
        for name in (
            "CMakeLists.txt",
            "channel.hpp",
            "channel.cpp",
            "period.hpp",
            "period.cpp",
            "eye.cpp",
            "api.cpp",
            "pcbphys_si.h",
            "example.cpp",
            "test_api.c",
            "test_channel.cpp",
        )
    ),
    "artifacts/eye/reference.json",
    "artifacts/eye/native.json",
    "docs/native-si.md",
    "artifacts/pdn/reference.json",
    "artifacts/pdn/backend.json",
    "artifacts/pdn/standalone.json",
    "artifacts/pdn/adaptive.json",
    "artifacts/review/index.html",
    "artifacts/review/latency.json",
    "artifacts/review/results.json",
    "artifacts/review/review.jsonl",
    "artifacts/review/step.png",
    "artifacts/review/plane.png",
    "benchmarks/external/eye_spice.py",
    "benchmarks/eye_native.py",
    "benchmarks/external/pdn_reference.py",
    "benchmarks/pdn_backend.py",
    "benchmarks/pdn_standalone.py",
    "benchmarks/pdn_adaptive.py",
    "benchmarks/review_latency.py",
    "tools/build_pdn.py",
    "tools/build_si.py",
    "tools/review_demo.py",
    "tools/review_browser_check.py",
    "tools/review_inspector.html",
    "tools/review_audit.py",
    *(
        f"src/pcbphys/{group}/{module}.py"
        for group, modules in {
            "eye": ("analysis", "cli", "markers", "native", "report", "schema", "sections", "signal"),
            "jlceda": ("extract", "geometry", "reader", "report", "schema"),
            "pdn": (
                "adaptive",
                "analysis",
                "cavity",
                "contract",
                "html",
                "native",
                "network",
                "schema",
                "sweep",
            ),
            "review": ("stream",),
        }.items()
        for module in ("__init__", "__main__", *modules)
    ),
    *(f"docs/{name}.md" for name in ("eye", "jlceda", "native", "pdn", "pdn-reference", "review")),
    *(
        f"tests/test_{name}.py"
        for name in (
            "eye_contract",
            "eye_native",
            "eye_ngspice",
            "eye_physics",
            "jlceda",
            "pdn",
            "pdn_native",
            "pdn_reference",
            "review_demo",
            "review_stream",
        )
    ),
}
# Only the published, synthetic assembly fixture belongs in a future archive.
# Older 0.7 archives predate this group and remain independently verifiable.
ASSEMBLY_FILES = {
    "src/pcbphys/adaptive.py",
    "src/pcbphys/jlceda/assembly.py",
    "src/pcbphys/jlceda/layout.py",
    "src/pcbphys/jlceda/windows.py",
    "examples/board/assembly/Placed.epcb2",
    "examples/board/assembly/placed.json",
    "tests/test_adaptive.py",
    "tests/test_board_assembly.py",
}
# A separate group keeps previously published archives independently verifiable.
ROUTE_FILES = {
    "docs/route.md",
    "examples/board/assembly/Tree.epcb2",
    "examples/board/assembly/tree.json",
    "examples/board/assembly/via-route.json",
    "benchmarks/external/route_spice.py",
    "tests/test_board_route.py",
    "tests/test_route_network.py",
    "tests/test_route_session.py",
    "tests/test_route_reference.py",
    "src/pcbphys/board/routes.py",
    *(
        f"src/pcbphys/board/route_{part}.py"
        for part in [
            "export",
            "graph",
            "layout",
            "model",
            "network",
            "reference",
            "report",
            "schema",
            "session",
            "vias",
            "windows",
        ]
    ),
}
ENGINEERING_FILES = {
    "docs/engineering.md",
    "tests/test_board_kicad_layout.py",
    "tests/test_board_mesh_policy.py",
    "src/pcbphys/board/mesh_policy.py",
    *(
        f"src/pcbphys/board/kicad_{part}.py"
        for part in ["channel", "curves", "lands", "layout", "obstacles"]
    ),
}
MAGNETIC_FILES = {
    "docs/magnetic.md",
    "benchmarks/magnetic_reference.py",
    "examples/board/magnetic.json",
    "examples/board/magnetic-via.json",
    "examples/board/magnetic-six.json",
    "tests/test_board_magnetic.py",
    "tests/test_magnetic_kernel.py",
    "src/pcbphys/board/magnetic.py",
    *(
        f"src/pcbphys/board/magnetic_{part}.py"
        for part in ["grid", "kernel", "model", "sparse", "report"]
    ),
}
PHYSICS_FILES = {
    "docs/mixed.png",
    *(
        f"src/pcbphys/{group}/{name}.py"
        for group, names in {
            "board": "analysis dc discovery report schema",
            "planes": "analysis contract fem native schema sensitivity",
            "thermal": "analysis contract electrical grid native schema",
            "bounce": "native polynomial schema",
            "emi": "fields schema",
            "devices": "catalog fit schema",
            "calibration": "four_wire schema",
            "physics": "common",
        }.items()
        for name in ("__init__", "__main__", *names.split())
    ),
    *(
        f"examples/{group}/{name}"
        for group, names in {
            "board": "mixed.json via.json kicad.json Mixed.epcb2 Via.epcb2",
            "planes": "polygon.json rectangle.json sensitivity.json",
            "thermal": "plate.thermal hotspot.thermal electrothermal.thermal kicad-via.thermal supply-4.thermal supply-6.thermal",
            "bounce": "shared.json",
            "emi": "return.json",
            "devices": "decap.json shunt.json reference.s1p",
            "calibration": "windings.json",
        }.items()
        for name in names.split()
    ),
    "examples/physics.jsonl",
    "tools/physics_replay.py",
    "tools/physics_audit.py",
    *(
        f"tests/test_{name}.py"
        for name in (
            "board07",
            "board07_boundaries",
            "thermal",
            "planes",
            "planes_native",
            "bounce07",
            "emi07",
            "calibration07",
            "devices07",
            "physics07",
            "physics_evidence",
        )
    ),
    *(
        f"benchmarks/{name}.py"
        for name in (
            "board07",
            "planes_reference",
            "thermal_reference",
            "external/return_spice",
            "calibration_reference",
        )
    ),
    *(
        f"artifacts/physics/{name}"
        for name in (
            "mixed.json",
            "mixed.html",
            "mixed.s2p",
            "kicad.s4p",
            "responses.jsonl",
            "reference.json",
        )
    ),
    *(
        f"docs/{name}.md"
        for name in (
            "board",
            "planes",
            "thermal",
            "transients",
            "devices",
            "calibration",
            "v0.7",
        )
    ),
}
ALLOWED = {
    "src/pcbphys": {".py"},
    "tests": {".py"},
    "docs": {".md", ".json", ".png", ".svg", ".txt"},
    "examples": {
        ".py",
        ".json",
        ".range",
        ".resistance",
        ".md",
        ".kicad_mod",
        ".kicad_pcb",
        ".drc-report",
        ".png",
    },
    "benchmarks": {".py", ".csv", ".json", ".svg"},
    "tools": {".py", ".html"},
    "validation": {".md", ".txt", ".s1p", ".s2p", ".json", ".png", ".csv", ".py"},
}
# Artifacts and fixtures not belonging to the public examples can include
# real project reports, measurements or frozen predictions. Use a whitelist.
COUPLING_EVIDENCE = {
    "coupling/index.html",
    "coupling/preview.png",
    "coupling/mobile.png",
    "coupling/summary.json",
    "coupling/evaluations.jsonl",
    "coupling/coating.jsonl",
    "coupling/native-tasks.jsonl",
    "coupling/variations.json",
    "coupling/timing.json",
    "coupling/loads.json",
    "coupling/loads.jsonl",
    "coupling/loads.png",
    "coupling/loads-timing.json",
    "coupling/candidates-timing.json",
    *(
        f"coupling/candidates/{name}.jsonl"
        for name in ("boards", "boards-rc", "boards-passive", "lengths", "sections")
    ),
    "coupling/reference/loads.npz",
    "coupling/reference/loads-ac.json",
    "coupling/reference/loads-dominance.json",
    "coupling/reference/loads-direct.json",
    "coupling/reference/loads-wave.json",
    "coupling/reference/termination-plan.json",
    "coupling/reference/termination-results.json",
    "coupling/reference/termination-frequency.json",
    *(
        f"coupling/reference/{item}.json"
        for item in (
            "native",
            "windows",
            "p2",
            "direct",
            "ngspice",
            "touchstone",
            "fullwave",
            "multiport",
            "public-fields",
            "ranking-fields",
            "ranking",
        )
    ),
    "coupling/reference/ngspice.npz",
    *(
        f"coupling/{name}.s4p"
        for name in (
            "partial-4",
            "partial-4-wide",
            "stepped-4",
            "inner-6",
            "contiguous",
            "separated",
            "varying",
        )
    ),
    *(
        f"coupling/reference/fdtd/{name}-{level}{port}.{ext}"
        for name in ("partial-4", "partial-4-wide")
        for level in ("coarse", "medium", "fine")
        for port in ("", "-p2", "-p3", "-p4")
        for ext in ("json", "xml", "npz")
    ),
    "coupling/reference/partial-4-fdtd.s4p",
    "coupling/reference/partial-4-wide-fdtd.s4p",
    "coupling/reference/spacing.capture",
    "coupling/reference/spacing-next.json",
    "coupling/reference/spacing-fext.json",
    "coupling/reference/survey-plan.json",
    "coupling/reference/survey-fields.json",
    "coupling/reference/survey-results.json",
    "coupling/reference/survey-refinement.json",
    "coupling/reference/extent-fields.json",
    "coupling/reference/extent-results.json",
}
MULTILAYER_EVIDENCE = {
    "multilayer/index.html",
    "multilayer/preview.png",
    "multilayer/mobile.png",
    "multilayer/windows.png",
    "multilayer/summary.json",
    "multilayer/evaluations.jsonl",
    "multilayer/native-tasks.jsonl",
    "multilayer/timing.json",
    "multilayer/compare.json",
    "multilayer/caprange-buried-6.json",
    "multilayer/caprange-buried-6-wide.json",
    "multilayer/stackup-4.json",
    "multilayer/stackup-6.json",
    "multilayer/reference/native.json",
    "multilayer/reference/windows.json",
    "multilayer/reference/window-fields.json",
    "multilayer/reference/window-timing.json",
    *(
        f"multilayer/reference/inner/cm5-in{n}-{label}.json"
        for n in (2, 3)
        for label in ("unknown", "4.45", "4.60")
    ),
    "multilayer/reference/dc.json",
    "multilayer/reference/triangles.json",
    "multilayer/reference/sampling.json",
    "multilayer/reference/ngspice.npz",
    "multilayer/reference/ngspice.json",
    "multilayer/reference/fullwave.json",
    "multilayer/reference/launch.json",
    "multilayer/reference/modes.json",
    "multilayer/reference/via.json",
    *(
        f"multilayer/{name}.s4p"
        for name in ("buried-4", "buried-6", "buried-6-wide", "surface-4", "surface-6")
    ),
    *(
        f"multilayer/reference/fdtd/buried-{n}-{mode}-{mesh}.{ext}"
        for n in (4, 6)
        for mode in ("even", "odd")
        for mesh in ("coarse", "middle", "fine", "dense", "wider", "longer")
        for ext in ("json", "xml", "npz")
    ),
    *(
        f"multilayer/reference/launch-fdtd/buried-{n}-{mode}-{grid}.{ext}"
        for n, grid in (
            (4, "middle-x30"),
            (6, "middle-x24"),
            (6, "middle-x30"),
            (6, "middle-x42"),
            (6, "fine-x30"),
            (6, "dense-x30"),
        )
        for mode in ("even", "odd")
        for ext in ("json", "xml", "npz")
    ),
    *(
        f"multilayer/reference/via-fdtd/{topology}-{n}.{ext}"
        for topology in ("near", "far", "double")
        for n in (2, 4, 6)
        for ext in ("json", "xml", "npz")
    ),
}
EVIDENCE = {
    *COUPLING_EVIDENCE,
    *MULTILAYER_EVIDENCE,
    "stream/caprange-pair.json",
    "stream/caprange-wide.json",
    "stream/caprange-check.json",
    "stream/caprange-timing.json",
    "stream/ngspice-caprange.npz",
    "stream/caprange.html",
    "stream/caprange.png",
    "stream/examples.jsonl",
    "stream/windows.jsonl",
    "stream/windows.json",
    "stream/ngspice-windows.npz",
    "stream/index.html",
    "stream/preview.png",
    "stream/timing.json",
    "loop/timing.json",
    "loop/reference/tail.json",
    *(
        f"loop/reference/tail-fdtd/base2_{side}.{ext}"
        for side in ("slot", "solid")
        for ext in ("json", "xml")
    ),
    "loop/index.html",
    "loop/preview.png",
    "loop/reports/slot-offset.html",
    "loop/reports/via-skew.html",
    "loop/reports/via-missing.html",
    "loop/reference/independent.json",
    "loop/reference/fullwave.json",
    "loop/reference/pulse.json",
    *(
        f"loop/reference/slow-fdtd/{name}.{ext}"
        for name in (
            "near2",
            "far2",
            "double2",
            "skew2",
            "base2_slot",
            "base2_solid",
            "thick2_slot",
            "thick2_solid",
        )
        for ext in ("xml", "json")
    ),
    "loop/reference/vna-lines.json",
    "loop/reference/survey.json",
    "loop/observation/two_port_slot.s2p",
    "loop/observation/two_port_solid.s2p",
    "loop/observation/manifest.json",
    "loop/observation/result.json",
    *(
        f"loop/reference/coupon-fdtd/{name}_{plane}.{ext}"
        for name in ("thick2", "thick4", "sheet4", "thick8", "sheet8")
        for plane in ("solid", "slot")
        for ext in ("xml", "json")
    ),
    *(
        f"loop/reference/fdtd/{name}_{plane}.{ext}"
        for name in ("base2", "base4", "base6", "larger_box", "longer", "short_slot", "two_port")
        for plane in ("solid", "slot")
        for ext in ("xml", "json")
    ),
    *(
        f"loop/reference/via-fdtd/{name}{n}.{ext}"
        for name in ("near", "far", "skew", "double")
        for n in (2, 4, 6)
        for ext in ("xml", "json")
    ),
    "si/timing.json",
    "si/index.html",
    "si/preview.png",
    "si/reference/coupled.json",
    "si/reference/rectangular.json",
    "si/reference/touchstone.json",
    "si/reference/vna.json",
    "si/reference/ngspice.json",
    "si/spice/step.cir",
    "si/spice/control.cir",
    "si/spice/pair.cir",
    "si/spice/wide.cir",
    "si/spice/sampling.cir",
    "si/spice/sampling-control.cir",
    *(
        f"si/spice/{key}-{n}.cir"
        for key in ("step", "control", "pair", "wide", "sampling", "sampling-control")
        for n in (40, 80)
    ),
    "si/step.s2p",
    "si/control.s2p",
    "si/lossy.s2p",
    "si/pair.s4p",
    "si/wide.s4p",
    "si/stripline.s4p",
    "batch.json",
    "coil_replay.json",
    "coupon_sweep.json",
    "return_sweep.json",
    "crosscheck.json",
    "dc-via-drc.json",
    "shell.json",
    "windings.json",
    "analog.json",
    "throughput.json",
    "strip.npz",
    "shared-return.html",
    "shared-return.png",
    "mobile-preview.png",
    "density-preview.png",
    "installed.json",
    "index.html",
    "overview.png",
    "checks.json",
    "quality.json",
    "compare/strip.json",
    "compare/constriction.json",
    "compare/side_notch.json",
    "compare/slot.json",
    "compare/result_abstain.json",
    "compare/result_equivalent.json",
    "compare/result_left_lower.json",
    "bounds/c0_scenarios.json",
    "bounds/c0_adaptive.json",
    "bounds/adaptive_summary.json",
    "bounds/c0_refinements.json",
    "bounds/c0_width_1.json",
    "bounds/c0_width_2.json",
    "bounds/c0_width_3.json",
    "bounds/compare_1uv.json",
    "bounds/compare_5uv.json",
    "bounds/strip.json",
    "bounds/kelvin_terminal.json",
    "bounds/four_wire.json",
    "bounds/four_wire_shell.json",
    "bounds/return_coupon.json",
    "bounds/return_coupon_fine.json",
    "bounds/return_power.json",
    "bounds/return_analog.json",
    "bounds/return_opposed.json",
    "bounds/return_power_adaptive.json",
    "bounds/return_analog_adaptive.json",
    "bounds/return_opposed_adaptive.json",
    "bounds/return_coupon_adaptive.json",
    "bounds/return_limits_adaptive.json",
    "bounds/return_limits_6uv_adaptive.json",
    "bounds/return_limits.json",
    "bounds/return_limits_fine.json",
    "bounds/return_limits_6uv.json",
    "bounds/batch.json",
    "bounds/bridge_basis.json",
    "bounds/bridge_limits.json",
    "bounds/resistor_check.json",
}
EXAMPLE_DIRS = {"kicad", "coupon", "ranges", "return_coupon", "si", "loop", "multilayer", "coupling"}


def checksum(blob):
    return hashlib.sha256(blob).hexdigest()


def payload():
    paths = {
        *PUBLIC_FILES,
        *REVIEW_FILES,
        *CORE_FILES,
        *PHYSICS_FILES,
        *ASSEMBLY_FILES,
        *ROUTE_FILES,
        *MAGNETIC_FILES,
        *ENGINEERING_FILES,
        "README.md",
        "pyproject.toml",
        ".gitignore",
        WHEEL,
        "validation/measurements/mtrl/LICENSE",
        "validation/.gitattributes",
        "validation/.gitignore",
        "examples/evaluations.jsonl",
        "examples/sampling-windows.jsonl",
        "examples/multilayer/evaluations.jsonl",
        "examples/coupling/tasks.jsonl",
        "examples/coupling/coating.jsonl",
        "examples/coupling/loads/passive.load",
        "examples/coupling/loads/band.load",
        "examples/coupling/loads/spacing.load",
        "examples/coupling/loads/requests.jsonl",
        "examples/coupling/candidates/boards.jsonl",
        "examples/coupling/candidates/sections.jsonl",
        "examples/coupling/candidates/lengths.jsonl",
    }
    for folder, suffixes in ALLOWED.items():
        for path in (ROOT / folder).rglob("*"):
            rel = path.relative_to(ROOT)
            if not path.is_file() or path.is_symlink() or not path.resolve().is_relative_to(ROOT):
                continue
            if any(x.startswith((".", "~", "_autosave-")) or x == "__pycache__" for x in rel.parts):
                continue
            if folder == "examples" and len(rel.parts) > 2 and rel.parts[1] not in EXAMPLE_DIRS:
                continue
            if path.suffix.lower() in suffixes or path.name == "fp-lib-table":
                paths.add(rel.as_posix())
    evidence = set(EVIDENCE)
    for name in paths:
        p = PurePosixPath(name)
        if (
            name.startswith("examples/")
            and p.suffix == ".json"
            and (len(p.parts) == 2 or p.parts[1] in EXAMPLE_DIRS)
        ):
            family = p.parts[1]
            evidence.add(
                family + "/" + p.name if family in {"si", "loop", "multilayer", "coupling"} else p.name
            )
        elif name.startswith("examples/ranges/") and p.suffix == ".range":
            evidence.add("ranges/" + p.stem + ".json")
    paths.update("artifacts/" + k for k in evidence)
    blobs = {name: (ROOT / name).read_bytes() for name in sorted(paths)}
    # Wheels and checkout must ship exactly the same modules.
    with zipfile.ZipFile(io.BytesIO(blobs[WHEEL])) as wheel:
        modules = {
            k: v.replace(b"\r\n", b"\n") for k, v in blobs.items() if k.startswith("src/pcbphys/")
        }
        installed = {
            "src/" + file: wheel.read(file).replace(b"\r\n", b"\n")
            for file in wheel.namelist()
            if file.endswith(".py")
        }
        if installed != modules:
            raise ValueError("Wheel sources differ from src. Rebuild the wheel")
        metadata = wheel.read(f"pcbphys-{VERSION}.dist-info/METADATA").replace(b"\r\n", b"\n")
        license_path = f"pcbphys-{VERSION}.dist-info/licenses/LICENSE"
        if (
            wheel.read(license_path) != blobs["LICENSE"]
            or b"License-Expression: GPL-3.0-only" not in metadata.partition(b"\n\n")[0].splitlines()
        ):
            raise ValueError("Wheel must include the GPL-3.0-only license and metadata")
        if metadata.partition(b"\n\n")[2] != blobs["README.md"].replace(b"\r\n", b"\n"):
            raise ValueError("Wheel project description differs from README. Rebuild the wheel")
    return blobs


def verify(archive):
    with zipfile.ZipFile(archive) as z:
        if z.testzip() is not None:
            raise ValueError("Corrupt archive member")
        names = z.namelist()
        if len({n.casefold() for n in names}) != len(names):
            raise ValueError("Duplicate member name")
        manifest_name = BASE + "/SHA256SUMS"
        # Only these two byte-identical historical distributions can be
        # checked under the previous root without the 0.7 feature inventory.
        if manifest_name not in names:
            if "PCBPhys-0.6.0/SHA256SUMS" in names and checksum(Path(archive).read_bytes()) in (
                LEGACY_060,
                PUBLIC_060,
            ):
                return len(names) - 1
            raise ValueError("Missing release manifest or unsupported archive version")
        sums = z.read(manifest_name).decode("utf-8").splitlines()
        expected = {}
        for row in sums:
            value, name = row.split("  ", 1)
            expected[BASE + "/" + name] = value
        if len(expected) != len(sums) or set(names) != set(expected) | {manifest_name}:
            raise ValueError("Archive manifest does not match file list")
        for name, digest in expected.items():
            relative = PurePosixPath(name)
            if relative.parts[0] != BASE or ".." in relative.parts or "\\" in name or ":" in name:
                raise ValueError("Invalid member name")
            if checksum(z.read(name)) != digest:
                raise ValueError(f"Hash check failed for {name}")
        # A core checkout always includes the original standalone backends.
        has_core = any(BASE + "/" + name in expected for name in CORE_FILES)
        if has_core or any(BASE + "/" + name in expected for name in REVIEW_FILES):
            for key in sorted(REVIEW_FILES | CORE_FILES if has_core else REVIEW_FILES):
                if BASE + "/" + key not in expected:
                    raise ValueError(f"Missing {key}")
        if not all(BASE + "/" + name in expected for name in PUBLIC_FILES):
            raise ValueError("Missing required public distribution files")
        if any(BASE + "/" + name in expected for name in ASSEMBLY_FILES):
            for key in sorted(ASSEMBLY_FILES):
                if BASE + "/" + key not in expected:
                    raise ValueError(f"Missing {key}")
        if any(BASE + "/" + name in expected for name in ROUTE_FILES):
            for key in sorted(ROUTE_FILES | ASSEMBLY_FILES):
                if BASE + "/" + key not in expected:
                    raise ValueError(f"Missing {key}")
        if any(BASE + "/" + name in expected for name in ENGINEERING_FILES):
            for key in sorted(ENGINEERING_FILES):
                if BASE + "/" + key not in expected:
                    raise ValueError(f"Missing {key}")
        if any(BASE + "/" + name in expected for name in MAGNETIC_FILES):
            for key in sorted(MAGNETIC_FILES):
                if BASE + "/" + key not in expected:
                    raise ValueError(f"Missing {key}")
        for key in sorted(PHYSICS_FILES | CORE_FILES | REVIEW_FILES):
            if BASE + "/" + key not in expected:
                raise ValueError(f"Missing {key}")
        for key in (
            "README.md",
            WHEEL,
            "src/pcbphys/coupling/field.py",
            "src/pcbphys/coupling/network.py",
            "src/pcbphys/coupling/solve.py",
            "src/pcbphys/feedback/__init__.py",
            "src/pcbphys/feedback/__main__.py",
            "src/pcbphys/loads/__init__.py",
            "src/pcbphys/loads/__main__.py",
            "src/pcbphys/loads/network.py",
            "src/pcbphys/loads/dominance.py",
            "src/pcbphys/loads/paired.py",
            "src/pcbphys/loads/report.py",
            "src/pcbphys/loads/schema.py",
            "src/pcbphys/loads/stream.py",
            "src/pcbphys/s4p/__init__.py",
            "src/pcbphys/s4p/__main__.py",
            "src/pcbphys/s4p/schema.py",
            "src/pcbphys/s4p/reader.py",
            "tools/s4p_replay.py",
            "tests/test_s4p.py",
            "docs/s4p.md",
            "docs/s4p.request.schema.json",
            "docs/s4p.result.schema.json",
            "examples/coupling/loads/passive.load",
            "examples/coupling/loads/band.load",
            "examples/coupling/loads/spacing.load",
            "examples/coupling/loads/requests.jsonl",
            "examples/coupling/candidates/boards.jsonl",
            "examples/coupling/candidates/sections.jsonl",
            "examples/coupling/candidates/lengths.jsonl",
            "src/pcbphys/feedback/stream/__init__.py",
            "src/pcbphys/feedback/stream/__main__.py",
            "src/pcbphys/feedback/stream/schema.py",
            "tests/test_candidate_stream.py",
            "benchmarks/candidate_feedback.py",
            "tools/candidate_replay.py",
            "docs/candidates.md",
            "docs/feedback.stream.request.schema.json",
            "docs/feedback.stream.result.schema.json",
            "benchmarks/loads_direct.py",
            "benchmarks/loads_dominance.py",
            "benchmarks/loads_circuit.py",
            "benchmarks/loads_feedback.py",
            "benchmarks/loads_wave.py",
            "benchmarks/loads_terminations.py",
            "benchmarks/loads_frequency.py",
            "tests/test_loads_terminations.py",
            "tests/test_loads_frequency.py",
            "tests/test_loads_wave.py",
            "benchmarks/external/coupling_loads.py",
            "tools/loads_replay.py",
            "tools/loads_audit.py",
            "docs/loads.md",
            "docs/loads.task.schema.json",
            "docs/loads.result.schema.json",
            "docs/loads.stream.request.schema.json",
            "docs/loads.stream.result.schema.json",
            "tests/test_loads_stream.py",
            "tests/test_loads.py",
            "tests/test_load_dominance.py",
            "examples/coupling/ranking/length-44.json",
            "examples/coupling/ranking/length-46.json",
            "docs/coupling.md",
            "docs/coupling-validation.md",
            "docs/coupling.task.schema.json",
            "docs/coupling.result.schema.json",
            "examples/coupling/tasks.jsonl",
            "examples/coupling/coating.jsonl",
            "examples/coupling/intrinsic.json",
            "examples/coupling/boards/generate.py",
            "examples/coupling/boards/partial-4.kicad_pcb",
            "examples/coupling/boards/fp-lib-table",
            "examples/coupling/boards/SIPorts.pretty/End_0.4.kicad_mod",
            "benchmarks/coupling_native.py",
            "benchmarks/coupling_windows.py",
            "benchmarks/coupling_feedback.py",
            "benchmarks/coupling_ranking.py",
            "benchmarks/coupling_survey.py",
            "benchmarks/coupling_survey_fields.py",
            "benchmarks/coupling_refinement.py",
            "benchmarks/coupling_extent_fields.py",
            "benchmarks/coupling_extent.py",
            "tests/test_coupling_survey.py",
            "benchmarks/coupling_reference.py",
            "benchmarks/coupling_wave.py",
            "benchmarks/coupling_multiport.py",
            "benchmarks/external/coupling_fdtd.py",
            "benchmarks/external/coupling_extra.py",
            "benchmarks/external/coupling_spice.py",
            "tests/test_coupling.py",
            "tests/test_coupling_contract.py",
            "tests/test_coupling_multiport.py",
            "tools/coupling_replay.py",
            "tools/coupling_repeat.py",
            "tools/coupling_view.py",
            "tools/coupling_viewer.template.html",
            "tools/coupling_browser_check.py",
            "tools/coupling_audit.py",
            *("artifacts/" + key for key in sorted(COUPLING_EVIDENCE)),
            "src/pcbphys/stackup.py",
            "src/pcbphys/si/multilayer.py",
            "src/pcbphys/transition.py",
            "docs/transition.task.schema.json",
            "docs/transition.result.schema.json",
            "docs/multilayer.md",
            "docs/multilayer-validation.md",
            "docs/native-windows.md",
            "benchmarks/external/multilayer_fdtd.py",
            "benchmarks/external/multilayer_launch_fdtd.py",
            "benchmarks/external/multilayer_via_fdtd.py",
            "benchmarks/external/multilayer_spice.py",
            "benchmarks/multilayer_reference.py",
            "benchmarks/multilayer_dc.py",
            "benchmarks/multilayer_sampling.py",
            "benchmarks/multilayer_wave.py",
            "benchmarks/multilayer_launch.py",
            "benchmarks/multilayer_modes.py",
            "benchmarks/multilayer_via.py",
            "benchmarks/multilayer_native.py",
            "benchmarks/multilayer_native_timing.py",
            "benchmarks/multilayer_window_fields.py",
            "tools/line_windows.py",
            "tools/kicad_window_capture.py",
            "tests/test_native_windows.py",
            "tests/test_multilayer_maxwell.py",
            "tools/multilayer_replay.py",
            "tools/multilayer_view.py",
            "tools/multilayer_viewer.template.html",
            "tools/multilayer_browser_check.py",
            "tools/multilayer_audit.py",
            "examples/multilayer/evaluations.jsonl",
            "examples/multilayer/boards/generate.py",
            "examples/multilayer/boards/fp-lib-table",
            "examples/multilayer/boards/SIPorts.pretty/End_0.4.kicad_mod",
            "examples/multilayer/boards/buried-6.kicad_pcb",
            "examples/multilayer/boards/supply-4.kicad_pcb",
            "examples/multilayer/boards/hop-6.kicad_pcb",
            "examples/multilayer/buried-6.range",
            "examples/multilayer/buried-6-wide.range",
            "artifacts/multilayer/buried-6-gap.json",
            "artifacts/multilayer/supply-6-shell.json",
            "artifacts/multilayer/transition-hop-6.json",
            "artifacts/multilayer/barrel-6-near-2.json",
            *("artifacts/" + key for key in sorted(MULTILAYER_EVIDENCE)),
            "examples/coupon/fp-lib-table",
            "examples/si/boards/fp-lib-table",
            "examples/si/boards/split.kicad_pcb",
            "examples/loop/boards/fp-lib-table",
            "examples/loop/boards/via-near.kicad_pcb",
            "docs/loop.md",
            "src/pcbphys/caprange/__init__.py",
            "src/pcbphys/caprange/__main__.py",
            "src/pcbphys/caprange/transfer.py",
            "src/pcbphys/caprange/search.py",
            "src/pcbphys/caprange/schema.py",
            "examples/si/near100-pair.range",
            "examples/si/near100-wide.range",
            "artifacts/stream/caprange.html",
            "artifacts/stream/caprange.png",
            "artifacts/stream/caprange-pair.json",
            "artifacts/stream/caprange-wide.json",
            "artifacts/stream/caprange-timing.json",
            "artifacts/stream/caprange-check.json",
            "artifacts/stream/ngspice-caprange.npz",
            "docs/caprange.md",
            "docs/caprange.request.schema.json",
            "docs/caprange.result.schema.json",
            "benchmarks/external/caprange_spice.py",
            "benchmarks/caprange_check.py",
            "tools/caprange_viewer.template.html",
            "tools/caprange_replay.py",
            "tools/caprange_audit.py",
            "src/pcbphys/stream/__main__.py",
            "src/pcbphys/stream/result.py",
            "src/pcbphys/stream/sampling.py",
            "tools/sampling_viewer.template.html",
            "tools/sampling_browser_check.py",
            "benchmarks/external/sampling_spice.py",
            "benchmarks/stream_windows.py",
            "docs/sampling.md",
            "examples/sampling-windows.jsonl",
            "artifacts/stream/windows.jsonl",
            "artifacts/stream/windows.json",
            "artifacts/stream/ngspice-windows.npz",
            "artifacts/stream/index.html",
            "artifacts/stream/preview.png",
            "src/pcbphys/stream/__init__.py",
            "tools/stream_replay.py",
            "tools/stream_audit.py",
            "benchmarks/stream_throughput.py",
            "docs/stream.md",
            "docs/stream.request.schema.json",
            "docs/stream.result.schema.json",
            "examples/evaluations.jsonl",
            "artifacts/stream/examples.jsonl",
            "artifacts/stream/timing.json",
            "docs/loop-validation.md",
            "docs/loop-physics.md",
            "docs/loop-lab.md",
            "docs/loop-trial.example.json",
            "docs/loop.trial.schema.json",
            "tools/loop_lab.py",
            "artifacts/loop/index.html",
            "tools/loop_report.py",
            "tools/loop_report.template.html",
            "artifacts/loop/reports/slot-offset.html",
            "artifacts/loop/reports/via-skew.html",
            "artifacts/loop/reports/via-missing.html",
            "artifacts/loop/reference/fullwave.json",
            "artifacts/loop/reference/pulse.json",
            "artifacts/loop/reference/tail.json",
            "artifacts/loop/reference/tail-fdtd/base2_solid.json",
            "artifacts/loop/reference/tail-fdtd/base2_slot.xml",
            "benchmarks/external/long_tail_fdtd.py",
            "benchmarks/loop_tail.py",
            "artifacts/loop/reference/slow-fdtd/thick2_slot.xml",
            "artifacts/loop/reference/slow-fdtd/near2.json",
            "benchmarks/external/slow_pulse_fdtd.py",
            "benchmarks/loop_pulse.py",
            "artifacts/loop/reference/vna-lines.json",
            "artifacts/loop/reference/survey.json",
            "artifacts/loop/reference/via-fdtd/skew4.xml",
            "artifacts/loop/reference/via-fdtd/skew6.xml",
            "artifacts/loop/reference/coupon-fdtd/thick8_slot.xml",
            "artifacts/loop/reference/coupon-fdtd/sheet8_slot.json",
            "artifacts/loop/reference/fdtd/base6_slot.json",
            "artifacts/loop/observation/two_port_solid.s2p",
            "docs/si.md",
            "docs/si-validation.md",
            "artifacts/si/index.html",
            "artifacts/si/reference/vna.json",
            "artifacts/si/reference/ngspice.json",
            "artifacts/si/spice/sampling.cir",
            "artifacts/si/step.s2p",
            "artifacts/si/pair.s4p",
            "validation/measurements/mtrl/LICENSE",
        ):
            if BASE + "/" + key not in expected:
                raise ValueError(f"Missing {key}")
        return len(expected)


def build():
    from pcbphys.contract import decode
    from tools.audit import audit

    checks = audit()
    for kind in ("installed", "checks", "quality"):
        entry = decode((ROOT / f"artifacts/{kind}.json").read_bytes())
        if entry.get("status") != "ok" or any(
            entry.get(key) != checks[key]
            for key in [
                "code_sha256",
                "si_code_sha256",
                "loop_code_sha256",
                "stream_code_sha256",
                "caprange_code_sha256",
                "coupling_code_sha256",
                "feedback_code_sha256",
                "candidate_code_sha256",
                "loads_code_sha256",
                "s4p_code_sha256",
                "eye_code_sha256",
                "pdn_code_sha256",
                "jlceda_code_sha256",
                "review_code_sha256",
                "physics_code_sha256",
            ]
        ):
            raise ValueError(f"Refresh {kind} for this source version")
        if kind == "checks" and entry != checks:
            raise ValueError("Stale saved audit results")
        if kind in {"quality", "installed"} and entry.get("core_backend") != checks["core"]["backend"]:
            raise ValueError(f"Repeat {kind} with the benchmarked core library")
    blobs = payload()
    blobs["SHA256SUMS"] = "".join(f"{checksum(b)}  {k}\n" for k, b in blobs.items()).encode()
    target = ROOT / (BASE + ".zip")
    with tempfile.TemporaryDirectory(dir=ROOT) as scratch:
        stage = Path(scratch) / target.name
        with zipfile.ZipFile(stage, "w") as archive:
            for name, content in blobs.items():
                info = zipfile.ZipInfo(BASE + "/" + name, date_time=(2026, 12, 19, 0, 0, 0))
                info.create_system = 3
                info.external_attr = 0o100644 << 16
                archive.writestr(info, content, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
        verify(stage)
        stage.replace(target)
    digest = checksum(target.read_bytes())
    target.with_suffix(".zip.sha256").write_text(f"{digest}  {target.name}\n", encoding="ascii")
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", type=Path, help="Only check an existing archive, standard library only"
    )
    args = parser.parse_args()
    target = args.check or build()
    print(
        f"{target.name}: {verify(target)} files, {target.stat().st_size:,} bytes, SHA256 {checksum(target.read_bytes())}"
    )
