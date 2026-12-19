"""Build the optional C++17 shared library or independent PDN sweep example."""

from __future__ import annotations

import argparse
import platform
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def build(compiler: str | None = None, *, directory: Path | None = None, example: bool = False) -> Path:
    cc = compiler or shutil.which("g++") or shutil.which("clang++") or shutil.which("cl")
    if not cc:
        raise RuntimeError("A local C++17 compiler is required. See docs/native.md")
    out = directory or ROOT / "build" / "pdn"
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    ext = {"Windows": ".dll", "Darwin": ".dylib"}.get(platform.system(), ".so")
    target = out / (
        ("pdn_example.exe" if ext == ".dll" else "pdn_example") if example else "pcbphys_pdn" + ext
    )
    folder = ROOT / "native" / "pdn"
    files = ["pcbphys_pdn.cpp", "plane_pair.cpp", "adaptive.cpp"]
    files.append("example_plane.cpp" if example else "scan_api.cpp")
    sources = [str(folder / name) for name in files]
    if Path(cc).stem.lower() in ("cl", "clang-cl"):
        args = [
            "/nologo",
            "/MT" if example else "/LD",
            "/W4",
            "/O2",
            "/std:c++17",
            "/EHsc",
            "/fp:precise",
            "/DPCBPHYS_EXPORT",
            *sources,
            "/link",
            "/OUT:" + str(target),
        ]
    else:
        args = [
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-Wpedantic",
            "-DPCBPHYS_EXPORT",
        ]
        if not example:
            args.append("-dynamiclib" if ext == ".dylib" else "-shared")
        if ext == ".dll":
            args.extend(["-static-libgcc", "-static-libstdc++"])
        elif not example:
            args.extend(["-fPIC", "-fvisibility=hidden"])
        args.extend([*sources, "-o", str(target)])
    subprocess.run([str(cc), *args], check=True, cwd=out)
    if not target.is_file():
        raise RuntimeError("Compiler exited successfully without producing the requested binary")
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", help="C++ compiler, e.g. g++, clang++, cl")
    parser.add_argument("--directory", type=Path, help="Output directory, defaults to build/pdn")
    parser.add_argument(
        "--example", action="store_true", help="Build pdn_example instead of the shared library"
    )
    opts = parser.parse_args()
    print(build(opts.compiler, directory=opts.directory, example=opts.example))
