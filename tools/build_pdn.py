"""Build just the optional C++17 termination kernel using the local toolchain."""

from __future__ import annotations

import argparse
import platform
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def build(compiler: str | None = None, *, directory: Path | None = None) -> Path:
    cc = compiler or shutil.which("g++") or shutil.which("clang++") or shutil.which("cl")
    if not cc:
        raise RuntimeError("A local C++17 compiler is required. See docs/pdn.md")
    out = directory or ROOT / "build" / "pdn"
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    ext = {"Windows": ".dll", "Darwin": ".dylib"}.get(platform.system(), ".so")
    dll = out / ("pcbphys_pdn" + ext)
    source = ROOT / "native" / "pdn" / "pcbphys_pdn.cpp"
    if Path(cc).stem.lower() in ("cl", "clang-cl"):
        args = [
            "/nologo",
            "/LD",
            "/W4",
            "/O2",
            "/std:c++17",
            "/EHsc",
            "/fp:precise",
            "/DPCBPHYS_EXPORT",
            str(source),
            "/link",
            "/OUT:" + str(dll),
        ]
    else:
        args = [
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-Wpedantic",
            "-DPCBPHYS_EXPORT",
            "-dynamiclib" if ext == ".dylib" else "-shared",
        ]
        if ext == ".dll":
            args.extend(["-static-libgcc", "-static-libstdc++"])
        else:
            args.extend(["-fPIC", "-fvisibility=hidden"])
        args.extend([str(source), "-o", str(dll)])
    subprocess.run([str(cc), *args], check=True, cwd=out)
    if not dll.is_file():
        raise RuntimeError("Compiler exited successfully without producing the library")
    return dll


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", help="C++ compiler, e.g. g++, clang++, cl")
    print(build(parser.parse_args().compiler))
