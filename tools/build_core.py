"""Build the unified PCBPhys C++17 solver. No network access without --fetch-eigen."""

from __future__ import annotations

import argparse
import hashlib
import os
import platform
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[1]
NATIVE = ROOT / "native"
EIGEN = ROOT / "build" / "deps" / "eigen"
ARCHIVE = "https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz"
SHA256 = "8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72"
SUFFIX = {"Windows": ".dll", "Darwin": ".dylib"}.get(platform.system(), ".so")


def fetch_eigen() -> Path:
    """Unpack only Eigen's public headers and notices after checking the upstream archive."""
    if (EIGEN / "Eigen" / "Sparse").is_file():
        return EIGEN
    EIGEN.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=EIGEN.parent) as folder:
        base = Path(folder)
        archive = base / "eigen.tar.gz"
        with urllib.request.urlopen(ARCHIVE, timeout=60) as response:
            payload = response.read(5 << 20)
        if hashlib.sha256(payload).hexdigest() != SHA256:
            raise RuntimeError("Eigen 3.4.0 archive hash mismatch")
        archive.write_bytes(payload)
        target = base / "headers"
        with tarfile.open(archive, "r:gz") as src:
            for item in src:
                parts = PurePosixPath(item.name).parts
                if not item.isfile() or len(parts) < 2 or parts[0] != "eigen-3.4.0":
                    continue
                if parts[1] not in {"Eigen", "COPYING.MPL2", "COPYING.README"}:
                    continue
                dest = target.joinpath(*parts[1:])
                if not dest.resolve().is_relative_to(target.resolve()):
                    raise RuntimeError("Invalid archive entry")
                dest.parent.mkdir(parents=True, exist_ok=True)
                with src.extractfile(item) as f:
                    dest.write_bytes(f.read())
        if not (target / "Eigen" / "Sparse").is_file():
            raise RuntimeError("Missing Eigen headers")
        target.rename(EIGEN)
    return EIGEN


def eigen_dir(location: Path | None = None, fetch: bool = False) -> Path:
    if location:
        paths = [location]
    elif "EIGEN3_INCLUDE_DIR" in os.environ:
        paths = [Path(os.environ["EIGEN3_INCLUDE_DIR"])]
    else:
        paths = [EIGEN, *(Path(p) / "include/eigen3" for p in ("/usr", "/usr/local", "/opt/homebrew"))]
    for path in paths:
        if (path / "Eigen/Sparse").is_file():
            return path.resolve()
    if fetch and not location:
        return fetch_eigen()
    raise RuntimeError("Pass --eigen DIR containing Eigen/Sparse (Eigen 3.4+) or use --fetch-eigen")


def sources() -> list[Path]:
    names = (NATIVE / "sources.txt").read_text(encoding="ascii").splitlines()
    if not names or len(names) != len(set(names)):
        raise RuntimeError("Invalid native solver source list")
    files = [(NATIVE / name).resolve(strict=True) for name in names]
    if any(p.parent.parent != NATIVE or p.suffix != ".cpp" for p in files):
        raise RuntimeError("Unexpected source outside native/<module>")
    return files


def build(
    compiler: str | None = None,
    *,
    directory: Path | None = None,
    eigen: Path | None = None,
    fetch: bool = False,
    clean: bool = False,
) -> Path:
    cc = (
        shutil.which(compiler)
        if compiler
        else (shutil.which("g++") or shutil.which("clang++") or shutil.which("cl"))
    )
    if not cc:
        raise RuntimeError("A C++17 compiler is required")
    out = (directory or ROOT / "build" / "core").resolve()
    out.mkdir(parents=True, exist_ok=True)
    include = eigen_dir(eigen, fetch)
    target = out / ("pcbphys_core" + SUFFIX)
    msvc = Path(cc).stem.lower() in ("cl", "clang-cl")
    defines = ["PCBPHYS_EXPORT", "EIGEN_MPL2_ONLY", "EIGEN_DONT_PARALLELIZE", "NDEBUG"]
    if msvc:
        flags = [
            "/nologo",
            "/MT",
            "/W4",
            "/O2",
            "/std:c++17",
            "/EHsc",
            "/fp:precise",
            "/bigobj",
            "/I" + str(include),
            *("/D" + d for d in defines),
        ]
        link = ["/nologo", "/LD", "/MT"]
    else:
        flags = [
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-Wpedantic",
            "-ffp-contract=off",
            "-isystem",
            str(include),
            *("-D" + d for d in defines),
        ]
        link = ["-dynamiclib" if SUFFIX == ".dylib" else "-shared"]
        if SUFFIX == ".dll":
            link += ["-static-libgcc", "-static-libstdc++"]
        else:
            flags += ["-fPIC", "-fvisibility=hidden", "-fvisibility-inlines-hidden"]
    # Recompile only edited translation units. A changed header, dependency,
    # compiler or flag invalidates all objects. No generated files enter src/.
    digest = hashlib.sha256(repr((cc, Path(cc).stat().st_mtime_ns, flags, link)).encode())
    for path in sorted([*NATIVE.rglob("*.h"), *NATIVE.rglob("*.hpp"), *(include / "Eigen").rglob("*")]):
        if path.is_file():
            digest.update(path.name.encode())
            digest.update(path.read_bytes())
    objects = []
    link_key = digest.copy()
    link_stamp = out / "pcbphys_core.link"
    relink = clean or not target.is_file()
    for src in sources():
        obj = out / (src.parent.name + "_" + src.stem + (".obj" if msvc else ".o"))
        objects.append(str(obj))
        fingerprint = hashlib.sha256(digest.digest() + src.read_bytes()).hexdigest()
        link_key.update(obj.name.encode() + fingerprint.encode())
        stamp = obj.with_suffix(".sha256")
        if not clean and obj.is_file() and stamp.is_file() and stamp.read_text() == fingerprint:
            continue
        stamp.unlink(missing_ok=True)
        args = ["/c", str(src), "/Fo" + str(obj)] if msvc else ["-c", str(src), "-o", str(obj)]
        subprocess.run([cc, *flags, *args], check=True, cwd=out)
        stamp.write_text(fingerprint, encoding="ascii")
        relink = True
    key = link_key.hexdigest()
    if relink or not link_stamp.is_file() or link_stamp.read_text() != key:
        link_stamp.unlink(missing_ok=True)
        output = ["/link", "/OUT:" + str(target)] if msvc else ["-o", str(target)]
        subprocess.run([cc, *link, *objects, *output], check=True, cwd=out)
        link_stamp.write_text(key, encoding="ascii")
    if not target.is_file():
        raise RuntimeError("Compiler did not produce the requested library")
    return target


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--compiler")
    p.add_argument("--directory", type=Path)
    p.add_argument("--eigen", type=Path, help="Include directory containing Eigen/Sparse")
    p.add_argument("--fetch-eigen", action="store_true", help="Download verified Eigen 3.4.0 headers")
    p.add_argument("--clean", action="store_true", help="Recompile all translation units")
    args = p.parse_args()
    print(
        build(
            args.compiler,
            directory=args.directory,
            eigen=args.eigen,
            fetch=args.fetch_eigen,
            clean=args.clean,
        )
    )
