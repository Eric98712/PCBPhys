"""Shared fixture for opt-in C++ kernels. Reference tests have no build prerequisite."""

from __future__ import annotations

import os
import shutil

import pytest


@pytest.fixture(scope="session")
def native_core(tmp_path_factory):
    from pcbphys.core import NativeCore

    path = os.environ.get("PCBPHYS_TEST_CORE")
    if not path:
        from tools.build_core import build, eigen_dir

        if not any(shutil.which(c) for c in ("g++", "clang++", "cl")):
            pytest.skip("Native integration requires a C++17 compiler")
        try:
            include = eigen_dir()
        except RuntimeError:
            pytest.skip("Native integration requires Eigen 3.4 or PCBPHYS_TEST_CORE")
        path = build(directory=tmp_path_factory.mktemp("core"), eigen=include)
    return NativeCore(path)
