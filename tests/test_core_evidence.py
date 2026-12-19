"""Archived native comparisons must remain verifiable on a Python-only checkout."""

from __future__ import annotations

import json
import zipfile
from pathlib import Path

import pytest
from benchmarks import core_meta
from tools import core_audit, release

from pcbphys.contract import decode, digest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("kind", ["incomplete", "public"])
def test_incomplete_native_archive_with_valid_member_hashes_fails(tmp_path, kind):
    entries = release.CORE_FILES | release.REVIEW_FILES | release.PUBLIC_FILES
    entries -= {"native/core/signal.cpp" if kind == "incomplete" else "LICENSE"}
    target = tmp_path / "incomplete.zip"
    with zipfile.ZipFile(target, "w") as archive:
        for member in entries:
            archive.writestr(release.BASE + "/" + member, b"")
        archive.writestr(
            release.BASE + "/SHA256SUMS",
            "".join(f"{release.checksum(b'')}  {k}\n" for k in sorted(entries)),
        )
    with pytest.raises(ValueError, match="Missing native/core/signal.cpp|Missing required public"):
        release.verify(target)


def test_core_evidence_and_explicit_source_inventory():
    audit = core_audit.audit_core()
    summary = audit["core"]
    assert summary["signal"]["tasks"] == 31
    assert summary["signal"]["abstained"] == 6
    assert summary["signal"]["ngspice_windows"] == 24
    assert summary["dc"]["tasks"] == 18
    assert summary["loads"]["groups"] == 6
    assert summary["field"]["matrices"] >= 270
    assert audit["core_sources_sha256"] == core_meta.sources()
    for rel in release.CORE_FILES:
        assert (ROOT / rel).is_file() and not (ROOT / rel).is_symlink()
        assert Path(rel).suffix not in {".dll", ".so", ".dylib", ".exe", ".o", ".a"}
    manifest = (ROOT / "native/sources.txt").read_text(encoding="ascii").splitlines()
    included = release.CORE_FILES | release.REVIEW_FILES
    for name in (*manifest, *core_meta.HEADERS):
        assert "native/" + name in included
    for name in core_audit.DRIVERS:
        assert "artifacts/core/" + name + ".json" in release.CORE_FILES


@pytest.mark.parametrize(
    ("group", "change", "reason"),
    [
        ("signal", lambda d: d.update(hardware_validation="measured"), "scope"),
        ("signal", lambda d: d.update(driver_sha256="0" * 64), "driver"),
        ("signal", lambda d: d.update(native_sources_sha256="0" * 64), "native sources"),
        ("signal", lambda d: d["comparisons"][0].update(max_complex_abs=0.01), "spectrum"),
        ("signal", lambda d: d["comparisons"][0].update(coordinates_mm=[10, 10]), "gate"),
        ("signal", lambda d: d["timing"][0].update(response_hits=1), "response hit"),
        ("signal", lambda d: d["timing"][0]["median_ms"].update(cpp17=1e-9), "median"),
        ("signal", lambda d: d["ngspice_windows"].update(matching_budget_count=23), "budgets"),
        ("field", lambda d: d["rows"][0].update(max_scaled_error=1.0), "field matrix"),
        ("loads", lambda d: d.update(backend="cpp17/core1:" + "0" * 64), "different libraries"),
        ("loads", lambda d: d["groups"][0].update(inputs_sha256="0" * 64), "load inputs"),
        ("dc", lambda d: d["local_edits"]["layer_hits"].__setitem__(0, 8), "layer reuse"),
    ],
)
def test_reject_rehashed_inconsistent_claims(group, change, reason, monkeypatch):
    original = core_audit._read
    path = core_audit.OUT / "core" / (group + ".json")
    data = original(path)
    change(data)
    del data["result_sha256"]
    data["result_sha256"] = digest(data)
    monkeypatch.setattr(core_audit, "_read", lambda p: data if p == path else original(p))
    with pytest.raises(ValueError, match=reason):
        core_audit.audit_core()


def test_reject_changed_raw_timing_without_rehashing(tmp_path, monkeypatch):
    folder = tmp_path / "core"
    folder.mkdir()
    data = decode((core_audit.OUT / "core/signal.json").read_bytes())
    data["timing"][0]["runtime_ms"]["cpp17"][0] += 1
    (folder / "signal.json").write_text(json.dumps(data), encoding="utf-8")
    monkeypatch.setattr(core_audit, "OUT", tmp_path)
    with pytest.raises(ValueError, match="digest"):
        core_audit.audit_core()
