"""The archived comparisons must refer to the same ports, inputs and simulations."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from benchmarks.external.si_spice import ladder
from tools import si_audit

from pcbphys.si import solve_file

EX = Path(__file__).resolve().parents[1] / "examples/si"


def test_circuit_from_full_rail_lc_and_explicit_terminations():
    result = solve_file(EX / "sampling.json")
    deck, nodes = ladder(result, 40, 64)
    assert nodes == ["src", "a0", "a40", "b0", "b40"]
    assert "Rsrc src a0 50\n" in deck and "Rend a40 0 50\n" in deck
    assert "Rt0 b0 0 50\n" in deck and "Rt40 b40 0 1000000\n" in deck
    assert "Ct40 b40 0 5e-12\n" in deck
    records = [line.split() for line in deck.splitlines()]
    parts = {row[0]: row for row in records if row[0] != "+"}
    pwl = np.array([[float(s) for s in row[1:]] for row in records if row[0] == "+" and len(row) == 3])
    tr = result["specification"]["edge"]["rise_ps"] * 1e-12
    np.testing.assert_allclose(pwl[[224, 256, 288], 0], tr * np.array([3.5, 4, 4.5]), rtol=1e-12, atol=0)
    np.testing.assert_allclose(pwl[[224, 256, 288], 1], [0.2, 1.0, 1.8], rtol=1e-12)
    mat = result["sections"][0]["rlgc"][0]
    c = np.array(mat["c_f_m"]) * 0.05
    induct = np.array(mat["l_h_m"]) * 0.05
    for prefix, value in [
        ("Ca", c[0].sum()),
        ("Cb", c[1].sum()),
        ("Cx", -c[0, 1]),
        ("La", induct[0, 0]),
        ("Lb", induct[1, 1]),
    ]:
        total = sum(float(row[-1]) for key, row in parts.items() if key.startswith(prefix))
        assert total == pytest.approx(value, rel=1e-12, abs=0)
    coupling = [float(row[-1]) for key, row in parts.items() if key.startswith("K")]
    assert len(coupling) == 40
    np.testing.assert_allclose(coupling, induct[0, 1] / np.sqrt(induct[0, 0] * induct[1, 1]), rtol=1e-12)
    assert ".save v(src) v(a0) v(a40) v(b0) v(b40)" in deck


@pytest.mark.parametrize("name", ["lossy", "split"])
def test_circuit_does_not_silently_drop_losses_or_plane_gap(name):
    with pytest.raises(ValueError, match="accepted lossless"):
        ladder(solve_file(EX / f"{name}.json"), 40, 64)


def test_evidence_rejects_a_stale_or_edited_calibration(monkeypatch):
    original = si_audit.read

    def edited(path):
        result = original(path)
        if path.name == "vna.json":
            result["curves"]["tug"]["s11_abs"][10] += 0.02
        return result

    monkeypatch.setattr(si_audit, "read", edited)
    code = original(si_audit.REF / "vna.json")["code_sha256"]
    with pytest.raises(ValueError, match="VNA MAE"):
        si_audit._measurements(code)


def test_evidence_rejects_tampered_board_digest(tmp_path, monkeypatch):
    first = EX / "control.json"
    other = tmp_path / "boards"
    other.mkdir()
    (other / "control.kicad_pcb").write_bytes(b"wrong geometry")
    monkeypatch.setattr(si_audit, "EX", tmp_path)
    monkeypatch.setattr(si_audit, "report_files", lambda: [first])
    report = si_audit.read(si_audit.OUT / first.name)
    with pytest.raises(ValueError, match="control.json board"):
        si_audit._reports(report["provenance"]["code_sha256"], si_audit._schemas())
