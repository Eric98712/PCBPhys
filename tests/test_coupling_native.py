"""Four-port phase, coherent contributions and mismatched leads in the unified backend."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from scipy.constants import c
from scipy.linalg import expm

from pcbphys.contract import decode, digest
from pcbphys.coupling import network, solve
from pcbphys.coupling.field import Field
from pcbphys.coupling.report import RESULT
from pcbphys.coupling.schema import Pair, Separate
from pcbphys.feedback.stream import RESPONSE, CandidateStudy

EX = Path(__file__).resolve().parents[1] / "examples/coupling"
PAIR = Pair(kind="pair", widths_mm=[0.4, 0.21], length_mm=36, gap_mm=0.25)
LEADS = Separate(kind="separate", widths_mm=[0.4, 0.21], lengths_mm=[3, 0])


def field(k=0.12, *, degenerate=False):
    inductance = np.array([[260, k * 275], [k * 275, 320]]) * 1e-9
    cap = np.array([[113, -10], [-10, 86]]) * 1e-12
    if degenerate:
        cap = np.linalg.inv(inductance) * (1.8 / c) ** 2
    return Field(cap / 3, cap, inductance, 0)


def exact_s(items, f):
    """Independent telegrapher propagator. Solve incoming/outgoing waves at both ends."""
    eye = np.eye(2)
    transform = np.block([[eye, eye], [eye, -eye]])
    state = np.eye(4, dtype=complex)
    for part, material in items:
        l = material.ind / 50
        cap = material.cap * 50
        if isinstance(part, Separate):
            l = np.diag(np.diag(l))
            cap = np.diag(np.diag(cap))
        z = np.zeros((2, 2))
        matrix = np.block([[z, l], [cap, z]])
        distance = np.tile(part.lengths, 2) * 1e-3
        state = expm(-2j * np.pi * f * matrix * distance) @ state
    a, b = np.split(transform, 2, axis=1)
    return np.linalg.solve(np.c_[state @ b, -a], np.c_[-state @ a, b])


@pytest.mark.parametrize("degenerate", [False, True])
@pytest.mark.parametrize("isolated", [False, True])
def test_asymmetric_modes_match_direct_telegrapher_exponential(native_core, degenerate, isolated):
    items = [(PAIR, field(degenerate=degenerate))]
    if isolated:
        items = [(LEADS, field()), *items, (PAIR, field(0.04)), (LEADS, field())]
    f = np.array([0.0, 1e6, 1.7e8, 4.3e8, 1.9e9, 3e9])
    expected = [exact_s(items, hz) for hz in f]
    with native_core.activate():
        chain = [network.modes(p, m, 50, 5) for p, m in items]
        diagonal = [network.modes(p, m, 50, 5, uncoupled=True) for p, m in items]
        s = network.scattering(chain, f)
        ports = np.array([1, 3, 1, 3, 1, 3])
        contributions, reconstruction, boundary = network.decompose(chain, diagonal, f, s, ports)
    np.testing.assert_allclose(s, expected, rtol=1e-12, atol=2e-13)
    np.testing.assert_allclose(
        contributions.sum(axis=(0, 2)), s[np.arange(len(f)), ports, 0], atol=1e-13
    )
    assert max(reconstruction, boundary) < 1e-13
    if isolated:
        np.testing.assert_array_equal(contributions[[0, -1]], 0)
    for mode in chain:
        np.testing.assert_allclose(mode.voltage.T @ mode.current, np.eye(2), atol=2e-14)


@pytest.mark.parametrize("name", sorted(p.stem for p in EX.glob("*.json")))
def test_all_coupling_examples_match_reference_complex_curves_and_gates(native_core, name):
    raw = decode((EX / (name + ".json")).read_bytes())
    ref = solve(raw, base_dir=EX)
    with native_core.activate():
        r = solve(raw, base_dir=EX)
    assert RESULT.validate_python(r).model_dump() == r
    assert r["provenance"]["backend"] == native_core.identity
    assert r["result_sha256"] == digest({k: v for k, v in r.items() if k != "result_sha256"})
    assert r["status"] == ref["status"] and r["quality"]["reasons"] == ref["quality"]["reasons"]
    assert r["quality"]["coordinates_mm"] == ref["quality"]["coordinates_mm"]
    if ref["status"] != "ok":
        assert r["metrics"] is None and not r["intervals"] and not r["sweep"]
        return
    for k in ("integrated_cm_pf", "integrated_lm_nh", "max_k_l", "max_k_c"):
        assert r["metrics"][k] == pytest.approx(ref["metrics"][k], rel=2e-8, abs=3e-11)
    if not r["sweep"]:
        assert ref["sweep"] is None
        return
    assert r["quality"]["diagnostics"]["reconstruction_max_abs"] < 1e-11
    for key in ("s_real", "s_imag"):
        np.testing.assert_allclose(r["sweep"][key], ref["sweep"][key], rtol=0, atol=3e-10)
    for label in ("next", "fext"):
        np.testing.assert_allclose(
            r["metrics"][label]["response_ri"], ref["metrics"][label]["response_ri"], atol=3e-10
        )
        for a, b in zip(r["intervals"], ref["intervals"], strict=True):
            for key in ("electric_ri", "magnetic_ri"):
                np.testing.assert_allclose(a[label][key], b[label][key], atol=3e-10)


def test_bad_matrix_and_bad_port_are_never_used(native_core):
    with native_core.activate():
        bad = field()
        bad.ind[0, 0] = -1
        with pytest.raises(ArithmeticError):
            network.modes(PAIR, bad, 50, 5)
        chain = [network.modes(PAIR, field(), 50, 5)]
        s = network.scattering(chain, [1e9])
        with pytest.raises(ValueError):
            network.decompose(chain, chain, [1e9], s, [2])
        with pytest.raises(ValueError):
            network.scattering(chain, [np.nan])


def test_coated_candidate_pin_backend_and_keep_rejection_site(native_core, monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("Python modal propagation called")

    monkeypatch.setattr(network, "_section", unexpected)
    monkeypatch.setattr(network, "_waves", unexpected)
    monkeypatch.setattr(network, "_inv", unexpected)
    film = {"model": "rectangular_conformal", "er": 3.4, "thickness_mm": 0.015, "source": "test"}
    with native_core.activate():
        study = CandidateStudy(
            decode((EX / "partial-4.json").read_bytes()),
            metric="next",
            base_dir=EX,
            boards=EX / "boards",
            additional_coatings=[film],
        )
    rows = [study.evaluate(raw) for raw in (EX / "candidates/boards.jsonl").read_bytes().splitlines()]
    for row in rows:
        r = row["result"]
        assert RESPONSE.validate_python(row).model_dump() == row
        assert r["backend"] == native_core.identity
        assert r["result_sha256"] == digest({k: v for k, v in r.items() if k != "result_sha256"})
    assert len({r["result"]["session_sha256"] for r in rows}) == 1
    assert rows[1]["status"] == "abstain"
    for scenario in rows[1]["result"]["scenarios"]:
        assert scenario["candidate"]["coordinates_mm"] == [125, 76]
        assert scenario["candidate"]["affected_reference"] == "In1.Cu"
    assert rows[-1]["status"] == "ok"
    assert rows[-1]["result"]["metrics"]["direction"] == "lower"
