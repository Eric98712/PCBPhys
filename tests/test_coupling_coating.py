"""Independent dielectric checks, cache identity and coating applicability."""

from __future__ import annotations

from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
from benchmarks.coupling_reference import direct
from benchmarks.coupling_windows import fields
from pydantic import ValidationError

from pcbphys.contract import decode
from pcbphys.coupling import solve
from pcbphys.coupling.coating import _coated
from pcbphys.coupling.export import accepted_arrays
from pcbphys.stream import Evaluator

EX = Path(__file__).resolve().parents[1] / "examples/coupling"
FILM = {
    "model": "rectangular_conformal",
    "er": 3.4,
    "thickness_mm": 0.015,
    "source": "hypothetical 15 um coating",
}


def job(key="intrinsic"):
    return {**decode((EX / f"{key}.json").read_bytes()), "coating": FILM.copy()}


@pytest.mark.parametrize("dim", [0.027, 0.03, 0.10, 0.27, 0.67])
def test_coating_weakens_electric_isolation_but_preserves_external_inductance(dim):
    task = job()
    task["sections"][0]["gap_mm"] = dim
    coated = solve(task)
    del task["coating"]
    bare = solve(task)
    assert bare["status"] == coated["status"] == "ok"
    assert coated["metrics"]["integrated_cm_pf"] > bare["metrics"]["integrated_cm_pf"]
    assert coated["metrics"]["integrated_lm_nh"] == bare["metrics"]["integrated_lm_nh"]
    assert coated["sections"][0]["l_h_m"] == bare["sections"][0]["l_h_m"]
    difference = np.subtract(coated["sections"][0]["c_f_m"], bare["sections"][0]["c_f_m"])
    assert np.min(np.linalg.eigvalsh(difference)) > 0
    assert coated["context"]["coating"] == FILM


@pytest.mark.parametrize("factor", [0.5, 2])
def test_coating_scaling_symmetry_and_material_neutrality(factor):
    original = job()
    variant = deepcopy(original)
    variant["coating"]["thickness_mm"] *= factor
    for key in ("thickness_mm", "height_mm"):
        variant["stackup"][key] *= factor
    piece = variant["sections"][0]
    piece["gap_mm"] *= factor
    piece["widths_mm"] = [factor * w for w in reversed(piece["widths_mm"])]
    a, b = map(solve, (original, variant))
    np.testing.assert_allclose(
        np.array(a["sections"][0]["c_f_m"])[::-1, ::-1], b["sections"][0]["c_f_m"], rtol=1e-8, atol=0
    )
    variant["coating"]["er"] = 1.0
    transparent = solve(variant)
    del variant["coating"]
    assert solve(variant)["metrics"] == transparent["metrics"]


def test_q2_compared_to_fully_meshed_triangles():
    pytest.importorskip("skfem")
    task = job()
    task["stackup"]["lower_plies"] = [{"height_mm": 0.2, "er": 4.2}]
    approx = solve(task)
    result = fields(task, 8)
    ref = np.asarray(result["matrices"]["coated"]["pf_per_m"])
    np.testing.assert_allclose(np.array(approx["sections"][0]["c_f_m"]) * 1e12, ref, rtol=0.0015, atol=0)
    assert approx["quality"]["diagnostics"]["max_field_residual"] < 1e-7


def test_four_port_film_and_leads():
    r = solve(job("partial-4"), base_dir=EX)
    assert r["status"] == "ok"
    assert r["metrics"]["integrated_cm_pf"] == pytest.approx(0.1111366, rel=1e-5)
    assert r["metrics"]["next"]["peak_abs"] > 0.088
    assert r["metrics"]["fext"]["peak_abs"] < 0.024
    f, s = accepted_arrays(r)
    np.testing.assert_allclose(s[::13], direct(r["sections"], 50, f[::13]), rtol=0, atol=1e-12)
    assert all("mask and dispersion" not in line for line in r["warnings"])


@pytest.mark.parametrize("thickness", [0.035, 0.055])
def test_film_equal_to_and_thicker_than_copper(thickness):
    req = job()
    req["coating"]["thickness_mm"] = thickness
    assert solve(req)["status"] == "ok"


def test_source_and_material_key_separate():
    task = job()
    _coated.cache_clear()
    ev = Evaluator()
    a = ev.evaluate({"id": "a", "task": task})
    task["coating"]["source"] = "a different declared assumption"
    b = ev.evaluate({"id": "b", "task": task})
    assert a["metrics"] == b["metrics"] and a["evaluation_sha256"] != b["evaluation_sha256"]
    assert _coated.cache_info().misses == 3 and _coated.cache_info().hits == 3
    task["coating"]["er"] = 4.0
    c = ev.evaluate({"id": "c", "task": task})
    assert c["metrics"]["max_k_c"] > b["metrics"]["max_k_c"]
    assert ev.hits == 0 and _coated.cache_info().misses == 6


@pytest.mark.parametrize(
    "case,reason",
    [
        ("inner-6", "coating_requires_surface"),
        ("partial-4-slot", "reference_gap"),
        ("sheet", "coating_outside_shape_limit"),
        ("thick", "coating_outside_shape_limit"),
        ("sliver", "numerical_failure"),
    ],
)
def test_do_not_apply_film_to_an_unresolved_geometry(case, reason):
    req = job(case if case in ("inner-6", "partial-4-slot") else "intrinsic")
    if case == "sheet":
        req["stackup"]["thickness_mm"] = 0
    if case == "thick":
        req["coating"]["thickness_mm"] = 0.15
    if case == "sliver":
        req["coating"]["thickness_mm"] = 0.03500001
    r = solve(req, base_dir=EX)
    assert r["status"] == "abstain" and reason in r["quality"]["reasons"]
    assert r["metrics"] is r["sweep"] is None


@pytest.mark.parametrize("field", ["er", "model", "thickness_mm", "source"])
def test_mask_requires_explicit_parameters(field):
    req = job()
    del req["coating"][field]
    with pytest.raises(ValidationError):
        solve(req)
