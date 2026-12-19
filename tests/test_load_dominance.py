"""A common load is not a ratio of two separate worst-case voltages."""

import json
from pathlib import Path

import numpy as np
import pytest
from jsonschema import Draft202012Validator

from pcbphys.loads import LoadCase, LoadStudy
from pcbphys.loads.dominance import compare_disk, mapping_ceiling
from pcbphys.loads.network import Reduced
from pcbphys.loads.report import RESULT

EX = Path(__file__).resolve().parents[1] / "examples/coupling"


def read(path):
    return json.loads((EX / path).read_bytes())


@pytest.mark.parametrize("rho", [0, 0.1, 0.7, 1.0])
def test_two_port_circle_matches_trigonometric_inequality(rho):
    rng = np.random.default_rng(184)

    def coeff():
        return rng.uniform(0.05, 0.995, 300) * np.exp(2j * np.pi * rng.random(300))

    a, b = coeff(), coeff()
    k = mapping_ceiling(a, b, rho)

    # At the exact maximum, the largest value of |1-a g|^2 - k^2 |1-b g|^2
    # on the circle is zero. Check that the bound is sharp.
    def residual(q):
        return 1 + abs(a * rho) ** 2 - q**2 * (1 + abs(b * rho) ** 2) + 2 * rho * abs(a - q**2 * b)

    assert np.max(abs(residual(k)) / (1 + k**2)) < 1e-12
    assert (residual(0.99 * k) > 0).all() and (residual(1.01 * k) < 0).all()


def synthetic(beta, alpha=0.0):
    shape = (3, 5)
    return Reduced(
        np.linspace(1, 1e9, 5), 50.0, np.full(shape, alpha, complex), np.full(shape, beta, complex), {}
    )


def test_lower_separate_worst_case_can_fail_for_same_load():
    a, b = synthetic(0.1, 0.8), synthetic(0.2, 0.0)
    # The first maximum is 1, the second only .4, but at gamma=0,
    # response B is twice response A. Neither ordering holds pointwise.
    m, reasons, q = compare_disk(a, b, 1)
    assert m is None and reasons == ["passive_dominance_unresolved"]
    assert q["candidate_over_baseline"]["nominal_factor"] == pytest.approx(3.6)
    assert q["baseline_over_candidate"]["nominal_factor"] == pytest.approx(2.5)


def test_reject_crossing_drifts_and_numerically_small_denominators():
    a, b = synthetic(0.1), synthetic(0.08)
    assert compare_disk(a, b, 1)[0]["direction"] == "never_higher"
    a.beta[2, 2] = 0.04
    assert compare_disk(a, b, 1)[0] is None
    a.beta[:, 2] = 0
    out, _, q = compare_disk(a, b, 1)
    assert out is None and q["candidate_over_baseline"]["unresolved_points"] == 1
    a.beta[:] = 0.1
    a.alpha[:, 1] = 1
    with pytest.raises(ArithmeticError, match="pole"):
        compare_disk(a, b, 1)
    with pytest.raises(ArithmeticError, match="pole"):
        mapping_ceiling(a.alpha, b.alpha + 1, 1)


def test_disallow_grid_change_or_nonzero_dc_coupling():
    a, b = synthetic(0.1), synthetic(0.04)
    a.f[0] = 0.0
    with pytest.raises(ValueError):
        compare_disk(a, b, 1.0)
    b.f[0] = 0.0
    with pytest.raises(ArithmeticError, match="galvanic"):
        compare_disk(a, b, 1.0)
    a.beta[:, 0] = b.beta[:, 0] = 0.0
    m, _, q = compare_disk(a, b, 1.0)
    assert m["direction"] == "never_higher" and q["dc_tie"] and q["short_allowed"]


@pytest.mark.parametrize("receiver", ["near2", "far2"])
def test_sampled_inequality_with_independent_loads_on_every_frequency(receiver):
    a, b = (LoadStudy(read(k + ".json"), base_dir=EX) for k in ("partial-4", "partial-4-wide"))
    cfg = LoadCase.model_validate({**read("loads/passive.load"), "receiver": receiver})
    forward = a.compare(b, cfg)
    reverse = b.compare(a, cfg)
    for res in (forward, reverse):
        RESULT.validate_python(res)
        Draft202012Validator(RESULT.json_schema()).validate(res)
    assert forward["metrics"]["direction"] == "never_higher"
    assert reverse["metrics"]["direction"] == "never_lower"
    limit = forward["metrics"]["smaller_over_larger_max"]
    assert limit == reverse["metrics"]["smaller_over_larger_max"]
    assert limit < (0.33 if receiver == "near2" else 0.60)
    assert forward["quality"]["diagnostics"]["positive_points_including_midpoints"] == 320
    rng = np.random.default_rng(89)

    def response(study):
        model = study._network(cfg)
        return abs(model.beta[:, 1:] * (1 + gamma) / (1 - model.alpha[:, 1:] * gamma))

    for radius in (0.0, 0.5, 0.9, 1.0):
        gamma = radius * np.exp(2j * np.pi * rng.random(320))
        assert np.max(response(b)[:, None, :] - limit * response(a)[None, :, :]) < 1e-13
    gamma = -np.ones(320)
    assert (response(a) == 0).all() and (response(b) == 0).all()
