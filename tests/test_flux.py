"""Known fields on two triangles, plus sheet and topology regression checks."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from pcbphys.discretize import Domain
from pcbphys.evaluate import solve_file
from pcbphys.flux import flux_indicator


def _squares(count=1):
    # Each pair of triangles is an electrically distinct sheet. They occupy
    # identical xy positions but have disjoint geometric vertex numbers.
    xy = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], dtype=float)
    triangles = np.array([[0, 1, 2], [0, 2, 3]])
    grad = np.array([[[-1, 0], [1, -1], [0, 1]], [[0, -1], [1, 0], [-1, 1]]], dtype=float)
    return Domain(
        xy=np.tile(xy, (count, 1)),
        triangles=(triangles + 4 * np.arange(count)[:, None, None]).reshape(-1, 3),
        tri_layers=np.repeat(np.arange(count), 2),
        tri_nets=np.full(2 * count, "Cu"),
        dof=np.arange(4 * count),
        area=np.full(2 * count, 0.5),
        grad=np.tile(grad, (count, 1, 1)),
        sheet_s=np.full(2 * count, 9.0),
        rho=np.full(2 * count, 1.724e-8),
        regions={},
        taps={},
        rims={},
        n=4 * count,
    )


def test_known_jump_and_affine_field():
    d = _squares()
    # First gradient pair is (0,1) and (1,0); diagonal normal is (1,-1).
    # Squared jump is 4 * 9 S = 36 W, which we normalize by 4 W.
    # The second field is affine and has no jump across the same edge.
    x = np.array([[0, 2], [0, 3], [1, 5], [0, 4]], dtype=float)
    z = np.diag([4.0, 9.0])
    value = flux_indicator(d, x, z)
    assert json.loads(json.dumps(value, allow_nan=False)) == {
        "per_port": [9.0, 0.0],
        "max": 9.0,
        "worst_edge": {
            "port_index": 0,
            "layer_index": 0,
            "net": "Cu",
            "endpoints_mm": [[0.0, 0.0], [1.0, 1.0]],
            "contribution": 9.0,
        },
    }
    assert flux_indicator(d, x + [128, -1024], z) == value
    assert flux_indicator(d, -x, z) == value


def test_scale_invariance_and_layer_isolation():
    d = _squares(2)
    x = np.array([[0], [0], [1], [0], [0], [0], [2], [0]], dtype=float)
    z = np.array([[4.0]])
    result = flux_indicator(replace(d, xy=d.xy * 8, grad=d.grad / 8), x, z)
    assert result["per_port"] == [45.0]
    assert result["worst_edge"]["layer_index"] == 1
    assert result["worst_edge"]["contribution"] == 36.0
    assert result["worst_edge"]["endpoints_mm"] == [[0.0, 0.0], [8.0, 8.0]]


def test_equipotential_constraint_is_not_a_flux_boundary_violation():
    d = _squares()
    x = np.array([[0], [1], [0], [1]], dtype=float)
    z = np.array([[1.0]])
    # An accidentally equipotential edge is still a physical interior edge.
    assert flux_indicator(d, x, z)["max"] == 144.0
    # Deliberate electrode tying, on the other hand, permits exchanged current.
    tied = replace(d, dof=np.array([0, 1, 0, 2]), n=3)
    assert flux_indicator(tied, x[[0, 1, 3]], z) == {"per_port": [0.0], "max": 0.0, "worst_edge": None}


def test_empty_interior_edges_and_invalid_drive_power():
    d = _squares()
    triangle = replace(d, triangles=d.triangles[:1])
    x = np.ones((4, 1))
    assert flux_indicator(triangle, x, np.eye(1))["worst_edge"] is None
    with pytest.raises(ArithmeticError, match="positive"):
        flux_indicator(d, x, np.zeros((1, 1)))
    with pytest.raises(ValueError, match="Inconsistent"):
        flux_indicator(d, x, np.eye(2))


def test_nonmanifold_input_rejected():
    d = _squares()
    invalid = replace(d, triangles=d.triangles[[0, 1, 0]])
    with pytest.raises(ValueError, match="Nonmanifold"):
        flux_indicator(invalid, np.ones((4, 1)), np.eye(1))


def test_uniform_strip_flux_is_continuous():
    result = solve_file(Path(__file__).resolve().parents[1] / "examples" / "strip.json")
    s = result.solution
    assert flux_indicator(s.domain, s.x, s.z)["max"] < 1e-18
