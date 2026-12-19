"""Counterexamples to accepting only small entrywise changes in response matrices."""

import json
from pathlib import Path

import pytest

from pcbphys.evaluate import solve


@pytest.mark.parametrize(
    ("xs", "ys", "thickness_um"),
    [
        # With non-nested initial grids this pair returned 3.079636 mΩ twice.
        # A mesh with a 0.003125 mm edge limit gave 3.544798 mΩ.
        ((0, 0.1, 0.2, 0.3), (0, 0.09, 0.11, 0.2), 35),
        # The original 24 and 68 element grids differed by only 0.773%,
        # but the latter underestimated a 0.025 mm result by over 5%.
        ((-2, -0.1, 0.1, 2), (-0.25, -0.05, 0.05, 0.25), 18),
    ],
)
def test_coarse_necks_abstain(xs, ys, thickness_um):
    left, a, b, right = xs
    bottom, low, high, top = ys
    outline = [
        [left, bottom],
        [a, bottom],
        [a, low],
        [b, low],
        [b, bottom],
        [right, bottom],
        [right, top],
        [b, top],
        [b, high],
        [a, high],
        [a, top],
        [left, top],
    ]
    location = {"layer": "L", "net": "C"}
    task = {
        "format": "pcbphys.dc/1",
        "name": "under-resolved neck",
        "layers": [{"id": "L", "z_mm": 0, "thickness_um": thickness_um}],
        "copper": [{**location, "outline_mm": outline}],
        "contacts": [
            {**location, "id": "F+", "edge_mm": [[left, bottom], [left, top]]},
            {**location, "id": "F-", "edge_mm": [[right, bottom], [right, top]]},
        ],
        "ports": [{"id": "I", "positive": "F+", "negative": "F-"}],
        "settings": {"max_edge_mm": 0.8, "levels": 2, "relative_tolerance": 0.01},
    }
    result = solve(task)
    assert result.report["status"] == "abstain"
    assert result.report["quality"]["passed"] is False
    assert "large_interior_flux_jumps" in result.report["quality"]["reasons"]
    indicator = result.report["quality"]["flux_indicator"]
    assert indicator["max"] > indicator["limit"]
    assert indicator["worst_edge"]["net"] == "C"
    with pytest.raises(ValueError):
        _ = result.network


def test_signed_case_cancellation_abstains():
    # Individually stable unit drives can cancel. With these opposite current
    # signs the remote reading at h=0.4, two levels, was +0.432 µV. A separate
    # solve starting at 0.1 mm gave -0.599 µV despite small per-entry changes.
    path = Path(__file__).resolve().parents[1] / "examples" / "shared_return.json"
    task = json.loads(path.read_text(encoding="utf-8"))
    task["settings"] = {"max_edge_mm": 0.4, "levels": 2}
    task["cases"] = [{"id": "cancel", "currents_a": {"power": 2.0, "analog": -1.826}}]
    result = solve(task)
    assert result.report["status"] == "abstain"
    assert result.report["quality"]["passed"] is False
