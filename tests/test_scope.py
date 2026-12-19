"""Model-domain warnings are separate from algebraic solver accuracy."""

import numpy as np
import pytest
from shapely import MultiPolygon, Polygon, box

from pcbphys.evaluate import solve
from pcbphys.geometry import _deduplicate_kicad


@pytest.mark.parametrize(
    ("gap", "status"), [(0.07, "abstain"), (0.35, "abstain"), (1.4, "ok"), (1.6, "ok")]
)
def test_spreading_screen_even_for_machine_precision_2d_solution(gap, status):
    def rectangle(start, end):
        return {
            "layer": "F",
            "net": "Cu",
            "outline_mm": [[start, 0], [end, 0], [end, 0.7], [start, 0.7]],
        }

    job = {
        "format": "pcbphys.dc/1",
        "name": "top surface contacts",
        "layers": [{"id": "F", "z_mm": 0, "thickness_um": 35}],
        "copper": [rectangle(0, 0.28 + gap)],
        "contacts": [
            {"id": "A", **rectangle(0, 0.14)},
            {"id": "B", **rectangle(0.14 + gap, 0.28 + gap)},
        ],
        "ports": [{"id": "drive", "positive": "A", "negative": "B"}],
        "settings": {"max_edge_mm": 0.07, "levels": 2},
    }
    a = solve(job)
    q = a.report["quality"]
    assert a.solution.z[0, 0] == pytest.approx(1.724e-8 / 35e-6 * gap / 0.7, rel=1e-8)
    assert q["levels"][-1]["checks"]["passed"] and q["levels"][-1]["changes"]["z_ohm"]["passed"]
    assert a.report["status"] == status
    assert (len(q["surface_gap_screen"]["findings"]) == 1) == (gap <= 1.4)
    assert ("surface_gap_needs_3d_check" in q["reasons"]) == (gap <= 0.35)


def test_overlay_cleanup_keeps_islands_and_holes():
    near = np.nextafter(1.0, 2.0)
    a = Polygon([[0, 0], [1, 0], [near, 0], [3, 0], [3, 4], [0, 4]], [[[1, 1], [2, 1], [2, 2], [1, 2]]])
    copper = MultiPolygon([a, box(np.nextafter(3.0, 4.0), 1, 5, 3)])
    clean, removed, tol = _deduplicate_kicad(copper)
    assert removed == 1
    assert clean.equals(copper)
    assert tol <= 1e-10
    assert len(clean.geoms) == 2
    assert len(clean.geoms[0].interiors) == 1
