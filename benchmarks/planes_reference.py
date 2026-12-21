"""Independent cell circuits, rectangular modes and uniform RLC check.

Run from the source checkout with python -m benchmarks.planes_reference.
The reference circuit uses cell centres and explicit KCL stamps. It never
imports FEM assembly, reduction, modal preparation, or termination routines.
"""

from __future__ import annotations

import argparse
from math import ceil
from pathlib import Path

import numpy as np
import shapely as shp
from scipy.constants import epsilon_0
from scipy.sparse import coo_matrix, csc_matrix, diags
from scipy.sparse.linalg import splu

from benchmarks.external.pdn_reference import loads, material
from pcbphys import pdn, planes
from pcbphys.core import run_cli
from pcbphys.review import check_outputs, emit

ROOT = Path(__file__).resolve().parents[1]
JOBS = ROOT / "examples/planes"


def circuit(job, frequency, pitch_mm):
    """Direct KCL on a staircased polygon. Port injection uses exact cell overlaps."""
    polygon = shp.Polygon(job.plane.outline_mm, job.plane.holes_mm)
    x0, y0, x1, y1 = polygon.bounds
    nx, ny = ceil((x1 - x0) / pitch_mm), ceil((y1 - y0) / pitch_mm)
    if nx * ny > 80000:
        raise ValueError("Reference circuit is intended for small grids")
    dx, dy = (x1 - x0) / nx, (y1 - y0) / ny
    x, y = np.meshgrid(x0 + dx * (np.arange(nx) + 0.5), y0 + dy * (np.arange(ny) + 0.5))
    mask = shp.contains_xy(polygon, x, y)
    n = int(mask.sum())
    ids = np.full(mask.shape, -1)
    ids[mask] = np.arange(n)
    branches = []
    for a, b, squares in (
        (ids[:, :-1], ids[:, 1:], dx / dy),
        (ids[:-1, :], ids[1:, :], dy / dx),
    ):
        use = (a >= 0) & (b >= 0)
        branches.append((a[use], b[use], np.full(use.sum(), 1 / squares)))
    i, j, weights = (np.concatenate(v) for v in zip(*branches, strict=True))
    rows, cols = np.r_[i, j, i, j], np.r_[i, j, j, i]
    sheet = material(job.plane, frequency)
    admittance = np.r_[weights, weights, -weights, -weights] / sheet.series
    grid = coo_matrix((admittance, (rows, cols)), shape=(n, n)).tocsc()
    b = np.ones((n, len(job.ports)))
    for col, port in enumerate(job.ports):
        for d, centers, pitch in ((0, x[mask], dx), (1, y[mask], dy)):
            size, at = port.size_mm[d], port.at_mm[d]
            left = np.maximum(centers - pitch / 2, at - size / 2)
            right = np.minimum(centers + pitch / 2, at + size / 2)
            b[:, col] *= np.maximum(0, right - left) / size
    if not np.allclose(b.sum(axis=0), 1, atol=1e-11, rtol=0):
        raise ArithmeticError("Port area was lost on the independent staircase grid")
    electrodes = csc_matrix(b)
    grid += diags(np.full(n, dx * dy * 1e-6 * sheet.parallel))
    grid += electrodes @ diags(loads(job, frequency)) @ electrodes.T
    return b.T @ splu(grid.tocsc()).solve(b.astype(complex))


def uniform_job():
    data = planes.load_task(JOBS / "rectangle.json").model_dump()
    job = data["pdn"]
    job["ports"] = [{"id": "U", "at_mm": [60, 40], "size_mm": [100, 60]}]
    job["shunts"] = [
        {
            "id": "V1",
            "kind": "source",
            "port": "U",
            "r_mohm": 10,
            "l_nh": 1,
            "source": "Synthetic series RL across a full-width and full-length port",
        }
    ]
    job["probes"] = [{"id": "self", "drive": "U", "observe": "U", "target_mohm": 1000}]
    job["settings"]["max_edge_mm"] = 3
    job["plane"]["tan_delta"] = 0
    job["sweep"] = {"start_hz": 1e7, "stop_hz": 4e8}
    data["sensitivity"] = {
        "probe": "self",
        "fraction": 0.1,
        "variables": [{"shunt": "V1", "parameter": name} for name in ("l_nh", "r_mohm")],
    }
    return data


def uniform_reference(hz):
    jw = 2j * np.pi * np.asarray(hz)
    cap = epsilon_0 * 4 * 0.1 * 0.06 / 0.0002
    return 1 / (jw * cap + 1 / (0.01 + jw * 1e-9))


def values(report):
    return (
        np.column_stack(
            [
                np.array(p["curve"]["real_mohm"]) + 1j * np.array(p["curve"]["imag_mohm"])
                for p in report["probes"]
            ]
        )
        / 1e3
    )


def compare(job, report, pitch_mm):
    ids = [p.id for p in job.ports]
    observed = [ids.index(p.observe) for p in job.probes]
    driven = [ids.index(p.drive) for p in job.probes]
    f = np.array(report["frequency_hz"])
    sampled = values(report)
    rows = []
    for anchor in (1e6, 13e6, 30e6):
        index = np.argmin(abs(f - anchor))
        z = circuit(job, f[index], pitch_mm)[observed, driven]
        err = np.max(abs(z - sampled[index]) / abs(z))
        rows.append({"frequency_hz": float(f[index]), "max_relative_complex_difference": float(err)})
    return rows


def check():
    polygon = planes.load_task(JOBS / "polygon.json")
    run = planes.solve(polygon)
    fine = polygon.model_copy(deep=True)
    fine.pdn.settings.max_edge_mm /= 2
    dense = planes.solve(fine)
    rect = planes.solve(planes.load_task(JOBS / "rectangle.json"))
    analytic = pdn.solve(pdn.load_task(ROOT / "examples/pdn/cavity.pdn"))
    uniform = planes.solve(uniform_job())
    for result in (run, dense, rect, analytic, uniform):
        if result["status"] != "ok":
            raise ArithmeticError("At least one reference job was unresolved")
    exact = uniform_reference(uniform["frequency_hz"])
    output = {
        "hardware_validation": "not_established",
        "backend": run["backend"],
        "code_sha256": run["code_sha256"],
        "polygon_task_sha256": run["task_sha256"],
        "refined_polygon_task_sha256": dense["task_sha256"],
        "refined_polygon_vs_0_25_mm_staircase": compare(fine.pdn, dense, 0.25),
        "staircase": [{"pitch_mm": h, "rows": compare(polygon.pdn, run, h)} for h in (1.0, 0.5, 0.25)],
        "rectangle_peak": {
            key: {k: result["probes"][0][k] for k in ("peak_hz", "peak_mohm")}
            for key, result in (("cosine", analytic), ("fem", rect))
        },
        "uniform_max_relative_complex_difference": float(np.max(abs(values(uniform)[:, 0] / exact - 1))),
        "uniform_frequency_log_slope_l": uniform["sensitivity"]["variables"][0]["frequency"][
            "log_slope"
        ],
    }
    return output


def main(argv=None):
    parser = argparse.ArgumentParser(description="Independent numerical checks for the polygon study")
    parser.add_argument("-o", "--out", type=Path)

    def run(args, parser):
        check_outputs(inputs=[*JOBS.glob("*.json")], out=args.out, html=None)
        emit(check(), args.out)
        return 0

    return run_cli(parser, argv, run)


if __name__ == "__main__":
    raise SystemExit(main())
