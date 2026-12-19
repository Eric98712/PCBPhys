"""Six-layer, finite-length via benchmark. Check ranking only, never sum the local windows."""

from __future__ import annotations

import json
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from xml.etree import ElementTree

import numpy as np

from benchmarks import loop_fullwave as common
from pcbphys.contract import digest
from pcbphys.loops import solve_file
from pcbphys.loops.evaluate import loop_code_hash, verify_result

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "artifacts/multilayer/reference"
SOURCE = ROOT / "benchmarks/external/multilayer_via_fdtd.py"
RETURNS = {"far": [3.0], "near": [1.0], "double": [-1.0, 1.0]}
LEVELS = (2, 4, 6)
CUTS_NS = (1.5, 1.75, 2.0, 2.25, 2.5)
TAIL_NS = 0.25
PLANES = [[0.0, 0.035], [0.195, 0.23], [0.41, 0.445], [0.745, 0.78], [1.37, 1.405], [1.565, 1.6]]
EPS = [4.1, 3.7, 4.4, 4.2, 4.1]


def _sha(file):
    return sha256(file.read_bytes()).hexdigest()


def _check_xml(file, geo):
    root = ElementTree.parse(file)
    grid = root.find("ContinuousStructure/RectilinearGrid")
    props = root.find("ContinuousStructure/Properties")
    fdtd = root.find("FDTD")
    if (
        float(grid.get("DeltaUnit")) != 0.001
        or float(fdtd.get("MaxTime")) != 2.5e-9
        or float(fdtd.get("endCriteria")) != 1e-12
        or float(fdtd.find("Excitation").get("fc")) != 1e10
    ):
        raise ValueError("Units")
    if [int(grid.find(axis + "Lines").get("Qty")) for axis in "XYZ"] != geo["cells"]:
        raise ValueError("Grid count")
    if root.find("FDTD/BoundaryCond").attrib != {
        axis + side: "PML_8" for axis in "xyz" for side in ("min", "max")
    }:
        raise ValueError("Absorbing boundary")
    x, y, z = [np.fromstring(grid.find(a + "Lines").text, sep=",") for a in "XYZ"]
    if (
        [len(x), len(y), len(z)] != geo["cells"]
        or any(not np.all(np.diff(a) > 0) for a in (x, y, z))
        or any(min(abs(z - u)) > 1e-9 for row in PLANES for u in row)
        or not np.allclose([min(abs(a[a > 0])) for a in (x, y)], 0.2 / geo["n"], rtol=0, atol=1e-9)
    ):
        raise ValueError("Unmatched planar pitch or thickness grid")
    mats = props.findall("Material")
    if (
        [float(m.find("Property").get("Epsilon").split(",")[0]) for m in mats] != EPS
        or any(m.get("Isotropy") != "1" for m in mats)
        or [len(m.findall("Primitives/Cylinder")) for m in mats] != [1, 0, 2, 0, 1]
    ):
        raise ValueError("Permittivity")
    if [common._box(m.find("Primitives/Box")) for m in mats] != [
        [-5, -6, a[1], 5, 7, b[0]] for a, b in pairwise(PLANES)
    ]:
        raise ValueError("Incorrect spacing between reference layers")
    metal = props.find("Metal/Primitives")
    if [common._box(p) for p in metal.findall("Box")] != [
        [-5, -6, a, 5, 7, b] for a, b in PLANES[1:-1]
    ] + [[-4, -0.2, 0, 0, 0.2, 0.035], [0, -0.2, 1.565, 4, 0.2, 1.6]]:
        raise ValueError("Missing or displaced reference")
    holes = props.findall("Material/Primitives/Cylinder")
    if (
        [float(p.get("Radius")) for p in holes] != [0.5] * 4
        or [common._box(p) for p in holes] != [[0, 0, a, 0, 0, b] for a, b in PLANES[1:-1]]
        or any(p.get("Priority") != "6" for p in holes)
    ):
        raise ValueError("Antipads")
    posts = [p for p in metal.findall("Cylinder") if p.get("Priority") == "9"]
    if any(float(p.get("Radius")) != 0.17 for p in posts) or [common._box(p) for p in posts] != [
        [0, y, 0, 0, y, 1.6] for y in [0.0, *geo["return_y_mm"]]
    ]:
        raise ValueError("Via posts")
    lands = [p for p in metal.findall("Cylinder") if p.get("Priority") == "8"]
    if any(float(p.get("Radius")) != 0.3 for p in lands) or [common._box(p) for p in lands] != [
        [0, y, a, 0, y, b] for y in [0.0, *geo["return_y_mm"]] for a, b in PLANES
    ]:
        raise ValueError("Missing lands")
    if [float(p.get("R")) for p in props.findall("LumpedElement")] != [50.0, 50.0]:
        raise ValueError("Port resistance")
    if [list(map(float, p.get("Excite").split(","))) for p in props.findall("Excitation")] != [
        [0, 0, 1],
        [0, 0, 1],
    ] or any(p.get("Enabled") != "1" or float(p.get("Delay")) != 0 for p in props.findall("Excitation")):
        raise ValueError("Excite z signs do not give opposed voltages at outward ports")
    for kind in ("Excitation", "LumpedElement"):
        if [common._box(p.find("Primitives/Box")) for p in props.findall(kind)] != [
            [-4, -0.2, 0.195, -4, 0.2, 0.035],
            [4, -0.2, 1.405, 4, 0.2, 1.565],
        ]:
            raise ValueError("Excitation or port position")
    probes = props.findall("ProbeBox")
    expected = {
        "port_ut_1": ("0", -1, [-4, 0, 0.195, -4, 0, 0.035]),
        "port_it_1": ("1", -1, [-4, -0.2, 0.115, -4, 0.2, 0.115]),
        "port_ut_2": ("0", -1, [4, 0, 1.405, 4, 0, 1.565]),
        "port_it_2": ("1", 1, [4, -0.2, 1.485, 4, 0.2, 1.485]),
    }
    if (
        len(probes) != 4
        or {
            p.get("Name"): (p.get("Type"), float(p.get("Weight")), common._box(p.find("Primitives/Box")))
            for p in probes
        }
        != expected
    ):
        raise ValueError("Voltage/current probe location, type or direction")
    return _sha_grid(grid)


def _sha_grid(grid):
    return digest({axis: grid.find(axis + "Lines").text for axis in "XYZ"})


def _read(name, n, folder):
    stem = folder / f"{name}-{n}"
    meta = json.loads(stem.with_suffix(".json").read_bytes())
    geo = meta["geometry"]
    xml = stem.with_suffix(".xml")
    raw = stem.with_suffix(".npz")
    if (
        meta["format"] != "pcbphys.multilayer.via-fdtd/1"
        or meta["case"] != stem.name
        or meta["script_sha256"] != _sha(SOURCE)
        or meta["xml_sha256"] != _sha(xml)
        or meta["npz_sha256"] != _sha(raw)
    ):
        raise ValueError("Check via record fingerprints")
    if (
        geo["return_y_mm"] != RETURNS[name]
        or geo["er"] != EPS
        or geo["layers"] != PLANES
        or geo["height_mm"] != [0.16, 0.18, 0.30, 0.59, 0.16]
        or geo["x_mm"] != [-5, 5]
        or geo["y_mm"] != [-6, 7]
        or geo["n"] != n
        or geo["copper_mm"] != 0.035
        or geo["port_drive"] != [1, -1]
        or geo["port_x_mm"] != [-4.0, 4.0]
        or geo["post_radius_mm"] != 0.17
        or geo["antipad_radius_mm"] != 0.5
        or geo["land_radius_mm"] != 0.30
        or geo["trace_width_mm"] != 0.4
        or geo["xy_pitch_mm"] != 0.2 / n
        or meta["time_limit_s"] != 2.5e-9
        or meta["end_criteria"] != 1e-12
    ):
        raise ValueError("Invalid stack or return arrangement")
    grid = _check_xml(xml, geo)
    dt = meta["time_step_s"]
    stop = meta["actual_time_s"]
    if (
        not 0 < dt < 1e-12
        or not CUTS_NS[-1] * 1e-9 - 1.5 * dt <= stop <= meta["time_limit_s"] + dt
        or abs(stop - dt * meta["iterations"]) > 2 * dt
        or meta["reached_time_limit"] != (stop >= meta["time_limit_s"] - 1.5 * dt)
    ):
        raise ValueError("Incomplete via transient")
    probes = {}
    with np.load(raw, allow_pickle=False) as arrays:
        if set(arrays.files) != {f"port_{kind}_{j}" for kind in ("ut", "it") for j in (1, 2)}:
            raise ValueError("Incorrect via probe inventory")
        for i in (1, 2):
            for kind in ("ut", "it"):
                label = f"port_{kind}_{i}"
                t, x = arrays[label].T
                ds = np.diff(t)
                if (
                    not np.all(np.isfinite(t))
                    or not np.all(np.isfinite(x))
                    or len(t) < 300
                    or not np.any(x)
                    or abs(t[0] / dt - (0.5 if kind == "it" else 0)) > 1e-6
                    or np.max(abs(ds / dt - round(float(ds.mean() / dt)))) > 1e-5
                    or np.max(ds) > 3e-12
                    or np.min(ds) <= 0
                    or abs(t[-1] - stop) > 3 * np.mean(ds)
                ):
                    raise ValueError("Invalid voltage/current samples")
                probes[label] = t, x, float(np.mean(ds))
    t_v = probes["port_ut_1"][0]
    t_i = probes["port_it_1"][0]
    if (
        not np.array_equal(t_v, probes["port_ut_2"][0])
        or not np.array_equal(t_i, probes["port_it_2"][0])
        or len(t_i) != len(t_v)
        or np.max(abs((t_i - t_v) / dt - 0.5)) > 1e-6
    ):
        raise ValueError("Unmatched terminal sample clocks")
    return meta, grid, probes


def _truncation(probes):
    """Reapply the same smooth taper at five record lengths, on each probe's own clock."""
    fractions = {}
    for key, (t, x, dt) in probes.items():
        if t[-1] < CUTS_NS[-1] * 1e-9 - 3 * dt:
            raise ValueError("Probe record shorter than the requested observation window")
        tail = x[(t >= (CUTS_NS[-1] - TAIL_NS) * 1e-9) & (t <= CUTS_NS[-1] * 1e-9)]
        peak = float(np.max(abs(x)))
        if not peak > 0 or not np.isfinite(peak) or not len(tail):
            raise ValueError("Missing probe amplitude or tail")
        fractions[key] = float(np.max(abs(tail)) / peak)
    values = []
    for end in CUTS_NS:
        spectrum = common.transform(probes, 2j * np.pi * common.BAND, end_ns=end, taper=7)
        values.append(common.intercept(common._series(common.odd(spectrum), common.BAND)))
    if not np.all(np.isfinite(values)):
        raise ArithmeticError("Nonfinite truncated low-frequency estimate")
    return fractions, values


def estimates(probes):
    # Opposite excitation does not imply perfect odd symmetry on an asymmetric stack.
    # Measure both ports, retain common-mode residuals, and test multiple estimators.
    fractions, cuts = _truncation(probes)
    estimates = {"taper_7": cuts[-1]}
    for power in (5, 9):
        z = common.odd(common.transform(probes, 2j * np.pi * common.BAND, taper=power))
        estimates[f"taper_{power}"] = common.intercept(common._series(z, common.BAND))
    for lower, upper in ((4, 9), (5, 10)):
        s = np.linspace(lower, upper, 12) * 1e9
        z = common.odd(common.transform(probes, s))
        estimates[f"laplace_{lower}_{upper}"] = float(
            np.polynomial.polynomial.polyfit((s * 1e-9) ** 2, 2e9 * z / s, 2)[0]
        )
    if not all(np.isfinite(x) and x > 0 for x in estimates.values()):
        raise ArithmeticError("Invalid low-frequency estimate")
    data = common.transform(probes, 2j * np.pi * common.BAND, taper=7)
    ratios = {}
    for key in ("ut", "it"):
        a, b = [data[f"port_{key}_{p}"] for p in (1, 2)]
        ratios[key] = float(np.max(abs((a + b) / (a - b))))
    return {
        "estimates_nh": estimates,
        "total_fixture_nh": estimates["taper_7"],
        "max_common_over_differential": ratios,
        "tail_fraction": fractions,
        "truncation_nh": cuts,
        "spread_nh": float(np.ptp(list(estimates.values()))),
    }


def _difference(a, b):
    diff = {k: v - b["estimates_nh"][k] for k, v in a["estimates_nh"].items()}
    cuts = [x - y for x, y in zip(a["truncation_nh"], b["truncation_nh"], strict=True)]
    if len(cuts) != len(CUTS_NS) or cuts[-1] != diff["taper_7"]:
        raise ValueError("Missing cuts or inconsistent nominal via extraction")
    return {
        "values_nh": diff,
        "nominal_nh": diff["taper_7"],
        "spread_nh": float(np.ptp(list(diff.values()))),
        "ranking_agrees": all(v > 0 for v in diff.values()),
        "truncation_nh": cuts,
        "truncation_ranking_agrees": all(v > 0 for v in cuts),
    }


def local(name):
    rows = []
    for i, h in enumerate([0.18, 0.30, 0.59], 1):
        result = solve_file(ROOT / f"examples/multilayer/barrel-6-{name}-{i}.json")
        verify_result(result)
        geom = result["resolved"]
        signal = geom["signal"]
        rel = sorted(p["y_mm"] - signal["y_mm"] for p in geom["returns"])
        if (
            rel != RETURNS[name]
            or geom["height_mm"] != h
            or signal["radius_mm"] != 0.17
            or not 0.49 < geom["antipad_radius_mm"] < 0.51
        ):
            raise ValueError("Local fixture mismatch")
        rows.append(
            {
                "layers": result["geometry"]["layers"],
                "height_mm": h,
                "value_nh": result["metrics"]["value_nh"],
                "board_sha256": result["geometry"]["board_sha256"],
            }
        )
    return rows


def benchmark(folder=None):
    folder = folder or BASE / "via-fdtd"
    levels = {}
    for n in LEVELS:
        rows = {}
        grids = set()
        for name in RETURNS:
            meta, grid, data = _read(name, n, folder)
            grids.add(grid)
            rows[name] = {
                **estimates(data),
                "metadata_sha256": _sha(folder / f"{name}-{n}.json"),
                **{
                    k: meta[k]
                    for k in ("openems", "csxcad", "iterations", "actual_time_s", "reached_time_limit")
                },
            }
        if len(grids) != 1:
            raise ValueError("Compare layouts on identical meshes only")
        deltas = {
            f"{a}_minus_{b}": _difference(rows[a], rows[b])
            for a, b in (("far", "near"), ("near", "double"))
        }
        levels[str(n)] = {
            "grid_sha256": grids.pop(),
            "cells": meta["geometry"]["cells"],
            "cases": rows,
            "deltas": deltas,
        }
    windows = {key: local(key) for key in RETURNS}
    cases = [r for level in levels.values() for r in level["cases"].values()]
    contrasts = [d for level in levels.values() for d in level["deltas"].values()]
    summary = {
        "count": len(LEVELS) * len(RETURNS),
        "local_ranking": all(
            windows["far"][i]["value_nh"]
            > windows["near"][i]["value_nh"]
            > windows["double"][i]["value_nh"]
            for i in range(3)
        ),
        "all_wave_rankings": all(d["ranking_agrees"] for d in contrasts),
        "all_cut_rankings": all(d["truncation_ranking_agrees"] for d in contrasts),
        "max_tail_fraction": max(max(r["tail_fraction"].values()) for r in cases),
        "max_case_cut_change_nh": max(
            abs(y - r["total_fixture_nh"]) for r in cases for y in r["truncation_nh"]
        ),
        "max_delta_cut_change_nh": max(
            abs(y - d["nominal_nh"]) for d in contrasts for y in d["truncation_nh"]
        ),
        "max_delta_final_cut_change_nh": max(
            abs(d["truncation_nh"][-2] - d["nominal_nh"]) for d in contrasts
        ),
        "max_delta_estimator_spread_nh": max(d["spread_nh"] for d in contrasts),
        "max_delta_last_grid_change_nh": max(
            abs(levels["6"]["deltas"][k]["nominal_nh"] - d["nominal_nh"])
            for k, d in levels["4"]["deltas"].items()
        ),
        "time_limited": sum(r["reached_time_limit"] for r in cases),
        "largest_common_fraction": max(max(r["max_common_over_differential"].values()) for r in cases),
    }
    body = {
        "format": "pcbphys.multilayer.via/1",
        "code_sha256": loop_code_hash(),
        "script_sha256": _sha(Path(__file__)),
        "geometry_script_sha256": _sha(SOURCE),
        "helper_sha256": _sha(Path(common.__file__)),
        "truncation_end_ns": list(CUTS_NS),
        "tail_length_ns": TAIL_NS,
        "frequency_hz": common.BAND.tolist(),
        "summary": summary,
        "levels": levels,
        "windows": windows,
        "scope": "Ranking of opposed-drive low-frequency changes on a cropped 10 x 13 mm six-layer fixture. Includes launches and omits the ground test pad and lead. No full-board claim or summed-window estimate.",
    }
    return {**body, "result_sha256": digest(body)}


if __name__ == "__main__":
    result = benchmark()
    (BASE / "via.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8", newline="\n"
    )
    print(result["summary"])
