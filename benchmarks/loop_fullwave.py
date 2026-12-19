"""Replay saved openEMS probes and compare local low-frequency changes.

This module needs no EM installation. Rebuild the independent time histories
with the stand-alone scripts in benchmarks/external instead.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from scipy.special import betainc

from pcbphys.contract import decode
from pcbphys.loops import solve_file
from pcbphys.loops.evaluate import loop_code_hash

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "artifacts/loop/reference"
EX = ROOT / "examples/loop"
SLOT_CASES = {
    "base2": (2, 9, 0, 3, False),
    "base4": (4, 9, 0, 3, False),
    "base6": (6, 9, 0, 3, False),
    "larger_box": (4, 9, 5, 3, False),
    "longer": (4, 13, 0, 3, False),
    "short_slot": (4, 9, 0, 1.5, False),
    "two_port": (2, 9, 0, 3, True),
}
VIA_CASES = {"near": [1], "far": [3], "double": [1, -1], "skew": [1, -2]}
COUPON_CASES = {
    "thick2": (2, 0.035),
    "thick4": (4, 0.035),
    "sheet4": (4, 0.0),
    "thick8": (8, 0.035),
    "sheet8": (8, 0.0),
}
BAND = np.arange(1, 6) * 1e8
FREQ = np.r_[BAND, 0.75e9, 1e9, 1.5e9, 2e9, 2.5e9, 3e9]
STATUS = "numerical_comparison_only"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def need(cond, message):
    if not cond:
        raise ArithmeticError("Independent EM check failed: " + message)


def _box(primitive):
    return [float(primitive.find(p).attrib[k]) for p in ("P1", "P2") for k in "XYZ"]


def _port_check(props, meta, via):
    """Check physical sign, launch geometry and U/I sampling surfaces from the actual XML."""
    if via:
        dimensions = [(-4, 0.2, 1, 1.2), (4, 0.2, 0, -0.2)]
    else:
        distance = meta["port_offset_mm"]
        width = meta.get("outer_width_mm", meta.get("width_mm")) / 2
        dimensions = [(distance, width, 0, 0.2)]
        if not meta["voltage_odd_symmetry"]:
            dimensions.append((-distance, width, 0, 0.2))
    ports = props.findall("LumpedElement")
    sources = props.findall("Excitation")
    probes = {p.attrib["Name"]: p for p in props.findall("ProbeBox")}
    need(
        len(ports) == len(dimensions)
        and len(probes) == len(ports) * 2
        and len(sources) == (2 if via else 1),
        "port and source count",
    )
    for j, (x, half_width, z0, z1) in enumerate(dimensions):
        extent = [x, -half_width, z0, x, half_width, z1]
        need(
            float(ports[j].attrib["R"]) == 50 and _box(ports[j].find("Primitives/Box")) == extent,
            "50 ohm launch geometry",
        )
        if j < len(sources):
            # The second via port has a reversed z axis AND opposite drive, hence the same vector.
            need(
                [float(t) for t in sources[j].attrib["Excite"].split(",")] == [0, 0, -1]
                and _box(sources[j].find("Primitives/Box")) == extent,
                "source orientation",
            )
        mid = (z0 + z1) / 2
        for kind, typ, sign, support in (
            ("ut", 0, -1, [x, 0, z0, x, 0, z1]),
            ("it", 1, 1 if z1 > z0 else -1, [x, -half_width, mid, x, half_width, mid]),
        ):
            probe = probes[f"port_{kind}_{j + 1}"]
            need(
                int(probe.attrib["Type"]) == typ
                and float(probe.attrib["Weight"]) == sign
                and _box(probe.find("Primitives/Box")) == support,
                "probe sign or position",
            )


def _via_check(props, metal, meta):
    need(
        [_box(p) for p in metal.findall("Box")]
        == [
            [-5, -6, 0, 5, 7, 0],
            [-5, -6, 1, 5, 7, 1],
            [-4, -0.2, 1.2, 0, 0.2, 1.2],
            [0, -0.2, -0.2, 4, 0.2, -0.2],
        ]
        and _box(props.find("Material/Primitives/Box")) == [-5, -6, -0.2, 5, 7, 1.2],
        "via launch and plane dimensions",
    )
    posts = metal.findall("Cylinder")
    loc = [meta["signal_xy_mm"], *meta["returns_xy_mm"]]
    need(
        [_box(p) for p in posts] == [[x, y, -0.2, x, y, 1.2] for x, y in loc]
        and meta["signal_xy_mm"] == [0, 0],
        "post coordinates",
    )
    need(all(float(p.attrib["Radius"]) == meta["post_radius_mm"] for p in posts), "barrel radii")
    pads = metal.findall("Polygon")
    need(len(pads) == len(posts) * 4 and meta["pad_radius_mm"] == 0.3, "pad count")
    theta = np.arange(96) * 2 * np.pi / 96
    for i, pad in enumerate(pads):
        x, y = loc[i // 4]
        vertices = np.array([[float(v.attrib[k]) for k in ("X1", "X2")] for v in pad.findall("Vertex")])
        target = np.column_stack([x + 0.3 * np.cos(theta), y + 0.3 * np.sin(theta)])
        need(
            float(pad.attrib["Elevation"]) == [-0.2, 0, 1, 1.2][i % 4]
            and int(pad.attrib["NormDir"]) == 2
            and vertices.shape == target.shape
            and np.allclose(vertices, target, atol=6e-7, rtol=0),
            "pad polygon",
        )
    holes = props.findall("Material/Primitives/Cylinder")
    gap = 0.04 / meta["outer_dielectric_cells"]
    # CSXCAD writes primitive coordinates as %.6e, including non-terminating
    # 1/6-cell values. Match the serialized coordinate exactly.
    target_holes = [[0, 0, float(f"{h - gap:.6e}"), 0, 0, float(f"{h + gap:.6e}")] for h in (0, 1)]
    need(
        len(holes) == 2
        and meta["antipad_radius_mm"] == 0.5
        and all(float(p.attrib["Radius"]) == 0.5 for p in holes)
        and [_box(p) for p in holes] == target_holes
        and min(int(p.attrib["Priority"]) for p in pads) > max(int(h.attrib["Priority"]) for h in holes)
        and min(int(h.attrib["Priority"]) for h in holes)
        > max(int(b.attrib["Priority"]) for b in metal.findall("Box")[:2]),
        "antipad size, depth or priority",
    )


def _xml_check(path, meta, via):
    root = ET.parse(path).getroot()
    cfg = root.find("FDTD")
    need(
        float(cfg.attrib["MaxTime"]) == 2.5e-9 and float(cfg.attrib["endCriteria"]) == 1e-7,
        "transient target",
    )
    need(float(cfg.find("Excitation").attrib["fc"]) == 1e10, "excitation")
    sides = cfg.find("BoundaryCond").attrib
    half = meta.get("voltage_odd_symmetry", False)
    need(
        len(sides) == 6
        and all(v == ("PEC" if k == "xmin" and half else "PML_8") for k, v in sides.items()),
        "open boundary",
    )
    grid = root.find(".//RectilinearGrid")
    need(float(grid.attrib["DeltaUnit"]) == 1e-3, "grid units")
    axes = []
    for n, axis in zip(meta["cells"], "XYZ", strict=True):
        row = grid.find(axis + "Lines")
        coord = np.fromstring(row.text, sep=",")
        need(
            len(coord) == n == int(row.attrib["Qty"]) and np.all(np.diff(coord) > 0),
            "mesh counts and ordering",
        )
        axes.append(coord)
    need(
        all(any(abs(axes[2] - z) < 1e-10) for z in ([-0.2, 0, 1, 1.2] if via else [0, 0.2])),
        "coincident metal layers",
    )
    props = root.find(".//Properties")
    _port_check(props, meta, via)
    n = meta["outer_dielectric_cells"] if via else meta["dielectric_cells"]
    lo = 1 if via else 0
    need(np.sum((axes[2] >= lo) & (axes[2] <= lo + 0.2)) == n + 1, "dielectric refinement")
    need(
        float(props.find("Material/Property").attrib["Epsilon"].split(",")[0]) == meta["er"],
        "dielectric",
    )
    conductors = props.find("Metal/Primitives")
    if via:
        _via_check(props, conductors, meta)
    elif "copper_mm" in meta:
        t = meta["copper_mm"]
        top = round(t + 0.2, 9)
        need(all(any(abs(axes[2] - z) < 1e-10) for z in (-t, 0, 0.2, top)), "finite copper surfaces")
        coords = [_box(b) for b in conductors.findall("Box")]
        planes = (
            [[1, -6, -t, 30, 7, 0], [0, -6, -t, 30, -3, 0], [0, 3, -t, 30, 7, 0]]
            if meta["aperture_mm"]
            else [[0, -6, -t, 30, 7, 0]]
        )
        need(
            coords == [*planes, [0, -0.1, 0.2, 10, 0.1, top], [10, -0.2, 0.2, 25, 0.2, top]],
            "stepped coupon geometry",
        )
        material = props.find("Material/Primitives/Box")
        need(
            _box(material) == [0, -7, 0, 31, 8, 0.2],
            "board extent",
        )
    else:
        coords = [_box(b) for b in conductors.findall("Box")]
        length = meta["port_offset_mm"]
        low = 0 if half else -length - 1
        trace = [-length if not half else 0, -0.1, 0.2, length, 0.1, 0.2]
        aperture = meta["half_slot_mm"]
        if aperture:
            a, b = aperture
            expected = [[a, -6, 0, length + 1, 7, 0]]
            if not half:
                expected.append([low, -6, 0, -a, 7, 0])
            expected.extend([[low, -6, 0, length + 1, -b, 0], [low, b, 0, length + 1, 7, 0]])
        else:
            expected = [[low, -6, 0, length + 1, 7, 0]]
        need(coords == [*expected, trace], "opening extent and copper dimensions")
        need(
            _box(props.find("Material/Primitives/Box")) == [low, -6, 0, length + 1, 7, 0.2],
            "uniform board extent",
        )
    return axes


def read_case(folder, name, *, via=False, coupon=False):
    file = folder / (name + ".json")
    xml = folder / (name + ".xml")
    label, tag = ("via", "via-") if via else (("slot_coupon", "coupon-") if coupon else ("loop", ""))
    script = ROOT / f"benchmarks/external/{label}_fdtd.py"
    record = decode(file.read_bytes())
    need(
        record["case"] == name and record["format"] == f"pcbphys.loop.{tag}fdtd/1",
        name + " identity",
    )
    need(
        record["time_limit_s"] == 2.5e-9 and record["end_criteria"] == 1e-7,
        name + " declared stopping criteria",
    )
    need(
        sha(xml) == record["xml_sha256"] and sha(script) == record["script_sha256"],
        name + " geometry provenance",
    )
    meta = record["geometry"]
    if coupon and meta["dielectric_cells"] == 8:
        need(
            record.get("refinement_sha256") == sha(ROOT / "benchmarks/external/refine_coupon.py"),
            name + " refinement provenance",
        )
    axes = _xml_check(xml, meta, via)
    half = meta.get("voltage_odd_symmetry", False)
    dt = record["time_step_s"]
    end = record["actual_time_s"]
    need(
        0 < dt < 1e-12 and abs(end / dt - record["iterations"]) < 1e-4 and 2.49e-9 <= end <= 2.501e-9,
        name + " actual end time",
    )
    probes = {}
    residuals = {}
    for k, values in record["probes"].items():
        t, x = np.array(values).T
        cadence = float((t[-1] - t[0]) / (len(t) - 1))
        need(
            len(t) > 500 and cadence > 0 and np.all(np.isfinite(x)) and abs(x).max() > 0,
            name + " invalid samples",
        )
        need(
            np.max(abs(np.diff(t) / cadence - 1)) < 1e-6
            and abs(cadence / dt - round(cadence / dt)) < 1e-5,
            name + " inconsistent sampling",
        )
        need(
            abs(t[0] / dt - (0.5 if "_it_" in k else 0.0)) < 1e-6 and abs(t[-1] - end) < cadence * 1.01,
            name + " Yee offsets or duration",
        )
        probes[k] = (t, x, cadence)
        residuals[k] = float(np.max(abs(x[t > 0.875 * end])) / np.max(abs(x)))
    need(
        set(probes) == {f"port_{p}_{j}" for j in ([1] if half else [1, 2]) for p in ["ut", "it"]},
        name + " probe labels",
    )
    entry = {k: v for k, v in record.items() if k != "probes"}
    entry.update(
        json_sha256=sha(file),
        tail_peak_fraction=residuals,
        stop="time_cap" if abs(record["time_limit_s"] - end) <= dt * 1.01 else "before_cap",
        probe_samples={k: len(v[0]) for k, v in probes.items()},
    )
    return entry, probes, axes


def transform(probes, s, *, end_ns=2.5, taper=None):
    """Separate time axes matter: openEMS I is offset from V by dt_FDTD/2."""
    data = {}
    for key, (t, v, dt) in probes.items():
        use = t <= end_ns * 1e-9
        if taper:
            tail = np.clip((end_ns - 1e9 * t[use]) / (end_ns - 0.45), 0, 1)
            window = betainc(taper, taper, tail)
        else:
            window = 1.0
        data[key] = np.exp(-s[:, None] * t[use]) @ (v[use] * window) * dt
    return data


def odd(data):
    u = data["port_ut_1"] - data.get("port_ut_2", 0.0)
    i = data["port_it_1"] - data.get("port_it_2", 0.0)
    need(np.all(abs(i) > np.max(abs(i)) * 1e-8), "degenerate odd denominator")
    return u / i


def _pairs(seq):
    return [[float(x.real), float(x.imag)] for x in seq]


def scattering(data):
    """Symmetric fixture only. Include the sampled residual incident wave a2."""
    v1, v2 = data["port_ut_1"], data["port_ut_2"]
    i1, i2 = data["port_it_1"], data["port_it_2"]
    a, b = v1 + 50 * i1, v1 - 50 * i1
    c, d = v2 + 50 * i2, v2 - 50 * i2
    odd_mode = (b - d) / (a - c)
    even_mode = (b + d) / (a + c)
    s11 = (even_mode + odd_mode) / 2
    s21 = (even_mode - odd_mode) / 2
    need(np.max(abs(c / a)) < 0.05 and np.all(np.isfinite(s21)), "port 2 normalization")
    return {
        "s11": _pairs(s11),
        "s21": _pairs(s21),
        "max_a2_over_a1": float(np.max(abs(c / a))),
        "peak_singular_value": float(max(np.max(abs(odd_mode)), np.max(abs(even_mode)))),
    }


def intercept(values):
    """Even low-frequency expansion. Use the constant term in f^2 up to f^4."""
    return float(np.polynomial.polynomial.polyfit((BAND * 1e-9) ** 2, values[: len(BAND)], 2)[0])


def _series(z, f):
    return np.imag(z) * 1e9 / (np.pi * f)


def slot_case(name, folder=REF / "fdtd"):
    n, length, pad, b, full = SLOT_CASES[name]
    rows = []
    for cut in [False, True]:
        row = read_case(folder, name + ("_slot" if cut else "_solid"))
        meta = row[0]["geometry"]
        expected = {
            "dielectric_cells": n,
            "port_offset_mm": length,
            "half_slot_mm": [1, b] if cut else None,
            "box_extra_mm": pad,
            "voltage_odd_symmetry": not full,
            "width_mm": 0.2,
            "height_mm": 0.2,
            "er": 4.2,
            "plane_y_mm": [-6, 7],
        }
        need(all(meta[k] == v for k, v in expected.items()), name + " fixture")
        rows.append(row)
    (a, p, axes), (bmeta, q, bxes) = rows
    need(all(np.array_equal(u, v) for u, v in zip(axes, bxes, strict=True)), name + " unpaired meshes")
    windows = {}
    for limit in [1.5, 2.0, 2.5]:
        solid, slot = [transform(data, 2j * np.pi * FREQ, end_ns=limit) for data in [p, q]]
        zs, zc = odd(solid), odd(slot)
        values = _series(zc - zs, FREQ)
        windows[str(limit)] = intercept(values)
    target = solve_file(EX / ("slot-short.json" if name == "short_slot" else "slot.json"))
    need(target["status"] == "ok", "fast slot model")
    fast = target["metrics"]["value_nh"]
    l0 = windows["2.5"]
    need(l0 > 0 and np.all(np.isfinite(values)), name + " invalid extraction")
    result = {
        "solid": a,
        "slot": bmeta,
        "excess_nh": l0,
        "window_estimates_nh": windows,
        "max_window_change_nh": float(max(abs(v - l0) for v in windows.values())),
        "effective_series_change_nh": values.tolist(),
        "solid_z_odd_ohm": _pairs(zs),
        "slot_z_odd_ohm": _pairs(zc),
        "fast_nh": fast,
        "fast_minus_fdtd_nh": fast - l0,
        "fast_relative_difference": fast / l0 - 1,
        "fast_board_sha256": target["geometry"]["board_sha256"],
    }
    if full:
        result.update(solid_two_port=scattering(solid), slot_two_port=scattering(slot))
    return result


def via_estimates(probes):
    """Odd-drive port inductance includes launches. Only differences go to the model comparison."""
    values = {}
    for power in (5, 7, 9):
        z = odd(transform(probes, 2j * np.pi * BAND, taper=power))
        values[f"taper_{power}"] = intercept(_series(z, BAND))
    # Real Laplace samples attenuate the long-lived cavity modes without
    # relying on a hard end to the transient. Use a different integration.
    for lower, upper in ((4, 9), (5, 10)):
        s = np.linspace(lower, upper, 12) * 1e9
        port = odd(transform(probes, s))
        coeff = np.polynomial.polynomial.polyfit((s * 1e-9) ** 2, 2e9 * port / s, 2)
        values[f"laplace_{lower}_{upper}"] = float(coeff[0])
    raw = {}
    for end in (1.5, 2.0, 2.5):
        z = odd(transform(probes, 2j * np.pi * BAND, end_ns=end))
        raw[str(end)] = intercept(_series(z, BAND))
    data = transform(probes, 2j * np.pi * BAND, taper=7)
    asym = {}
    for key in ("ut", "it"):
        a, b = [data[f"port_{key}_{p}"] for p in (1, 2)]
        asym[key] = float(max(abs((a + b) / (a - b))))
    need(
        max(asym.values()) < 0.02 and all(v > 0 for v in values.values()), "via differential excitation"
    )
    return {
        "total_path_nh": values["taper_7"],
        "estimates_nh": values,
        "rejected_rectangular_window_nh": raw,
        "max_common_over_differential": asym,
    }


def via_series(n, folder=REF / "via-fdtd"):
    reference = None
    results = {}
    for name, positions in VIA_CASES.items():
        run, data, axes = read_case(folder, name + str(n), via=True)
        geo = run["geometry"]
        need(
            geo["returns_xy_mm"] == [[0, y] for y in positions]
            and geo["outer_dielectric_cells"] == n
            and geo["post_radius_mm"] == 0.17
            and geo["plane_z_mm"] == [0, 1]
            and geo["er"] == 4.2
            and geo["excitation"] == [1, -1],
            "via dimensions",
        )
        if reference is not None:
            need(
                all(np.array_equal(a, b) for a, b in zip(reference, axes, strict=True)),
                "via meshes differ",
            )
        reference = axes
        model = solve_file(EX / ("via-" + name + ".json"))
        need(model["status"] == "ok", "fast via model")
        m = model["metrics"]
        results[name] = {
            "reference": run,
            **via_estimates(data),
            "fast_barrel_nh": m["value_nh"],
            "fast_aperture_nh": m["alternative_aperture_source"]["value_nh"],
            "fast_board_sha256": model["geometry"]["board_sha256"],
        }
    comparisons = {}
    for left, right in [("far", "near"), ("near", "double"), ("near", "skew"), ("skew", "double")]:
        a, b = results[left], results[right]
        shifts = {k: v - b["estimates_nh"][k] for k, v in a["estimates_nh"].items()}
        em = shifts["taper_7"]
        spread = max(abs(v - em) for v in shifts.values())
        direct = a["fast_barrel_nh"] - b["fast_barrel_nh"]
        alt = a["fast_aperture_nh"] - b["fast_aperture_nh"]
        stable = spread <= max(0.005, 0.05 * abs(em)) and abs(em) > spread
        comparisons[left + "-" + right] = {
            "left": left,
            "right": right,
            "estimated_changes_nh": shifts,
            "max_extraction_change_nh": spread,
            "fdtd_delta_nh": em,
            "barrel_delta_nh": direct,
            "aperture_delta_nh": alt,
            "stable_extraction": stable,
            "same_sign": bool(em * direct > 0 and em * alt > 0) if stable else None,
            "barrel_relative_difference": direct / em - 1 if stable else None,
            "aperture_relative_difference": alt / em - 1 if stable else None,
        }
    return {"cells_through_outer_dielectric": n, "cases": results, "changes": comparisons}


def coupon_case(label, folder=REF / "coupon-fdtd"):
    n, t = COUPON_CASES[label]
    paired = []
    for cut in (False, True):
        key = label + ("_slot" if cut else "_solid")
        row, data, axes = read_case(folder, key, coupon=True)
        board = "split.kicad_pcb" if cut else "step.kicad_pcb"
        meta = row["geometry"]
        need(
            row["board"] == board and sha(EX.parent / "si/boards" / board) == row["board_sha256"],
            "stepped board identity",
        )
        need(
            meta["dielectric_cells"] == n
            and meta["copper_mm"] == t
            and meta["er"] == 4.2
            and meta["port_offset_mm"] == 25
            and meta["aperture_mm"] == ([2, 6] if cut else None),
            "holdout geometry",
        )
        paired.append((row, data, axes))
    (a, p, first), (b, q, second) = paired
    need(all(np.array_equal(u, v) for u, v in zip(first, second, strict=True)), "matched holdout mesh")
    f = np.arange(1, 11) * 25e6
    values = {}
    for end in (1.5, 2.0, 2.5):
        u, v = [odd(transform(probes, 2j * np.pi * f, end_ns=end)) for probes in (p, q)]
        effective = _series(v - u, f)
        values[str(end)] = float(np.polynomial.polynomial.polyfit((f * 1e-9) ** 2, effective, 2)[0])
    change = values["2.5"]
    low = float(np.polynomial.polynomial.polyfit((f[:6] * 1e-9) ** 2, effective[:6], 1)[0])
    fast = solve_file(EX / "slot.json")["metrics"]["value_nh"]
    spread = max([abs(change - v) for v in values.values()] + [abs(change - low)])
    grid_hash = hashlib.sha256()
    for coordinates in first:
        grid_hash.update(np.asarray(coordinates, dtype="<f8").tobytes())
    return {
        "solid": a,
        "slot": b,
        "grid_sha256": grid_hash.hexdigest(),
        "fit_hz": f.tolist(),
        "window_estimates_nh": values,
        "narrower_band_nh": low,
        "effective_series_change_nh": effective.tolist(),
        "excess_nh": change,
        "max_extraction_change_nh": spread,
        "stable_extraction": spread < 0.02,
        "fast_nh": fast,
        "fast_relative_difference": fast / change - 1 if spread < 0.02 else None,
    }


def stepped_holdout(folder=REF / "coupon-fdtd"):
    cases = {name: coupon_case(name, folder) for name in COUPON_CASES}
    shifts = {}
    for n in (4, 8):
        a, b = cases[f"thick{n}"], cases[f"sheet{n}"]
        need(a["grid_sha256"] == b["grid_sha256"], "thickness comparison must share a mesh")
        shifts[str(n)] = a["excess_nh"] - b["excess_nh"]
    return {
        "cases": cases,
        "thick_mesh_4_minus_2_nh": cases["thick4"]["excess_nh"] - cases["thick2"]["excess_nh"],
        "thick_mesh_8_minus_4_nh": cases["thick8"]["excess_nh"] - cases["thick4"]["excess_nh"],
        "sheet_mesh_8_minus_4_nh": cases["sheet8"]["excess_nh"] - cases["sheet4"]["excess_nh"],
        "thickness_change_nh": shifts,
        "all_extractions_stable": all(case["stable_extraction"] for case in cases.values()),
    }


def via_controls(levels):
    """Keep non-monotone mesh changes. Do not extrapolate staircased cylinders."""
    changes = {}
    for key in levels["2"]["changes"]:
        proposals = [levels[n]["changes"][key] for n in ("2", "4", "6")]
        rough, medium, fine = [p["fdtd_delta_nh"] for p in proposals]
        variation = max(rough, medium, fine) - min(rough, medium, fine)
        window = max(p["max_extraction_change_nh"] for p in proposals)
        evidence = variation + window
        resolved = (
            all(p["stable_extraction"] for p in proposals)
            and all(p["fdtd_delta_nh"] * fine > 0 for p in proposals)
            and abs(fine) > evidence
        )
        changes[key] = {
            "mesh_4_minus_2_nh": medium - rough,
            "mesh_6_minus_4_nh": fine - medium,
            "mesh_range_nh": variation,
            "max_extraction_change_nh": window,
            "observed_spread_nh": evidence,
            "resolved_sign": bool(resolved),
            "direction_agrees": all(p["same_sign"] for p in proposals) if resolved else None,
        }
    return changes


def evaluate():
    slot = {name: slot_case(name) for name in SLOT_CASES}

    def delta(a, b):
        return slot[a]["excess_nh"] - slot[b]["excess_nh"]

    checks = {
        "mesh_4_minus_2_nh": delta("base4", "base2"),
        "mesh_6_minus_4_nh": delta("base6", "base4"),
        "box_change_nh": delta("larger_box", "base4"),
        "port_distance_change_nh": delta("longer", "base4"),
        "full_minus_half_domain_nh": delta("two_port", "base2"),
        "slot_reduction_fdtd_nh": delta("base4", "short_slot"),
        "slot_reduction_fast_nh": slot["base4"]["fast_nh"] - slot["short_slot"]["fast_nh"],
    }
    via = {str(n): via_series(n) for n in (2, 4, 6)}
    changes = via_controls(via)
    return {
        "format": "pcbphys.loop.fullwave/1",
        "evidence": STATUS,
        "hardware_validation": "not_established",
        "code_sha256": loop_code_hash(),
        "processor_sha256": sha(__file__),
        "slot": {
            "frequency_hz": FREQ.tolist(),
            "fit_hz": BAND.tolist(),
            "cases": slot,
            "controls": checks,
        },
        "via": {"fit_hz": BAND.tolist(), "levels": via, "controls": changes},
        "holdout": stepped_holdout(),
        "limitations": [
            "Both solver families use ideal copper. Neither is a measured hardware reference.",
            "Time cap may be reached before decay. Compare windows and extractions.",
            "A slot changes odd terminal impedance. Only its low-frequency slope is compared.",
            "Via terminal paths include launches, end fields and plane spreading. Compare only matched changes.",
            "Observed variations are not bounds. No result calibrates the fast solver.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", type=Path, default=REF / "fullwave.json")
    args = parser.parse_args()
    result = evaluate()
    args.o.parent.mkdir(exist_ok=True, parents=True)
    args.o.write_text(
        json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8"
    )
    print(result["slot"]["controls"], result["via"]["controls"])


if __name__ == "__main__":
    main()
