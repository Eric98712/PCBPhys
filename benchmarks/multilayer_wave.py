"""Reduce the independent openEMS uniform-section probes without loading openEMS."""

from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree

import numpy as np

from benchmarks.multilayer_reference import CASES, LENGTH_MM, T, predicted

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "artifacts/multilayer/reference"
GEN = ROOT / "benchmarks/external/multilayer_fdtd.py"
LAUNCH_GEN = GEN.with_name("multilayer_launch_fdtd.py")
FREQ = np.arange(1.0, 4.01, 0.25) * 1e9
MESHES = ("coarse", "middle", "fine", "wider", "longer", "dense")
MODES = ("even", "odd")
SITES = {"ll": -6.0, "l": -3.0, "c": 0.0, "r": 3.0, "rr": 6.0}
GRIDS = {"coarse": (6, 1, 0.30), "middle": (12, 2, 0.20), "fine": (18, 3, 0.15), "dense": (30, 5, 0.15)}


def _fingerprint(path):
    return sha256(path.read_bytes()).hexdigest()


def _verify_xml(xml, meta):
    tree = ElementTree.parse(xml)
    geom = meta["geometry"]
    fdtd = tree.find("FDTD")
    grid = tree.find("ContinuousStructure/RectilinearGrid")
    props = tree.find("ContinuousStructure/Properties")
    bc = fdtd.find("BoundaryCond")
    mesh = geom["mesh"]
    mode = geom["mode"]
    wall = 5.0 if mesh == "wider" else 3.0
    symmetry = "PMC" if mode == "even" else "PEC"
    across, thru, dx = GRIDS.get(mesh, GRIDS["middle"])
    half = geom["half_mm"]
    bottom = geom["lower_mm"]
    top = bottom + T
    roof = top + geom["upper_mm"]
    limit = (7.5 if mesh == "longer" or half == 42 else 2.5 if half == 15 else 5.0) * 1e-9
    if (
        not np.isclose(meta["time_limit_s"], limit, rtol=1e-10, atol=0)
        or not np.isclose(float(fdtd.get("MaxTime")), limit, rtol=1e-10, atol=0)
        or meta["end_criteria"] != 1e-12
        or float(fdtd.get("endCriteria")) != 1e-12
        or float(fdtd.find("Excitation").get("fc")) != 1e10
        or geom["dx_mm"] != dx
        or geom["wall_mm"] != wall
        or geom["symmetry"] != symmetry
        or bc.attrib
        != {"xmin": "PMC", "xmax": "PMC", "ymin": symmetry, "ymax": "PEC", "zmin": "PEC", "zmax": "PEC"}
        or [int(grid.find(axis + "Lines").get("Qty")) for axis in "XYZ"] != geom["cells"]
        or float(grid.get("DeltaUnit")) != 0.001
    ):
        raise ValueError("Incorrect time limit, symmetry, units or mesh")
    x, y, z = [np.fromstring(grid.find(a + "Lines").text, sep=",") for a in "XYZ"]
    if (
        [len(x), len(y), len(z)] != geom["cells"]
        or any(not np.all(np.diff(a) > 0) for a in (x, y, z))
        or not np.allclose(np.diff(x), dx, rtol=0, atol=1e-10)
        or not np.allclose(
            [x[0], x[-1], y[0], y[-1], z[0], z[-1]],
            [-half - 2 * dx, half + 2 * dx, 0, wall, 0, roof],
            rtol=0,
            atol=1e-10,
        )
    ):
        raise ValueError("Unexpected domain or longitudinal sampling")

    def idx(a, target):
        i = int(np.argmin(abs(a - target)))
        if abs(a[i] - target) > 1e-10:
            raise ValueError("Grid misses a material interface")
        return i

    left, right = idx(y, 0.38), idx(y, 0.62)
    lo, hi = idx(z, bottom), idx(z, top)
    if right - left != across or hi - lo != thru:
        raise ValueError("Wrong conductor discretization")

    def box(prop, expected):
        b = prop.find("Primitives/Box")
        values = [float(b.find(p).get(a)) for p in ("P1", "P2") for a in "XYZ"]
        if not np.allclose(values, expected, atol=1e-9, rtol=1e-6):
            raise ValueError("Incorrect location: " + prop.get("Name"))

    mats = props.findall("Material")
    if [float(m.find("Property").get("Epsilon").split(",")[0]) for m in mats] != [
        geom["lower_er"],
        geom["upper_and_side_er"],
    ]:
        raise ValueError("Wrong dielectric constants")
    box(mats[0], [x[0], 0, 0, x[-1], wall, bottom])
    box(mats[1], [x[0], 0, bottom, x[-1], wall, roof])
    box(props.find("Metal"), [-half, 0.38, bottom, half, 0.62, top])
    ports = props.findall("LumpedElement")
    if [float(p.get("R")) for p in ports] != [50.0, 50.0] or len(props.findall("Excitation")) != 1:
        raise ValueError("Expected two 50 ohm ports with one excitation")
    for port, x0 in zip(ports, (-half, half), strict=True):
        box(port, [x0, 0.38, 0, x0, 0.62, bottom])
    box(props.find("Excitation"), [-half, 0.38, 0, -half, 0.62, bottom])

    def probe(name, kind, coords):
        p = props.find(f"ProbeBox[@Name='{name}']")
        if (
            p is None
            or p.get("Type") != str(kind)
            or float(p.get("Weight")) != 1
            or (kind == 1 and p.get("NormDir") != "0")
        ):
            raise ValueError("Incorrect probe type or orientation: " + name)
        box(p, coords)

    for label, x0 in SITES.items():
        probe("u_b_" + label, 0, [x0, 0.5, bottom, x0, 0.5, 0])
        probe("u_t_" + label, 0, [x0, 0.5, top, x0, 0.5, roof])
    for label, x0 in (("l", -dx / 2), ("r", dx / 2)):
        probe(
            "i_" + label,
            1,
            [
                x0,
                (y[left - 1] + y[left]) / 2,
                (z[lo - 1] + z[lo]) / 2,
                x0,
                (y[right] + y[right + 1]) / 2,
                (z[hi] + z[hi + 1]) / 2,
            ],
        )


def _read(folder, case, mode, mesh, *, half=15):
    extra = half != 15
    stem = folder / (f"{case}-{mode}-{mesh}" + (f"-x{half}" if extra else ""))
    meta = json.loads(stem.with_suffix(".json").read_bytes())
    xml = stem.with_suffix(".xml")
    npz = stem.with_suffix(".npz")
    if (
        meta["format"] != ("pcbphys.multilayer.launch-fdtd/1" if extra else "pcbphys.multilayer.fdtd/1")
        or meta["case"] != stem.name
        or meta["script_sha256"] != _fingerprint(LAUNCH_GEN if extra else GEN)
        or (extra and meta["base_script_sha256"] != _fingerprint(GEN))
        or meta["xml_sha256"] != _fingerprint(xml)
        or meta["npz_sha256"] != _fingerprint(npz)
    ):
        raise ValueError(f"Check source, XML and probe hashes for {stem.name}")
    geom = meta["geometry"]
    width, gap, lower, upper, side = CASES[case]
    if (
        geom["mode"] != mode
        or geom["half_mm"] != half
        or geom["mesh"] != mesh
        or geom["layers"] != int(case[-1])
        or (geom["lower_mm"], geom["lower_er"]) != lower[0]
        or (geom["upper_mm"], geom["upper_and_side_er"]) != upper[0]
        or side != geom["upper_and_side_er"]
        or geom["width_mm"] != width
        or geom["thickness_mm"] != T
        or not np.isclose(geom["centre_pitch_mm"], gap + width)
        or geom["probe_offsets_mm"] != [3.0, 6.0]
    ):
        raise ValueError("Unmatched cross-section")
    _verify_xml(xml, meta)
    t = meta["actual_time_s"]
    dt = meta["time_step_s"]
    if (
        not (2.49e-9 if extra else 1e-9) <= t <= meta["time_limit_s"] + dt
        or not 0 < dt < 5e-12
        or abs(t - meta["iterations"] * dt) > 2 * dt
        or meta["reached_time_limit"] != (t >= meta["time_limit_s"] - 1.5 * dt)
    ):
        raise ValueError("Incomplete transient or wrong termination marker")
    with np.load(npz, allow_pickle=False) as archive:
        data = {name: archive[name] for name in archive.files}
    if set(data) != {"t_i", "t_u", "i_l", "i_r", *(f"u_{f}_{p}" for f in ("b", "t") for p in SITES)}:
        raise ValueError("Missing or unexpected uniform-line probes")
    for kind in ("u", "i"):
        clock = data["t_" + kind]
        ds = np.diff(clock)
        if (
            len(clock) < 200
            or clock.ndim != 1
            or not np.all(np.isfinite(clock))
            or abs(clock[0] / dt - (0.5 if kind == "i" else 0.0)) > 1e-6
            or np.max(abs(ds / dt - round(float(ds.mean() / dt)))) > 1e-5
            or np.min(ds) <= 0
            or t - clock[-1] > 3 * np.mean(ds)
            or clock[-1] > t + dt
            or np.max(ds) > 5e-12
        ):
            raise ValueError("Insufficient or nonmonotone time samples")
        for name, row in data.items():
            if name.startswith(kind + "_") and (
                row.shape != clock.shape or not np.isfinite(row).all() or not np.any(row)
            ):
                raise ValueError("Invalid probe " + name)
    return meta, data


def _transform(data, freq, tail):
    output = {}
    # U and I use different clocks. An actual time shift is retained in the phase.
    end = min(data["t_u"][-1], data["t_i"][-1])
    for field in ("u", "i"):
        t = data["t_" + field]
        dt = (t[-1] - t[0]) / (len(t) - 1)
        w = (
            1.0
            if tail == 1
            else 0.5 + 0.5 * np.cos(np.pi * np.clip((t / end - tail) / (1 - tail), 0, 1))
        )
        op = np.exp(-2j * np.pi * np.outer(freq, t)) * (dt * w)
        for name, row in data.items():
            if name.startswith(field + "_"):
                output[name] = op @ row
    return output


def extract_waves(data, freq, dx, *, spacing=6.0, tail=0.5, face=None):
    if not 0 <= tail <= 1:
        raise ValueError("Invalid start of taper")
    return from_phasors(_transform(data, freq, tail), freq, dx, spacing=spacing, face=face)


def from_phasors(ph, freq, dx, *, spacing=6.0, face=None):
    freq = np.asarray(freq, float)
    if (
        freq.ndim != 1
        or not len(freq)
        or not np.isfinite(freq).all()
        or np.min(freq) <= 0
        or not 0 < dx < spacing
        or face not in (None, "b", "t")
    ):
        raise ValueError("Invalid probe inputs")

    def voltage(tag):
        return ph["u_" + face + "_" + tag] if face else (ph["u_b_" + tag] + ph["u_t_" + tag]) * 0.5

    if spacing not in (3.0, 6.0):
        raise ValueError("Need a recorded voltage spacing")
    tag = int(spacing / 3)
    left, centre, right = voltage("l" * tag), voltage("c"), voltage("r" * tag)
    current = (ph["i_l"] + ph["i_r"]) / 2
    # V(x)=A exp(-j beta x)+B exp(+j beta x). This eliminates launch mismatch.
    # I at +-dx/2 is averaged, so the correction for the half step is cosine.
    if np.any(centre == 0) or np.any(current == 0):
        raise ArithmeticError("Vanishing voltage or current")
    phase = np.arccos(np.asarray((left + right) / (2 * centre), complex))
    if np.min(abs(np.sin(phase))) < 0.01:
        raise ArithmeticError("Unresolved propagation")
    z = (left - right) * np.cos(phase * dx / (2 * spacing)) / (2j * np.sin(phase) * current)
    delay = phase * LENGTH_MM / spacing / (2 * np.pi * freq) * 1e12
    out = np.column_stack([z, delay])
    if not np.all(np.isfinite(out)) or not np.all(out.real > 0) or np.any(phase.real > np.pi * 0.9):
        raise ArithmeticError("Unresolved propagation or current sign")
    return out


def _peak(values):
    return np.max(abs(values), axis=0).tolist()


def _case(folder, name, mode, mesh, target):
    meta, data = _read(folder, name, mode, mesh)
    dx = meta["geometry"]["dx_mm"]

    spectra = {}

    def estimate(*, tail, **kw):
        if tail not in spectra:
            spectra[tail] = _transform(data, FREQ, tail)
        return from_phasors(spectra[tail], FREQ, dx, **kw)

    # An early energy stop can leave too little time for a half-record taper.
    # Retain the full transient in that case; independently report the sensitivity.
    options = {"tail": 0.5 if meta["reached_time_limit"] else 1.0}
    primary = estimate(**options)

    def difference(**kw):
        return _peak(estimate(**{**options, **kw}).real / primary.real - 1)

    return {
        "case": meta["case"],
        "metadata_sha256": _fingerprint(folder / (meta["case"] + ".json")),
        "cells": meta["geometry"]["cells"],
        "actual_time_s": meta["actual_time_s"],
        "iterations": meta["iterations"],
        "reached_time_limit": meta["reached_time_limit"],
        "openems": meta["openems"],
        "csxcad": meta["csxcad"],
        "tail_start_fraction": options["tail"],
        "values": primary.real.tolist(),
        "imag": primary.imag.tolist(),
        "peak_difference": _peak(primary.real / target - 1),
        "imaginary_ratio": _peak(primary.imag / primary.real),
        "alternate_taper": difference(tail=0.65),
        "no_taper": difference(tail=1.0),
        "shorter_spacing": difference(spacing=3.0),
        "independent_ground_paths": _peak(
            (estimate(face="t", **options).real - estimate(face="b", **options).real) / primary.real
        ),
    }


def benchmark(folder=None):
    from pcbphys.si.analysis import si_code_hash

    folder = folder or BASE / "fdtd"
    records = {}
    for name in ("buried-4", "buried-6"):
        values = predicted(CASES[name])
        for mode, target in zip(MODES, values, strict=True):
            rows = {m: _case(folder, name, mode, m, target) for m in MESHES}

            def pair(x, y, rows=rows):
                return _peak(np.array(rows[x]["values"]) / np.array(rows[y]["values"]) - 1)

            records[f"{name}-{mode}"] = {
                "fast": target.tolist(),
                "runs": rows,
                "dense_vs_fine": pair("dense", "fine"),
                "wider_vs_middle": pair("wider", "middle"),
                "longer_vs_middle": pair("longer", "middle"),
            }

    def largest(field):
        return np.max([r[field] for r in records.values()], axis=0).tolist()

    def worst(mesh, field):
        return np.max([r["runs"][mesh][field] for r in records.values()], axis=0).tolist()

    summary = {
        "count": len(records) * len(MESHES),
        "time_limited": sum(
            row["reached_time_limit"] for rec in records.values() for row in rec["runs"].values()
        ),
        "difference_by_mesh": {m: worst(m, "peak_difference") for m in MESHES},
        **{key: largest(key) for key in ("dense_vs_fine", "longer_vs_middle", "wider_vs_middle")},
        **{
            "dense_" + key: worst("dense", key)
            for key in (
                "alternate_taper",
                "no_taper",
                "independent_ground_paths",
                "shorter_spacing",
                "imaginary_ratio",
            )
        },
    }
    return {
        "format": "pcbphys.multilayer.fullwave/1",
        "code_sha256": si_code_hash(),
        "script_sha256": _fingerprint(Path(__file__)),
        "geometry_script_sha256": _fingerprint(GEN),
        "section_script_sha256": _fingerprint(Path(__file__).with_name("multilayer_reference.py")),
        "length_mm": LENGTH_MM,
        "columns": ["z_ohm", "flight_ps"],
        "frequency_hz": FREQ.tolist(),
        "summary": summary,
        "extraction": "Mean of both ground paths at x=0,+-6 mm. H loops at +-dx/2. Cosine taper over last half for time-limited runs only. Principal branch.",
        "scope": "Uniform PEC strip between the two adjacent ideal planes. Comparison of numerical models, not a full board, via launch or measured hardware.",
        "records": records,
    }


if __name__ == "__main__":
    record = benchmark()
    (BASE / "fullwave.json").write_text(
        json.dumps(record, allow_nan=False, indent=2) + "\n", encoding="utf8", newline="\n"
    )
    print(json.dumps(record["summary"], indent=2))
