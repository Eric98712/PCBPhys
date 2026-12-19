"""Check finite, staggered ports against independent openEMS time traces.

Only port 1 is driven. Report the measured outgoing waves per incident wave
on that port and the other incident waves separately. Do not interpret this
experiment as a de-embedded full S-matrix or a physical measurement.
"""

from __future__ import annotations

from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from tools.multilayer_replay import ROOT, read, sha, signed

from pcbphys.coupling import code_hash
from pcbphys.coupling.export import accepted_arrays

REF = ROOT / "artifacts/coupling/reference"
SOURCE = ROOT / "benchmarks/external/coupling_fdtd.py"
MESHES = ("coarse", "medium", "fine")
CASES = ("partial-4", "partial-4-wide")
PORTS = ("reflection", "next", "through", "fext")
F = np.arange(1, 9) * 250e6


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _coords(box):
    return np.array([[float(box.find(p).attrib[a]) for a in "XYZ"] for p in ("P1", "P2")])


def _match_geometry(report, record, xml, drive=1):
    geom = record["geometry"]
    stack = report["resolved_stackup"]
    for key in ("height_mm", "thickness_mm", "er"):
        _require(geom[key] == stack[key], "Different dielectric or trace cross-section")
    _require(
        stack["kind"] == "microstrip"
        and report["reference_ohm"] == geom["reference_ohm"] == 50
        and report["port_order"] == ["near1", "near2", "far1", "far2"],
        "Different geometry or port convention",
    )
    h, t = geom["height_mm"], geom["thickness_mm"]
    grid = xml.find(".//RectilinearGrid")
    _require(float(grid.attrib["DeltaUnit"]) == 0.001, "Geometry unit mismatch")
    axes = [np.fromstring(grid.find(a + "Lines").text, sep=",") for a in "XYZ"]
    _require(
        [len(v) for v in axes] == geom["grid_points"] and all(np.all(np.diff(v) > 0) for v in axes),
        "Grid mismatch",
    )
    bc = xml.find("./FDTD/BoundaryCond")
    _require(
        bc.attrib
        == {
            k: "PEC" if k == "zmin" else "PML_8"
            for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
        },
        "Unexpected field boundary",
    )
    properties = xml.find(".//Properties")
    mat = properties.find("Material")
    _require(
        float(mat.find("Property").get("Epsilon").split(",")[0]) == stack["er"], "Substrate er mismatch"
    )
    np.testing.assert_allclose(_coords(mat.find(".//Box"))[:, 2], [0, h], atol=1e-12, rtol=0)
    boxes = properties.findall("Metal/Primitives/Box")
    for box, (x0, x1, y, w) in zip(boxes, geom["traces_mm"], strict=True):
        np.testing.assert_allclose(
            _coords(box), [[x0, y - w / 2, h], [x1, y + w / 2, h + t]], atol=1e-10, rtol=0
        )
    _require(
        len(boxes) == 4 and len(properties.findall("LumpedElement")) == 4, "Incorrect port/trace count"
    )
    for i, (x, y) in enumerate(geom["ports_mm"], 1):
        resistor = properties.find(f"LumpedElement[@Name='port_resist_{i}']")
        _require(float(resistor.attrib["R"]) == 50, "Lumped termination mismatch")
        np.testing.assert_allclose(
            _coords(resistor.find(".//Box")), [[x, y - 0.2, 0], [x, y + 0.2, h]], atol=1e-10, rtol=0
        )
    (excitation,) = properties.findall("Excitation")
    _require(excitation.get("Name") == f"port_excite_{drive}", "Drive port mismatch")
    np.testing.assert_allclose(
        _coords(excitation.find(".//Box")),
        _coords(properties.find(f"LumpedElement[@Name='port_resist_{drive}']//Box")),
        rtol=0,
        atol=1e-10,
    )
    # Coalesce only contiguous equal-width pieces. Preserve both stepped leads.
    tracks = [[], []]
    for segment in report["sections"]:
        dims = segment["geometry"]["widths_mm"]
        for p in segment["sources"]:
            line = p["line"] - 1
            xa, ya = p["start_mm"]
            xb, yb = p["end_mm"]
            _require(ya == yb and xb > xa, "Parallel line orientation mismatch")
            w = dims[line]
            segs = tracks[line]
            if segs and segs[-1][1:] == [xa, ya, w]:
                segs[-1][1] = xb
            else:
                segs.append([xa, xb, ya, w])
    traces = np.asarray(tracks[0] + tracks[1])
    origin = [(tracks[0][0][0] + tracks[0][-1][1]) / 2, tracks[0][0][2]]
    traces[:, :2] -= origin[0]
    traces[:, 2] -= origin[1]
    ports = np.asarray([[r[i][0 if i == 0 else 1], r[i][2]] for i in (0, -1) for r in tracks])
    np.testing.assert_allclose(traces, geom["traces_mm"], rtol=0, atol=1e-8)
    np.testing.assert_allclose(ports - origin, geom["ports_mm"], rtol=0, atol=1e-8)
    return axes


def extract(raw, record, frequencies=F, *, drive=1, include_cut=False):
    """Rectangular DFT on each probe's own sampling clock. Also discard the last 20%."""
    _require(type(drive) is int and 1 <= drive <= 4, "Invalid driven port")
    names = {f"port_{v}_{i}" for i in range(1, 5) for v in ("ut", "it")}
    _require(set(raw) == names, "Missing or extra time traces")
    response = {}
    dt = record["time_step_s"]
    stop = record["actual_time_s"]
    _require(
        0 < dt < 1e-12 and stop > 3.65e-9 and abs(record["iterations"] * dt - stop) < 2 * dt,
        "Short FDTD record",
    )
    _require(record["reached_time_limit"] and record["time_limit_s"] == 3.75e-9, "Time limit mismatch")
    reference = record["geometry"]["reference_ohm"]
    high = tail = 0.0
    for key in sorted(names):
        array = raw[key]
        _require(
            array.ndim == 2 and array.shape[1] == 2 and len(array) >= 1000 and np.isfinite(array).all(),
            "Invalid probe array",
        )
        times, amp = array.T
        is_i = "_it_" in key
        if is_i:
            amp = amp * reference
        start = dt * 0.5 if is_i else 0.0
        step = (times[-1] - times[0]) / (len(times) - 1)
        _require(
            abs(times[0] - start) < dt * 1e-5
            and step > 0
            and np.max(abs(np.diff(times) - step)) < 1e-5 * step
            and abs(times[-1] - stop) < step * 1.1,
            "Invalid staggered sample clock",
        )
        high = max(high, float(np.max(abs(amp))))
        tail = max(tail, float(np.max(abs(amp[times >= 0.9 * stop]))))
        phase = np.exp(-2j * np.pi * frequencies[:, None] * times) * step
        response[key] = phase @ np.column_stack((amp, amp * (times < 0.8 * stop)))
    u, i = (np.stack([response[f"port_{v}_{k}"] for k in range(1, 5)], axis=1) for v in ("ut", "it"))
    incident = u + i
    divisor = incident[:, drive - 1 : drive]
    _require(np.min(abs(divisor)) > 1e-15, "Weak incident wave")
    a = incident / divisor
    b = (u - i) / divisor
    nominal = b[:, :, 0]
    quantities = {
        "tail_peak_fraction": tail / high,
        "time_cut_change_abs": float(abs(nominal - b[:, :, 1]).max()),
        "passive_incident_abs": float(abs(a[:, np.arange(4) != drive - 1, 0]).max()),
        "power_ratio_min": float(np.min((abs(nominal) ** 2).sum(axis=1))),
        "power_ratio_max": float(np.max((abs(nominal) ** 2).sum(axis=1))),
    }
    if include_cut:
        return a[:, :, 0], nominal, a[:, :, 1], b[:, :, 1], quantities
    return a[:, :, 0], nominal, quantities


def _ri(z):
    return np.stack((z.real, z.imag), axis=-1).tolist()


def _compare(a, b, model, diagnostics):
    conditioned = (model @ a[..., None])[..., 0]
    records = {}
    for i, port in enumerate(PORTS):
        pred = model[:, i, 0]
        sim = b[:, i]
        records[port] = {
            "outgoing_ri": _ri(sim),
            "incident_ri": _ri(a[:, i]),
            "model_ri": _ri(pred),
            "max_complex_difference_abs": float(abs(pred - sim).max()),
            "max_magnitude_difference_abs": float(abs(abs(pred) - abs(sim)).max()),
            "same_incidence_difference_abs": float(abs(conditioned[:, i] - sim).max()),
            "peak_abs": float(abs(sim).max()),
            "model_peak_abs": float(abs(pred).max()),
        }
    return {"checks": diagnostics, "ports": records}


def _one(folder, key, level, report):
    path = folder / (key + "-" + level)
    record = read(path.with_suffix(".json"))
    _require(
        record["case"] == key
        and record["format"] == "pcbphys.coupling.fdtd/1"
        and record["geometry"]["mesh"] == level
        and record["script_sha256"] == sha(SOURCE)
        and record["npz_sha256"] == sha(path.with_suffix(".npz"))
        and record["xml_sha256"] == sha(path.with_suffix(".xml")),
        "Full-wave record provenance mismatch",
    )
    axes = _match_geometry(report, record, ET.parse(path.with_suffix(".xml")))
    f, s = accepted_arrays(report)
    idx = np.searchsorted(f, F)
    np.testing.assert_array_equal(f[idx], F)
    with np.load(path.with_suffix(".npz"), allow_pickle=False) as raw:
        a, b, diag = extract(raw, record)
    row = _compare(a, b, s[idx], diag)
    row.update(
        record_sha256=sha(path.with_suffix(".json")),
        iterations=record["iterations"],
        grid_points=record["geometry"]["grid_points"],
        time_step_s=record["time_step_s"],
        actual_time_s=record["actual_time_s"],
        openems=record["openems"],
    )
    return row, b, axes


def benchmark(reports, folder=REF / "fdtd"):
    cases = {}
    grids = {}
    values = {}
    for k in CASES:
        entries = []
        last = None
        for level in MESHES:
            row, b, axes = _one(folder, k, level, reports[k])
            if level in grids:
                for x, y in zip(axes, grids[level], strict=True):
                    np.testing.assert_array_equal(x, y)
            grids[level] = axes
            values[k, level] = b
            row["mesh"] = level
            row["previous_change_abs"] = (
                None
                if last is None
                else {key: float(abs(b[:, i] - last[:, i]).max()) for i, key in enumerate(PORTS)}
            )
            entries.append(row)
            last = b
        cases[k] = entries
    ranking = {}
    for i in (1, 3):
        ranking[PORTS[i]] = {
            level: float(np.min(abs(values[CASES[0], level][:, i]) - abs(values[CASES[1], level][:, i])))
            for level in MESHES
        }
    finest = [v[-1] for v in cases.values()]
    summary = {
        "max_complex_difference_abs": {
            p: max(v["ports"][p]["max_complex_difference_abs"] for v in finest) for p in PORTS
        },
        "max_magnitude_difference_abs": {
            p: max(v["ports"][p]["max_magnitude_difference_abs"] for v in finest) for p in PORTS
        },
        "last_grid_change_abs": {p: max(v["previous_change_abs"][p] for v in finest) for p in PORTS},
        "fine_passive_incident_abs": max(v["checks"]["passive_incident_abs"] for v in finest),
        "wide_lower_at_all_samples": all(x > 0 for v in ranking.values() for x in v.values()),
    }
    return signed(
        {
            "format": "pcbphys.coupling.wave-check/1",
            "hardware_validation": "not_established",
            "reader_sha256": sha(Path(__file__)),
            "code_sha256": code_hash(),
            "frequency_hz": F.tolist(),
            "scope": "One driven column, finite lines and lumped vertical launches over PEC. Sampled responses, no de-embedding. Time-limited independent 3D calculation with residual passive-port incident waves. No hardware or continuum-convergence claim.",
            "cases": cases,
            "narrow_minus_wide_min_abs": ranking,
            "summary": summary,
        }
    )
