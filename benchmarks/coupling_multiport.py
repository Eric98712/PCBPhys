"""Complete four-drive openEMS extraction, including measured nonideal incident waves.

S @ A = B is solved directly, with a separate time-window test. All four
launches are necessary. Neither symmetry nor reciprocity nor passivity is
imposed on the data. The finite vertical ports are not de-embedded.
"""

from __future__ import annotations

from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from tools.multilayer_replay import ROOT, read, sha, signed

from benchmarks import coupling_wave as wave
from pcbphys.coupling import code_hash
from pcbphys.coupling.export import accepted_arrays

EXTRA = ROOT / "benchmarks/external/coupling_extra.py"
F = np.arange(20, 161) * 12.5e6
REVERSE = [2, 3, 0, 1]
NAMES = ("near1", "near2", "far1", "far2")
DRIVES = (1, 2, 3, 4)
HEADER = "! PCBPhys openEMS four-drive comparison, finite vertical ports, no hardware"


def network_bytes(report, key):
    """Export the finest numerical model without altering any complex entry."""
    row = report["cases"][key][-1]
    data = np.asarray(row["s_ri"])
    _check(
        row["mesh"] == "fine"
        and [r["drive"] for r in row["drives"]] == list(DRIVES)
        and data.shape == (len(F), 4, 4, 2)
        and np.isfinite(data).all()
        and report["frequency_hz"] == F.tolist()
        and report["port_order"] == list(NAMES)
        and report["reference_ohm"] == 50,
        "Invalid fine-mesh network",
    )
    lines = [
        HEADER,
        "! No de-embedding, window 3.75 ns. No enforced reciprocity or passivity.",
        "! Ports: " + ", ".join(NAMES),
        "! result_sha256 " + report["result_sha256"],
        "# Hz S RI R 50",
    ]
    for hz, matrix in zip(F, data, strict=True):
        for i, values in enumerate(matrix):
            prefix = f"{hz:.17g} " if i == 0 else "  "
            lines.append(prefix + " ".join(f"{v:.17g}" for v in values.ravel()))
    return ("\n".join(lines) + "\n").encode("ascii")


def verify_files(report, folder=wave.REF):
    import skrf

    for key in wave.CASES:
        path = folder / (key + "-fdtd.s4p")
        _check(path.read_bytes() == network_bytes(report, key), "Wrong numerical Touchstone export")
        n = skrf.Network(str(path))
        np.testing.assert_array_equal(n.f, F)
        np.testing.assert_allclose(n.z0, 50, rtol=0, atol=1e-12)
        data = np.asarray(report["cases"][key][-1]["s_ri"])
        np.testing.assert_allclose(n.s, data[..., 0] + 1j * data[..., 1], rtol=0, atol=2e-15)


def _check(condition, message):
    if not condition:
        raise ValueError(message)


def _model(xml, record, axes):
    """Check sources, probes and symmetry, then canonicalize all shared physics."""
    p = xml.find(".//Properties")
    drive = record.get("driven_port", 1)
    h = record["geometry"]["height_mm"]
    ports = np.array(record["geometry"]["ports_mm"])
    np.testing.assert_array_equal(axes[0], -axes[0][::-1])
    np.testing.assert_array_equal(ports, ports[REVERSE] * [-1, 1])
    traces = record["geometry"]["traces_mm"]
    _check(all([-b, -a, y, w] in traces for a, b, y, w in traces), "Asymmetric trace")
    np.testing.assert_allclose(
        wave._coords(p.find("Material//Box")),
        [[axes[0][0], axes[1][0], 0], [axes[0][-1], axes[1][-1], h]],
        rtol=0,
        atol=1e-10,
    )
    fdtd = xml.find("FDTD")
    _check(
        float(fdtd.get("MaxTime")) == record["time_limit_s"] == 3.75e-9
        and float(fdtd.get("endCriteria")) == record["end_criteria"] == 1e-10
        and fdtd.get("OverSampling") == "32"
        and fdtd.find("Excitation").attrib == {"Type": "0", "f0": "0", "fc": "8e+09"},
        "Excitation spectrum or stop settings",
    )
    _check(len(p.findall("ProbeBox")) == 8, "Probe count")
    for n, (x, y) in enumerate(ports, 1):
        resistor = p.find(f"LumpedElement[@Name='port_resist_{n}']")
        _check(resistor.get("Direction") == "2" and resistor.get("Caps") == "1", "Port orientation")
        for symbol, kind, weight, normal, points in (
            ("ut", "0", "-1", "-1", [[x, y, 0], [x, y, h]]),
            ("it", "1", "1", "2", [[x, y - 0.2, h / 2], [x, y + 0.2, h / 2]]),
        ):
            probe = p.find(f"ProbeBox[@Name='port_{symbol}_{n}']")
            _check(
                probe is not None
                and probe.get("Type") == kind
                and probe.get("Weight") == weight
                and probe.get("NormDir") == normal,
                "Probe direction",
            )
            np.testing.assert_allclose(wave._coords(probe.find(".//Box")), points, rtol=0, atol=1e-10)
    (source,) = p.findall("Excitation")
    _check(
        source.get("Name") == f"port_excite_{drive}"
        and source.get("Enabled") == "1"
        and source.get("Type") == "0"
        and float(source.get("Delay")) == 0
        and source.find(".//Box").get("Priority") == "5",
        "Active source mismatch",
    )
    np.testing.assert_array_equal(np.fromstring(source.get("Excite"), sep=","), [0, 0, -1])
    x, y = ports[drive - 1]
    np.testing.assert_allclose(
        wave._coords(source.find(".//Box")), [[x, y - 0.2, 0], [x, y + 0.2, h]], rtol=0, atol=1e-10
    )
    # Only the excitation location, colour attributes and sequential IDs can
    # legitimately change between launches. Keep the remaining source properties.
    p.remove(source)
    source.attrib.pop("Name")
    source.remove(source.find("Primitives"))
    p.append(source)
    for prop in p:
        prop.attrib.pop("ID", None)
        for tag in ("FillColor", "EdgeColor"):
            for color in prop.findall(tag):
                prop.remove(color)
    return ET.canonicalize(ET.tostring(xml.getroot(), encoding="unicode"), strip_text=True)


def _launch(folder, key, mesh, drive, report):
    path = folder / f"{key}-{mesh}{'' if drive == 1 else f'-p{drive}'}"
    record = read(path.with_suffix(".json"))
    expected = "pcbphys.coupling.fdtd/1" if drive == 1 else "pcbphys.coupling.extra-drive/1"
    _check(
        record["format"] == expected
        and record["case"] == key
        and record["geometry"]["mesh"] == mesh
        and (
            ("driven_port" not in record and "geometry_script_sha256" not in record)
            if drive == 1
            else (
                type(record.get("driven_port")) is int
                and record["driven_port"] == drive
                and record["geometry_script_sha256"] == sha(wave.SOURCE)
            )
        )
        and record["script_sha256"] == sha(wave.SOURCE if drive == 1 else EXTRA)
        and record["xml_sha256"] == sha(path.with_suffix(".xml"))
        and record["npz_sha256"] == sha(path.with_suffix(".npz")),
        "Full-wave drive record mismatch",
    )
    xml = ET.parse(path.with_suffix(".xml"))
    axes = wave._match_geometry(report, record, xml, drive)
    manifest = _model(xml, record, axes)
    common = {
        k: record[k]
        for k in (
            "geometry",
            "openems",
            "csxcad",
            "time_step_s",
            "iterations",
            "actual_time_s",
            "time_limit_s",
            "reached_time_limit",
            "end_criteria",
        )
    }
    with np.load(path.with_suffix(".npz"), allow_pickle=False) as handle:
        raw = {k: handle[k] for k in handle}
    a, b, aa, bb, checks = wave.extract(raw, record, F, drive=drive, include_cut=True)
    dt = record["time_step_s"]
    times = raw["port_ut_1"][:, 0]
    stride = round((times[-1] - times[0]) / ((len(times) - 1) * dt))
    _check(stride >= 1, "Invalid clock stride")
    for k, v in raw.items():
        expected_clock = (np.arange(len(times)) * stride + (0.5 if "_it_" in k else 0)) * dt
        np.testing.assert_allclose(v[:, 0], expected_clock, rtol=0, atol=dt * 1e-5)
        _check(np.any(v[:, 1]), "Empty probe response")
    _check(checks["passive_incident_abs"] < 0.05, "Unexpected active port in trace")
    info = {
        "drive": drive,
        "record_sha256": sha(path.with_suffix(".json")),
        "clock_stride": stride,
        "samples": len(times),
        "checks": checks,
    }
    return (a, b, aa, bb), info, (manifest, common, stride, len(times)), axes


def recover(a, b):
    """Incident and outgoing arrays indexed [frequency, observed port, drive]."""
    a, b = np.asarray(a), np.asarray(b)
    _check(
        a.ndim == 3
        and a.shape == b.shape
        and a.shape[1:] == (4, 4)
        and len(a) > 0
        and np.isfinite(a).all()
        and np.isfinite(b).all(),
        "Invalid four-drive data",
    )
    _check(np.max(abs(np.diagonal(a, axis1=1, axis2=2) - 1)) < 1e-10, "Unnormalized or swapped drive")
    cond = float(np.linalg.cond(a).max())
    _check(cond < 10, "Poorly conditioned incident waves")
    s = np.linalg.solve(a.transpose(0, 2, 1), b.transpose(0, 2, 1)).transpose(0, 2, 1)
    residual = float(abs(s @ a - b).max())
    _check(np.isfinite(s).all() and residual < 1e-10, "Wave reconstruction failure")
    return s, {"max_condition": cond, "max_reconstruction_abs": residual}


def _channel(model, s, b, i):
    ref = s[:, i, 0]
    fast = model[:, i, 0]
    peak = float(np.max(abs(ref)))
    prediction = float(np.max(abs(fast)))
    return {
        "peak_abs": peak,
        "peak_hz": float(F[abs(ref).argmax()]),
        "model_peak_abs": prediction,
        "model_peak_hz": float(F[abs(fast).argmax()]),
        "model_minus_peak_abs": prediction - peak,
        "peak_relative_difference": (prediction - peak) / peak if peak > 1e-10 else None,
        "max_complex_difference_abs": float(abs(fast - ref).max()),
        "max_magnitude_difference_abs": float(abs(abs(fast) - abs(ref)).max()),
        "max_incidence_correction_abs": float(abs(ref - b[:, i, 0]).max()),
    }


def _one(folder, key, mesh, report):
    raw, info = [], []
    common = None
    for drive in DRIVES:
        data, meta, check, axes = _launch(folder, key, mesh, drive, report)
        if common is not None:
            _check(common == check, "Different models, clocks or settings across drives")
        common = check
        raw.append(data)
        info.append(meta)
    a, b, aa, bb = (np.stack(values, axis=-1) for values in zip(*raw, strict=True))
    s, diagnostics = recover(a, b)
    cut, other = recover(aa, bb)
    frequencies, samples = accepted_arrays(report)
    idx = np.searchsorted(frequencies, F)
    np.testing.assert_array_equal(frequencies[idx], F)
    model = samples[idx]
    power = np.linalg.svd(s, compute_uv=False)
    diagnostics.update(
        cut_condition=other["max_condition"],
        max_cut_change_abs=float(abs(s - cut).max()),
        reciprocity_abs=float(abs(s - s.transpose(0, 2, 1)).max()),
        x_mirror_abs=float(abs(s - s[:, REVERSE, :][:, :, REVERSE]).max()),
        sigma_min=float(power.min()),
        sigma_max=float(power.max()),
        max_correction_abs=float(abs(s - b).max()),
        max_complex_difference_abs=float(abs(model - s).max()),
        max_magnitude_difference_abs=float(abs(abs(model) - abs(s)).max()),
    )
    row = {
        "mesh": mesh,
        "drives": info,
        "grid_points": list(map(len, axes)),
        "openems": common[1]["openems"],
        "checks": diagnostics,
        "s_ri": wave._ri(s),
        "s_cut_ri": wave._ri(cut),
        "ports": {p: _channel(model, s, b, i) for i, p in enumerate(wave.PORTS)},
    }
    return row, s, model, cut, axes


def _rank(s1, s2, prev, cut, models):
    results = {}
    for i in (1, 3):

        def difference(a, b, i=i):
            return abs(a[:, i, 0]) - abs(b[:, i, 0])

        delta = difference(s1, s2)
        predicted = difference(*models)
        dt = abs(delta - difference(*cut))
        summary = {
            "min_narrow_minus_wide_abs": float(delta.min()),
            "min_at_hz": float(F[delta.argmin()]),
            "min_model_difference_abs": float(predicted.min()),
            "same_direction_points": int((predicted * delta > 0).sum()),
            "max_delta_error_abs": float(abs(delta - predicted).max()),
            "max_time_cut_delta_change_abs": float(dt.max()),
        }
        if prev:
            changes = abs(delta - difference(*prev))
            # A perturbation check, never an error bound.
            summary.update(
                max_grid_delta_change_abs=float(changes.max()),
                min_delta_minus_observed_changes=float((delta - changes - dt).min()),
            )
        results[wave.PORTS[i]] = summary
    return results


def benchmark(reports, folder=wave.REF / "fdtd"):
    cases = {k: [] for k in wave.CASES}
    ranking = {}
    prev = None
    for mesh in wave.MESHES:
        values, models, cut = [], [], []
        grid = None
        for j, key in enumerate(wave.CASES):
            row, s, model, short, axes = _one(folder, key, mesh, reports[key])
            if grid is not None:
                for x, y in zip(axes, grid, strict=True):
                    np.testing.assert_array_equal(x, y)
            grid = axes
            if prev:
                row["max_grid_change_abs"] = float(abs(s - prev[j]).max())
                for i, p in enumerate(wave.PORTS):
                    row["ports"][p]["max_grid_change_abs"] = float(
                        abs(s[:, i, 0] - prev[j][:, i, 0]).max()
                    )
            cases[key].append(row)
            values.append(s)
            models.append(model)
            cut.append(short)
        ranking[mesh] = _rank(*values, prev, cut, models)
        prev = values
    finest = [rows[-1] for rows in cases.values()]
    all_rows = [r for rows in cases.values() for r in rows]
    summary = {
        "independent_drives": sum(len(r["drives"]) for r in all_rows),
        "points": len(F),
        "all_meshes": {
            d: max(r["checks"][d] for r in all_rows)
            for d in (
                "max_condition",
                "max_reconstruction_abs",
                "max_cut_change_abs",
                "reciprocity_abs",
                "x_mirror_abs",
                "sigma_max",
            )
        },
        "fine_max_complex_difference_abs": max(
            r["checks"]["max_complex_difference_abs"] for r in finest
        ),
        "last_grid_change_abs": max(r["max_grid_change_abs"] for r in finest),
        "fine": {
            p: {
                k: max(abs(r["ports"][p][k]) for r in finest)
                for k in (
                    "max_magnitude_difference_abs",
                    "max_complex_difference_abs",
                    "max_incidence_correction_abs",
                    "max_grid_change_abs",
                    "peak_relative_difference",
                )
            }
            for p in wave.PORTS
        },
        "wide_lower_at_all_samples": all(
            v["min_narrow_minus_wide_abs"] > 0 and v["min_model_difference_abs"] > 0
            for rows in ranking.values()
            for v in rows.values()
        ),
    }
    return signed(
        {
            "format": "pcbphys.coupling.multiport/1",
            "hardware_validation": "not_established",
            "reader_sha256": sha(Path(__file__)),
            "probe_reader_sha256": sha(Path(wave.__file__)),
            "code_sha256": code_hash(),
            "port_order": list(NAMES),
            "reference_ohm": 50.0,
            "model_reports": {k: reports[k]["result_sha256"] for k in wave.CASES},
            "frequency_hz": F.tolist(),
            "cases": cases,
            "ranking": ranking,
            "summary": summary,
            "scope": "B = S A from four actual openEMS drives per geometry and mesh. S[frequency, observation, excitation, real/imag]. s_cut_ri uses only the first 80% of the time window. No enforced symmetry, passivity or reciprocity. Finite vertical launches retained. One time-limited pulse per drive. Sampled frequencies are correlated, not independent experiments. No hardware or continuum error bound.",
        }
    )
