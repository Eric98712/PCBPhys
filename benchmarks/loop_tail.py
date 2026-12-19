"""Diagnose time-moment drift without replacing either original pulse estimate."""

from __future__ import annotations

import json
from xml.etree import ElementTree as ET

import numpy as np

from benchmarks import loop_fullwave as fw
from benchmarks import loop_pulse as pulse
from pcbphys.contract import decode
from pcbphys.loops.evaluate import loop_code_hash

OUT = fw.REF / "tail-fdtd"
GENERATOR = fw.ROOT / "benchmarks/external/long_tail_fdtd.py"
NAMES = ("base2_solid", "base2_slot")
CUT = 10e-9
CAP = 30e-9


def model(path, limit):
    """Only solver stop time and GUI colors may differ."""
    root = ET.parse(path).getroot()
    for tag in ("FillColor", "EdgeColor"):
        for color in root.iter(tag):
            color.attrib.clear()
    fw.need(float(root.find("FDTD").attrib.pop("MaxTime")) == limit, "tail time cap")
    return ET.tostring(root)


def load(name, folder=OUT):
    parent, short = pulse.load(name)
    path = folder / (name + ".json")
    xml = path.with_suffix(".xml")
    meta = decode(path.read_bytes())
    fw.need(
        meta["format"] == "pcbphys.loop.long-tail/1"
        and name in NAMES
        and meta["case"] == name
        and meta["time_limit_s"] == CAP
        and meta["script_sha256"] == fw.sha(GENERATOR)
        and meta["parent_script_sha256"] == parent["script_sha256"]
        and meta["parent_json_sha256"] == parent["json_sha256"]
        and meta["xml_sha256"] == fw.sha(xml),
        "tail record source",
    )
    fw.need(
        model(xml, CAP) == model(pulse.OUT / xml.name, CUT)
        and all(
            meta[k] == parent[k]
            for k in (
                "case",
                "time_step_s",
                "end_criteria",
                "cutoff_hz",
                "geometry",
                "openems",
                "csxcad",
            )
        ),
        "tail spatial or excitation mismatch",
    )
    dt = meta["time_step_s"]
    end = meta["actual_time_s"]
    fw.need(
        CUT < end <= CAP + dt
        and abs(end / dt - meta["iterations"]) < 1e-4
        and meta["iterations"] <= 200000
        and set(meta["probes"]) == set(short),
        "tail length or probe names",
    )
    difference = {}
    probes = {}
    for k, values in meta.pop("probes").items():
        t, x = np.array(values, dtype=float).T
        t0, x0, _ = short[k]
        step = (t[-1] - t[0]) / (len(t) - 1)
        length = len(t0)
        fw.need(
            length < len(t)
            and np.all(np.isfinite(x))
            and step > 0
            and np.max(abs(np.diff(t) / step - 1)) < 1e-6
            and np.max(abs(t[:length] - t0)) < 1e-5 * dt
            and abs(t[-1] - end) < 1.01 * step,
            "tail clocks",
        )
        difference[k] = float(np.max(abs(x[:length] - x0)) / np.max(abs(x0)))
        probes[k] = (t, x, float(step))
    meta.update(
        json_sha256=fw.sha(path),
        stop="time_cap" if abs(end - CAP) <= 1.01 * dt else "before_cap",
        prefix_max_change_relative_to_peak=difference,
        probe_samples={k: len(v[0]) for k, v in probes.items()},
    )
    return meta, probes


def contributions(probes, end, cut):
    """Split L at cut, fixing I0 and its centroid from the complete retained record."""
    it, i, di = probes["port_it_1"]
    ut, u, du = probes["port_ut_1"]
    current = it <= end
    i0 = di * i[current].sum()
    fw.need(0 < cut < end and abs(i0) > 1e-6 * di * abs(i[current]).sum(), "tail charge or cut")
    tc = di * (it[current] * 1e9 @ i[current]) / i0
    use = ut <= end
    weights = 2 * du * (tc - ut * 1e9) * u / i0
    total = float(weights[use].sum())
    before = float(weights[use & (ut <= cut)].sum())
    after = float(weights[use & (ut > cut)].sum())
    expected = pulse.moment(probes, end)["series_nh"]
    fw.need(np.isclose(total, expected, rtol=1e-10, atol=1e-11), "tail moment split")
    return {
        "current_centroid_ns": float(tc),
        "full_nh": total,
        "early_voltage_nh": before,
        "late_voltage_nh": after,
        "late_peak_relative_to_peak": float(np.max(abs(u[use & (ut > cut)])) / np.max(abs(u[use]))),
    }


def estimate(solid, slot, end):
    moments = [pulse.moment(p, end) for p in (solid, slot)]
    freq = [pulse.frequencies(p, fw.BAND, end) for p in (solid, slot)]
    return {
        "end_ns": float(end * 1e9),
        "moment_nh": moments[1]["series_nh"] - moments[0]["series_nh"],
        "frequency_nh": float(freq[1] - freq[0]),
        "residual_dc_difference_ohm": moments[1]["residual_dc_ohm"] - moments[0]["residual_dc_ohm"],
    }


def evaluate(folder=OUT):
    rows = {n: load(n, folder) for n in NAMES}
    meta = {n: r[0] for n, r in rows.items()}
    probes = [r[1] for r in rows.values()]
    stop = min(i["actual_time_s"] for i in meta.values())
    # Respect the shorter record, including if a future platform stops before cap.
    ends = [k * 1e-9 for k in range(4, 31) if k * 1e-9 < stop - 1e-12]
    history = [estimate(*probes, t) for t in ends + [stop]]
    start = estimate(*probes, CUT)
    end = history[-1]
    prior = [pulse.probe_case(n)["estimates_nh"] for n in NAMES]
    original = prior[1]["full_moment"] - prior[0]["full_moment"]
    components = {n: contributions(p, stop, CUT) for n, p in zip(NAMES, probes, strict=True)}
    late = components[NAMES[1]]["late_voltage_nh"] - components[NAMES[0]]["late_voltage_nh"]
    drift = end["moment_nh"] - start["moment_nh"]
    return {
        "format": "pcbphys.loop.tail-check/1",
        "hardware_validation": "not_established",
        "scope": "exploratory_window_extension_after_uniform_moment_check_failed",
        "code_sha256": loop_code_hash(),
        "processor_sha256": fw.sha(__file__),
        "pulse_processor_sha256": fw.sha(pulse.__file__),
        "fullwave_processor_sha256": fw.sha(fw.__file__),
        "fixtures": meta,
        "trace": history,
        "common_end_ns": end["end_ns"],
        "short_pulse_nh": fw.slot_case("base2")["excess_nh"],
        "parent_moment_nh": original,
        "prefix_moment_nh": start["moment_nh"],
        "prefix_minus_parent_nh": start["moment_nh"] - original,
        "extended_moment_nh": end["moment_nh"],
        "moment_drift_nh": drift,
        "frequency_drift_nh": end["frequency_nh"] - start["frequency_nh"],
        "components": components,
        "late_voltage_delta_nh": late,
        "change_from_current_normalization_nh": drift - late,
        "limits": [
            "Repeated numerical run on the same two-cell grid and with the same boundary conditions.",
            "Cut and stop share the same clocks within the longer record. Initial samples compared separately.",
            "The tail split is an algebraic diagnostic. It does not identify its physical or numerical origin.",
            "Do not replace a failed cross-pulse check with the most favorable stop time.",
        ],
    }


if __name__ == "__main__":
    result = evaluate()
    (fw.REF / "tail.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps({k: v for k, v in result.items() if isinstance(v, float)}))
