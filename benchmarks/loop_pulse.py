"""Cross-check the two-cell full-wave estimates with a slower Gaussian pulse.

The projection at s=0 uses signed time moments on the original U and I clocks.
There is no line fit, taper, frequency transform or use of PCBPhys target values
in this estimator. Frequency fits are reported separately as diagnostics.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np

from benchmarks import loop_fullwave as fw
from pcbphys.contract import decode
from pcbphys.loops.evaluate import loop_code_hash

OUT = fw.REF / "slow-fdtd"
GENERATOR = fw.ROOT / "benchmarks/external/slow_pulse_fdtd.py"
CASES = {k + "2": "via" for k in ("near", "far", "double", "skew")}
CASES.update(
    {
        prefix + "_" + side: kind
        for prefix, kind in (("base2", "uniform"), ("thick2", "stepped"))
        for side in ("solid", "slot")
    }
)
PAIRS = {
    "far-near": ("far2", "near2"),
    "near-double": ("near2", "double2"),
    "near-skew": ("near2", "skew2"),
    "skew-double": ("skew2", "double2"),
    "uniform": ("base2_slot", "base2_solid"),
    "stepped": ("thick2_slot", "thick2_solid"),
}
# This is an extraction repeatability check, not an absolute uncertainty.
DIAGNOSTIC_TOL_NH = 0.005
CROSS_PULSE_TOL_NH = 0.01


def _spatial(xml):
    """Ignore display metadata generated randomly by CSXCAD."""
    root = ET.parse(xml).getroot()
    for tag in ("FillColor", "EdgeColor"):
        for color in root.iter(tag):
            color.attrib.clear()
    return tuple(ET.tostring(root.find(p)) for p in ("ContinuousStructure", "FDTD/BoundaryCond"))


def load(name, folder=OUT):
    kind = CASES[name]
    subdir = {"via": "via-fdtd", "uniform": "fdtd", "stepped": "coupon-fdtd"}[kind]
    original = fw.REF / subdir
    ref, _, _ = fw.read_case(original, name, via=kind == "via", coupon=kind == "stepped")
    xml = folder / (name + ".xml")
    file = folder / (name + ".json")
    rec = decode(file.read_bytes())
    fw.need(
        rec["format"] == "pcbphys.loop.slow-pulse/1"
        and rec["case"] == name
        and rec["geometry"] == ref["geometry"]
        and rec["openems"] == ref["openems"]
        and rec["csxcad"] == ref["csxcad"]
        and rec["time_step_s"] == ref["time_step_s"],
        "slow-pulse identity or mesh",
    )
    fw.need(
        rec["script_sha256"] == fw.sha(GENERATOR)
        and rec["geometry_script_sha256"] == ref["script_sha256"]
        and rec["original_xml_sha256"] == ref["xml_sha256"]
        and rec["xml_sha256"] == fw.sha(xml),
        "slow-pulse provenance",
    )
    fw.need(_spatial(xml) == _spatial(original / xml.name), "slow-pulse spatial model")
    config = ET.parse(xml).getroot().find("FDTD")
    excitation = config.find("Excitation")
    fw.need(
        float(excitation.attrib["fc"]) == rec["cutoff_hz"] == 900e6
        and int(excitation.attrib["Type"]) == 0
        and float(excitation.attrib["f0"]) == 0
        and int(config.attrib["NumberOfTimesteps"]) == 200000
        and int(config.attrib["OverSampling"]) == 200
        and float(config.attrib["MaxTime"]) == rec["time_limit_s"] == 1e-8
        and float(config.attrib["endCriteria"]) == rec["end_criteria"] == 1e-9,
        "slow-pulse time settings",
    )
    dt = rec["time_step_s"]
    end = rec["actual_time_s"]
    fw.need(
        3.18e-9 <= end <= rec["time_limit_s"] + dt and abs(end / dt - rec["iterations"]) < 1e-4,
        "slow-pulse length",
    )
    fw.need(set(rec["probes"]) == set(ref["probe_samples"]), "slow-pulse probe set")
    probes = {}
    tails = {}
    for key, series in rec["probes"].items():
        t, v = np.array(series, dtype=float).T
        step = (t[-1] - t[0]) / (len(t) - 1)
        fw.need(
            len(t) > 500
            and step > 0
            and max(abs(v)) > 0
            and np.all(np.isfinite(v))
            and max(abs(np.diff(t) / step - 1)) < 1e-6
            and abs(step / dt - round(step / dt)) < 1e-5
            and abs(t[0] / dt - (0.5 if "_it_" in key else 0.0)) < 1e-6
            and abs(t[-1] - end) < 1.01 * step,
            "slow-pulse probe clock",
        )
        probes[key] = (t, v, float(step))
        tails[key] = float(max(abs(v[t >= end - 0.25e-9])) / max(abs(v)))
    info = {k: v for k, v in rec.items() if k != "probes"}
    info.update(
        json_sha256=fw.sha(file),
        short_pulse_json_sha256=ref["json_sha256"],
        stop="time_cap" if abs(rec["time_limit_s"] - end) <= dt * 1.01 else "before_cap",
        tail_peak_fraction=tails,
        probe_samples={k: len(y) for k, (_, y, _) in probes.items()},
    )
    return info, probes


def moment(probes, end_s):
    """2 d(Udiff/Idiff)/ds at s=0 in nH. Use t in ns and each probe's own stamps."""

    def moments(kind):
        coeff = np.zeros(2)
        mass = 0.0
        for p, weight in ((1, 1), (2, -1)):
            key = f"port_{kind}_{p}"
            if key not in probes:
                if p == 1:
                    raise ValueError("Missing first probe")
                continue
            t, x, dt = probes[key]
            use = t <= end_s
            coeff += weight * dt * np.array([x[use].sum(), (t[use] * 1e9) @ x[use]])
            mass += dt * abs(x[use]).sum()
        return coeff, mass

    (u0, u1), _ = moments("ut")
    (i0, i1), mass = moments("it")
    fw.need(mass > 0 and abs(i0) > 1e-6 * mass, "vanishing time integral of drive")
    return {
        "series_nh": float(2 * (u0 * i1 / i0 - u1) / i0),
        "residual_dc_ohm": float(2 * u0 / i0),
        "current_area_ratio": float(abs(i0) / mass),
    }


def frequencies(probes, f, end_s):
    port = fw.odd(fw.transform(probes, 2j * np.pi * f, end_ns=end_s * 1e9))
    values = 1e9 * port.imag / (np.pi * f)
    fit = np.polynomial.polynomial.polyfit((f / 1e9) ** 2, values, 2)
    return float(fit[0])


def probe_case(name, folder=OUT):
    info, signals = load(name, folder)
    stop = info["actual_time_s"]
    full = moment(signals, stop)
    f = np.arange(1, 11) * 25e6 if CASES[name] == "stepped" else fw.BAND
    # Stay after the 3.18 ns excitation if the solver stops early.
    tail = min(1e-9, 0.8 * (stop - 3.18e-9))
    common, alternative = stop - tail, stop - tail / 2
    fw.need(stop > alternative > common, "slow-pulse tail cuts")
    return {
        "reference": info,
        "frequency_hz": f.tolist(),
        "moment": full,
        "estimates_nh": {
            "full_moment": full["series_nh"],
            "early": moment(signals, common)["series_nh"],
            "intermediate": moment(signals, alternative)["series_nh"],
            "frequency_fit": frequencies(signals, f, stop),
        },
        "shortened_stops_s": [common, alternative],
    }


def compare(a, b, previous):
    est = {key: x - b["estimates_nh"][key] for key, x in a["estimates_nh"].items()}
    primary = est["full_moment"]
    spread = max(abs(primary - x) for x in est.values())
    change = primary - previous
    return {
        "estimates_nh": est,
        "moment_nh": primary,
        "short_pulse_nh": previous,
        "moment_minus_short_pulse_nh": change,
        "max_method_change_nh": spread,
        "stable_extraction": spread <= DIAGNOSTIC_TOL_NH,
        "same_sign": bool(previous * primary > 0) if abs(primary) > spread else None,
        "within_repeatability_target": bool(
            spread <= DIAGNOSTIC_TOL_NH and abs(change) <= CROSS_PULSE_TOL_NH
        ),
    }


def envelope(probe, bins=160):
    """Per-bin voltage peaks in dB for display. No normalization enters the estimates."""
    t, x, _ = probe
    peak = np.max(abs(x))
    fw.need(peak > 0 and 0 < bins <= len(t), "invalid display signal")
    return [
        [float(1e9 * np.mean(t[idx])), float(20 * np.log10(max(np.max(abs(x[idx])) / peak, 1e-5)))]
        for idx in np.array_split(np.arange(len(t)), bins)
    ]


def evaluate(folder=OUT):
    via = fw.via_series(2)
    first = {name: row["fdtd_delta_nh"] for name, row in via["changes"].items()}
    first["uniform"] = fw.slot_case("base2")["excess_nh"]
    first["stepped"] = fw.coupon_case("thick2")["excess_nh"]
    results = {name: probe_case(name, folder) for name in CASES}
    _, fast, _ = fw.read_case(fw.REF / "via-fdtd", "near2", via=True)
    _, slow = load("near2", folder)
    changes = {}
    for key, (a, b) in PAIRS.items():
        changes[key] = {"left": a, "right": b, **compare(results[a], results[b], first[key])}
    return {
        "format": "pcbphys.loop.pulse-check/1",
        "code_sha256": loop_code_hash(),
        "processor_sha256": fw.sha(__file__),
        "evidence": "numerical_comparison_only",
        "hardware_validation": "not_established",
        "cases": results,
        "changes": changes,
        "near_port_1_voltage_db": {
            "wide": envelope(fast["port_ut_1"]),
            "slow": envelope(slow["port_ut_1"]),
        },
        "extraction_tolerance_nh": DIAGNOSTIC_TOL_NH,
        "cross_pulse_tolerance_nh": CROSS_PULSE_TOL_NH,
        "limitations": [
            "Same two-cell mesh and solver. Time-domain sensitivity only.",
            "Moments are sensitive to small late-time fields. Inspect both shortened records.",
            "The estimated differences are not hardware errors or confidence intervals.",
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=OUT)
    parser.add_argument("-o", type=Path, default=fw.REF / "pulse.json")
    opts = parser.parse_args()
    result = evaluate(opts.folder)
    opts.o.parent.mkdir(parents=True, exist_ok=True)
    opts.o.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(result["changes"], indent=2))
