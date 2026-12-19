"""Independent port-distance experiment for the small even-minus-odd phase delay.

This is a diagnostic prompted by a discrepancy in the 15 mm half length.
All original and supplementary trials are retained. A second calculation uses
only the first 2.5 ns so the extra decay time cannot explain a sign change.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from benchmarks import multilayer_wave as line
from pcbphys.contract import digest
from pcbphys.si.analysis import si_code_hash

TRIALS = (
    (4, "middle", 30),
    (6, "middle", 24),
    (6, "middle", 30),
    (6, "middle", 42),
    (6, "fine", 30),
    (6, "dense", 30),
)
BASELINES = ((4, "middle", 15), (6, "middle", 15), (6, "fine", 15), (6, "dense", 15))
FIRST = 2.5e-9


def _measure(meta, data):
    dx = meta["geometry"]["dx_mm"]
    ph = line._transform(data, line.FREQ, 0.5)
    early = {
        key: row[data["t_" + (key[-1] if key.startswith("t_") else key[0])] <= FIRST]
        for key, row in data.items()
    }
    if meta["actual_time_s"] < FIRST - 2 * meta["time_step_s"]:
        raise ValueError("Cannot compare equal observation intervals")
    return {
        "nominal": line.from_phasors(ph, line.FREQ, dx).real,
        "early": line.extract_waves(early, line.FREQ, dx).real,
        "shorter": line.from_phasors(ph, line.FREQ, dx, spacing=3.0).real,
        "upper": line.from_phasors(ph, line.FREQ, dx, face="t").real,
        "lower": line.from_phasors(ph, line.FREQ, dx, face="b").real,
        "alternate": line.extract_waves(data, line.FREQ, dx, tail=0.65).real,
        "untapered": line.extract_waves(data, line.FREQ, dx, tail=1.0).real,
    }


def _range(a):
    return [float(np.min(a)), float(np.max(a))]


def _pair(n, mesh, half, base=line.BASE):
    name = f"buried-{n}"
    target = line.predicted(line.CASES[name])
    modal = target[0] - target[1]
    if n == 4 and abs(modal[1]) < 1e-9:
        modal[1] = 0
    folder = base / ("fdtd" if half == 15 else "launch-fdtd")
    sources = {}
    results = []
    for mode in line.MODES:
        meta, data = line._read(folder, name, mode, mesh, half=half)
        results.append(_measure(meta, data))
        sources[mode] = {
            "metadata_sha256": line._fingerprint(folder / (meta["case"] + ".json")),
            **{
                k: meta[k]
                for k in (
                    "case",
                    "openems",
                    "csxcad",
                    "actual_time_s",
                    "reached_time_limit",
                    "iterations",
                )
            },
            "cells": meta["geometry"]["cells"],
        }
    even, odd = results
    deltas = {k: even[k] - odd[k] for k in even}
    nominal = deltas["nominal"]
    return {
        "n": n,
        "mesh": mesh,
        "half_mm": half,
        "sources": sources,
        "fast_even_minus_odd": modal.tolist(),
        "delta_by_probe": {k: d.tolist() for k, d in deltas.items()},
        "z_ranges_ohm": {k: _range(d[:, 0]) for k, d in deltas.items()},
        "phase_delay_ranges_ps": {k: _range(d[:, 1]) for k, d in deltas.items()},
        "nominal_peak_abs_difference": line._peak(nominal - modal),
        "max_changes": {k: line._peak(d - nominal) for k, d in deltas.items() if k != "nominal"},
        "max_relative_by_mode": np.max(
            [line._peak(x["nominal"] / y - 1) for x, y in zip(results, target, strict=True)], axis=0
        ).tolist(),
        "earlier_even_counts": {k: int(np.sum(d[:, 1] < 0)) for k, d in deltas.items()},
    }


def benchmark(base=line.BASE):
    rows = {f"{n}-{mesh}-x{half}": _pair(n, mesh, half, base) for n, mesh, half in (*BASELINES, *TRIALS)}
    supplementary = [r for r in rows.values() if r["half_mm"] != 15]

    def change(left, right):
        a, b = (np.asarray(rows[k]["delta_by_probe"]["nominal"]) for k in (left, right))
        return line._peak(a - b)

    summary = {
        "additional_runs": 2 * len(supplementary),
        "time_limited": sum(
            r["reached_time_limit"] for row in supplementary for r in row["sources"].values()
        ),
        "baseline_middle_ps": rows["6-middle-x15"]["phase_delay_ranges_ps"]["nominal"],
        "baseline_dense_ps": rows["6-dense-x15"]["phase_delay_ranges_ps"]["nominal"],
        "extended_middle_ps": rows["6-middle-x30"]["phase_delay_ranges_ps"]["nominal"],
        "extended_dense_ps": rows["6-dense-x30"]["phase_delay_ranges_ps"]["nominal"],
        "extended_dense_early_ps": rows["6-dense-x30"]["phase_delay_ranges_ps"]["early"],
        "extended_dense_untapered_ps": rows["6-dense-x30"]["phase_delay_ranges_ps"]["untapered"],
        "fast_6_ps": rows["6-dense-x30"]["fast_even_minus_odd"][1],
        "middle_30_to_42": change("6-middle-x30", "6-middle-x42"),
        "extended_fine_to_dense": change("6-fine-x30", "6-dense-x30"),
        "homogeneous_middle_ps": rows["4-middle-x30"]["phase_delay_ranges_ps"]["nominal"],
        "all_extended_six_earlier_even": {
            k: all(r["earlier_even_counts"][k] == len(line.FREQ) for r in supplementary if r["n"] == 6)
            for k in rows["6-middle-x30"]["earlier_even_counts"]
        },
    }
    body = {
        "format": "pcbphys.multilayer.launch/1",
        "code_sha256": si_code_hash(),
        "script_sha256": line._fingerprint(Path(__file__)),
        "reducer_sha256": line._fingerprint(Path(line.__file__)),
        "geometry_script_sha256": line._fingerprint(line.LAUNCH_GEN),
        "frequency_hz": line.FREQ.tolist(),
        "columns": ["even_minus_odd_ohm", "even_minus_odd_phase_delay_ps"],
        "analysis_length_mm": line.LENGTH_MM,
        "summary": summary,
        "records": rows,
        "scope": "Post hoc sensitivity to a finite port offset and record window. Phase delay normalized to 50 mm. Retains original short fixtures and untapered probes. Not a broadband crosstalk, group delay or hardware validation.",
    }
    return {**body, "result_sha256": digest(body)}


if __name__ == "__main__":
    data = benchmark()
    (line.BASE / "launch.json").write_text(
        json.dumps(data, allow_nan=False, indent=2) + "\n", encoding="utf8", newline="\n"
    )
    print(json.dumps(data["summary"], indent=2))
