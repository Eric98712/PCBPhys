"""Regenerate SI reports, independent comparisons, and an offline viewing page."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from pcbphys import __version__
from pcbphys.contract import decode
from pcbphys.si import solve, solve_file
from pcbphys.si.export import accepted_arrays, write_touchstone
from pcbphys.si.schema import load_task, schema_for
from pcbphys.si.variants import batch, compare

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/si"
OUT = ROOT / "artifacts/si"
TRIALS = {
    "reflection": ("step", "control", "right_lower"),
    "compare": ("pair", "wide", "right_lower"),
    "sampling-compare": ("sampling", "sampling-control", "right_lower"),
    "reversal": ("uniform", "narrow", "abstain"),
}
EXPORTS = {"step": 2, "pair": 4, "lossy": 2, "stripline": 4, "control": 2, "wide": 4}


def read(path):
    return decode(path.read_bytes())


def write(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, ensure_ascii=False, allow_nan=False, sort_keys=True, indent=2) + "\n",
        encoding="utf-8",
    )


def report_files():
    return [p for p in sorted(EX.glob("*.json")) if read(p)["format"] == "pcbphys.si/1"]


def regenerate():
    for name in ["task", "result", "batch", "compare"]:
        write(ROOT / f"docs/si.{name}.schema.json", schema_for(name))
    for p in report_files():
        r = solve_file(p)
        if r["status"] != ("abstain" if p.stem == "split" else "ok"):
            raise ArithmeticError(f"{p.name}: {r['quality']}")
        write(OUT / p.name, r)
        if p.stem in EXPORTS:
            write_touchstone(r, OUT / f"{p.stem}.s{EXPORTS[p.stem]}p")
        print(p.name, r["status"], flush=True)
    for name, (a, b, verdict) in TRIALS.items():
        r = compare(
            load_task(EX / f"{a}.json"),
            load_task(EX / f"{b}.json"),
            read(EX / f"{name}.json"),
            base_dirs=(EX, EX),
        )
        if r["decision"] != verdict:
            raise ArithmeticError(f"{name}: expected {verdict}")
        write(OUT / f"{name}.json", r)
    result = batch(load_task(EX / "pair-wide.json"), read(EX / "batch.json"))
    if result["accepted"] != result["total"]:
        raise ArithmeticError("Batch should be fully accepted")
    write(OUT / "batch.json", result)


def references():
    from benchmarks.si_coupled_reference import benchmark as coupled
    from benchmarks.si_rectangular import benchmark as rectangular
    from benchmarks.si_throughput import benchmark as throughput
    from benchmarks.si_vna import benchmark as vna
    from skrf import Network
    from skrf import __version__ as skrf_version

    for label, check in [("coupled", coupled), ("rectangular", rectangular), ("vna", vna)]:
        write(OUT / f"reference/{label}.json", check())
        print("Reference", label, flush=True)
    round_trip = {}
    for label, n in EXPORTS.items():
        r = read(OUT / f"{label}.json")
        f, s = accepted_arrays(r)
        sample = Network(str(OUT / f"{label}.s{n}p"))
        np.testing.assert_array_equal(sample.f, f)
        np.testing.assert_allclose(sample.s, s, rtol=0, atol=1e-14)
        np.testing.assert_allclose(sample.z0, r["reference_ohm"], rtol=0, atol=1e-14)
        round_trip[label] = {
            "result_sha256": r["result_sha256"],
            "ports": n,
            "points": len(f),
            "max_abs_difference": float(abs(sample.s - s).max()),
        }
    write(
        OUT / "reference/touchstone.json",
        {"reader": "scikit-rf", "version": skrf_version, "reports": round_trip},
    )
    write(OUT / "timing.json", throughput())


def compact(report, mode):
    if report["status"] != "ok":
        raise ValueError(report["quality"])
    time = report["time"]
    x = np.array(time["time_ps"]) * 1e-3
    s = report["sweep"]
    entry = {"metrics": report["metrics"], "sha": report["result_sha256"], "t_ns": x.tolist()}
    if mode == "step":
        entry["tdr"] = time["tdr_ohm"]
        entry["z"] = [section["z_quasistatic_ohm"][0] for section in report["sections"]]
        entry["echo"] = [section["nominal_entrance_echo_ps"][0] * 1e-3 for section in report["sections"]]
        entry["ghz"] = (np.array(s["frequency_hz"]) * 1e-9).tolist()
        entry["s11"] = np.abs(
            np.array(s["s_real"])[:, 0, 0] + 1j * np.array(s["s_imag"])[:, 0, 0]
        ).tolist()
    elif mode == "pair":
        entry["near"] = (np.array(time["next_v"]) * 1e3).tolist()
        entry["far"] = (np.array(time["fext_v"]) * 1e3).tolist()
    elif mode == "sampling":
        entry["near"] = (np.array(time["loaded_victim"]["near_v"]) * 1e3).tolist()
        entry["far"] = (np.array(time["loaded_victim"]["far_v"]) * 1e3).tolist()
    return entry


def circuit_view():
    """Don't combine pre-existing circuit traces with a different solver revision."""
    path = OUT / "reference/ngspice.json"
    if not path.exists():
        return None
    reference = read(path)
    result = {}
    for name, key in [("step", "reflected"), ("pair", "fext"), ("sampling", "loaded_far")]:
        record = reference["cases"][name]
        si = read(OUT / f"{name}.json")
        if record["result_sha256"] != si["result_sha256"]:
            return None
        t = si["time"]
        v = t["loaded_victim"]["far_v"] if name == "sampling" else t[key + "_v"]
        levels = [level["signals"][key] for level in record["levels"]]
        result[name] = {
            "time_ps": t["time_ps"],
            "si_v": v,
            "spice_v": levels[-1]["spice_on_si_grid_v"],
            "max_error_v": [level["max_abs_error_v"] for level in levels],
            "raw_peak": levels[-1]["spice_raw_peak"],
            "si_peak": levels[-1]["si_peak"],
            "version": reference["ngspice"],
        }
    return result


def viewer_data():
    source = read(OUT / "reference/vna.json")
    output = {
        "project_version": __version__,
        "circuit": circuit_view(),
        "vna": {k: source[k] for k in ("features", "bands", "curves", "frequency_hz", "transfer")},
        "split": read(OUT / "split.json")["quality"],
    }
    for mode, left, right, values in [
        ("step", "step", "control", [70, 120, 240]),
        ("pair", "pair", "wide", [280, 400, 650]),
        ("sampling", "sampling", "sampling-control", [2, 5, 10]),
    ]:
        data = {}
        for value in values:
            rows = []
            for label in (left, right):
                task = read(EX / f"{label}.json")
                if mode == "sampling":
                    task["victim"]["far"]["capacitance_pf"] = value
                else:
                    task["edge"]["rise_ps"] = value
                actual = solve(task, base_dir=EX)
                if task == read(EX / f"{label}.json"):
                    saved = read(OUT / f"{label}.json")
                    if actual["result_sha256"] != saved["result_sha256"]:
                        raise ValueError(f"Stale nominal report: {label}")
                rows.append(compact(actual, mode))
            data[str(value)] = rows
        output[mode] = data
    return output


def build_viewer():
    text = (ROOT / "tools/si_viewer.template.html").read_text(encoding="utf8")
    data = json.dumps(viewer_data(), ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    (OUT / "index.html").write_text(
        text.replace("@@SI_DATA@@", data.replace("<", "\\u003c")), encoding="utf-8"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--references", action="store_true", help="Recompute VNA, FEM, roundtrip and timing data"
    )
    parser.add_argument("--viewer-only", action="store_true")
    parser.add_argument(
        "--ngspice-library",
        type=Path,
        help="Refresh the external transient checks from a local shared library",
    )
    args = parser.parse_args()
    if not args.viewer_only:
        regenerate()
    if args.references:
        references()
    if args.ngspice_library:
        from benchmarks.external.si_spice import benchmark

        benchmark(args.ngspice_library)
    build_viewer()
