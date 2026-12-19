"""Rebuild local model reports and the offline viewer. Never starts openEMS."""

from __future__ import annotations

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from pcbphys import __version__
from pcbphys.loops import solve_file
from pcbphys.loops.evaluate import loop_code_hash
from pcbphys.loops.observe import observe
from pcbphys.loops.schema import BatchSpec, load_job, schema_for
from pcbphys.loops.variants import batch, compare
from tools.loop_lab import Trial
from tools.loop_report import write_report
from tools.si_replay import read, write

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/loop"
OUT = ROOT / "artifacts/loop"
REF = OUT / "reference"
SCHEMAS = ("task", "result", "batch", "compare", "observe")
SINGLE_PAGES = ("slot-offset", "via-skew", "via-missing")
REFUSE = {
    "slot-open": "open_or_split_plane",
    "slot-hf": "electrically_large",
    "via-missing": "no_return_conductor",
}
TRIALS = {
    "slot-compare": ("slot", "slot-short", "right_lower"),
    "slot-control": ("slot", "slot-solid", "right_lower"),
    "via-compare": ("via-far", "via-near", "right_lower"),
    "via-add": ("via-near", "via-double", "right_lower"),
    "via-uncertain": ("via-near", "via-double", "abstain"),
}


def tasks():
    return [p for p in sorted(EX.glob("*.json")) if read(p)["format"] == "pcbphys.loop/1"]


def regenerate():
    write(ROOT / "docs/loop.trial.schema.json", Trial.model_json_schema())
    for kind in SCHEMAS:
        write(ROOT / f"docs/loop.{kind}.schema.json", schema_for(kind))
    for p in tasks():
        r = solve_file(p, fields=True)
        if r["quality"]["reasons"] != ([REFUSE[p.stem]] if p.stem in REFUSE else []):
            raise ArithmeticError(f"{p.name}: {r['quality']}")
        write(OUT / p.name, r)
        print(p.stem, r["status"], flush=True)
    for label, (a, b, expected) in TRIALS.items():
        r = compare(
            load_job(EX / (a + ".json")),
            load_job(EX / (b + ".json")),
            read(EX / (label + ".json")),
            base_dirs=(EX, EX),
        )
        if r["decision"] != expected:
            raise ArithmeticError(label + " unexpected paired verdict")
        write(OUT / (label + ".json"), r)
    group = BatchSpec.model_validate(read(EX / "batch.json"))
    paths = [EX / case.path for case in group.cases]
    result = batch([load_job(p) for p in paths], group, base_dirs=[p.parent for p in paths])
    if result["accepted"] != 9 or result["total"] != 12:
        raise ArithmeticError("Unexpected example coverage")
    write(OUT / "batch.json", result)


def touchstone_text(case):
    """Export independent symmetric two-port data from a full-domain openEMS run."""
    from benchmarks.loop_fullwave import read_case, scattering, transform

    f = np.linspace(1e8, 5e8, 21)
    identity, data, _ = read_case(REF / "fdtd", case)
    if identity["geometry"]["voltage_odd_symmetry"]:
        raise ValueError("A half-domain result cannot supply an independent two-port")
    s = scattering(transform(data, 2j * np.pi * f))
    lines = [
        "! openEMS synthetic numerical reference. Not a VNA measurement.",
        "! S11=S22 and S21=S12 by geometric symmetry. Port 1 excited.",
        "! case " + case + " json_sha256 " + identity["json_sha256"],
        "# Hz S RI R 50",
    ]
    for freq, p, q in zip(f, s["s11"], s["s21"], strict=True):
        lines.append(" ".join(f"{t:.17g}" for t in [freq, *p, *q, *q, *p]))
    return "\n".join(lines) + "\n"


def paired_observation():
    directory = OUT / "observation"
    directory.mkdir(parents=True, exist_ok=True)
    prediction = read(OUT / "slot-control.json")
    record = {"id": "full_domain_2_cells"}
    for side, case in [("left", "two_port_slot"), ("right", "two_port_solid")]:
        path = directory / (case + ".s2p")
        path.write_text(touchstone_text(case), encoding="ascii", newline="\n")
        record[side] = {"path": path.name, "sha256": sha256(path.read_bytes()).hexdigest()}
    request = {
        "format": "pcbphys.loop.observe/1",
        "provenance": "numerical",
        "source": "openEMS 0.37.0, symmetric 18 mm uniform synthetic fixture, 2 cells through substrate.",
        "reference_planes": "50 ohm lumped terminals at x = +9 and -9 mm. No de-embedding.",
        "calibration": "Symmetric full-domain S matrix from U/I probes. Numerical replay only.",
        "prediction_sha256": prediction["result_sha256"],
        "pairs": [record],
        "min_hz": 1e8,
        "max_hz": 5e8,
        "extraction_tolerance_nh": 0.01,
        "agreement_tolerance_nh": 0.1,
    }
    write(directory / "manifest.json", request)
    result = observe(prediction, request, base_dir=directory)
    write(directory / "result.json", result)
    print("Paired S2P replay", result["status"], result["metrics"], flush=True)


def references():
    from benchmarks.loop_fullwave import evaluate as fullwave
    from benchmarks.loop_population import evaluate as survey
    from benchmarks.loop_pulse import evaluate as pulses
    from benchmarks.loop_reference import evaluate
    from benchmarks.loop_tail import evaluate as tail
    from benchmarks.loop_vna import evaluate as measured_lines

    write(REF / "independent.json", evaluate())
    print("Independent panels, line sources and bipolar coordinates", flush=True)
    write(REF / "fullwave.json", fullwave())
    print("Recomputed openEMS probe comparisons", flush=True)
    write(REF / "pulse.json", pulses())
    print("Cross-checked 900 MHz transient moments on matching spatial models", flush=True)
    write(REF / "tail.json", tail())
    print("Checked 10-to-30 ns sensitivity on the uniform slot comparison", flush=True)
    write(REF / "vna-lines.json", measured_lines())
    print("Measured mTRL line holdout", flush=True)
    write(REF / "survey.json", survey())
    paired_observation()


def compact(report):
    return {
        k: report[k]
        for k in ("name", "metrics", "geometry", "resolved", "fields", "quality", "result_sha256")
    }


def viewer_data():
    code = loop_code_hash()
    reports = {}
    for path in tasks():
        row = read(OUT / path.name)
        if row["provenance"]["code_sha256"] != code:
            raise ValueError("Regenerate the saved local model reports")
        reports[path.stem] = compact(row)
    ref = read(REF / "fullwave.json")
    independent = read(REF / "independent.json")
    vna = read(REF / "vna-lines.json")
    pulse = read(REF / "pulse.json")
    tail = read(REF / "tail.json")
    survey = read(REF / "survey.json")
    if any(row["code_sha256"] != code for row in (ref, independent, vna, survey, pulse, tail)):
        raise ValueError("Rebuild stale numerical references before showing them")
    transfers = {}
    for k in ("slot-compare", "via-compare", "via-add", "via-uncertain"):
        report = read(OUT / (k + ".json"))
        transfers[k] = {
            "decision": report["decision"],
            "reason": report["reason"],
            "margin": report["inputs"]["spec"]["margin_nh"],
            "rows": [
                {
                    "id": r["scenario"]["id"],
                    "decision": r["decision"],
                    "delta": r["primary"]["left_minus_right_nh"],
                    "alt": r.get("alternative_aperture_source", {}).get("left_minus_right_nh"),
                }
                for r in report["rows"]
            ],
        }
    return {
        "version": __version__,
        "reports": reports,
        "trials": transfers,
        "em": {
            "slot": ref["slot"],
            "via": ref["via"],
            "holdout": ref["holdout"],
            "vna": vna,
            "pulse": pulse,
            "tail": tail,
        },
        "survey": {k: survey[k] for k in ("summary", "rows", "summary_after_refinement", "retries")},
        "boundary": {
            k: {
                "frozen": r["stream"][-1]["frozen_trace_nh"],
                "reference": r["collocation"][-1]["frozen_trace_nh"],
            }
            for k, r in independent["slots"].items()
        },
        "observation": read(OUT / "observation/result.json")["metrics"],
    }


def build_case_pages():
    for name in SINGLE_PAGES:
        write_report(OUT / (name + ".json"), OUT / "reports" / (name + ".html"))


def build_viewer():
    build_case_pages()
    template = (ROOT / "tools/loop_viewer.template.html").read_text(encoding="utf-8")
    data = json.dumps(viewer_data(), ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    if template.count("@@LOOP_DATA@@") != 1:
        raise ValueError("Invalid local viewer template")
    (OUT / "index.html").write_text(
        template.replace("@@LOOP_DATA@@", data.replace("<", "\\u003c")), encoding="utf-8"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--references",
        action="store_true",
        help="Reprocess persisted independent EM runs and numerical references",
    )
    cli.add_argument("--timing", action="store_true", help="Repeat CPU timings")
    cli.add_argument("--reports-only", action="store_true", help="Do not build the offline viewer")
    cli.add_argument("--viewer-only", action="store_true")
    args = cli.parse_args()
    if args.viewer_only and (args.reports_only or args.references or args.timing):
        cli.error("Use --viewer-only by itself")
    if not args.viewer_only:
        regenerate()
    if args.references:
        references()
    if args.timing:
        from benchmarks.loop_throughput import benchmark

        write(OUT / "timing.json", benchmark())
    if not args.reports_only:
        build_viewer()
