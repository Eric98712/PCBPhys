"""Regenerate the distributed example reports, benchmarks and local viewer."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

from benchmarks.compare import fixture_job
from jsonschema import Draft202012Validator

from pcbphys.cli import main as cli
from pcbphys.compare import compare_power
from pcbphys.enclosure import enclose, enclose_file
from pcbphys.evaluate import solve, solve_file
from pcbphys.limits import EnclosedNetwork, enclosed_ranges
from pcbphys.report_schema import report_schema

from .dashboard import build
from .overview import build as build_overview

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts"
EXAMPLES = ROOT / "examples"


def dump(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(obj, indent=2, allow_nan=False, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )


def bounds():
    dest = OUT / "bounds"
    reports = {}
    for label, source, options in [
        ("strip", "strip.json", {"observations": []}),
        ("kelvin_terminal", "kelvin.json", {"observations": ["terminal"]}),
        ("four_wire", "coupon/four_wire.json", {}),
        ("four_wire_shell", "coupon/four_wire_shell.json", {}),
    ]:
        reports[label] = enclose_file(EXAMPLES / source, **options)
    for tag in ("return_coupon", "return_power", "return_analog", "return_opposed"):
        model = solve_file(EXAMPLES / "return_coupon" / (tag + ".json"))
        reports[tag] = enclose(model)
        if tag == "return_coupon":
            reports["return_coupon_fine"] = enclose(model, extra_levels=1)
        reports[tag + "_adaptive"] = enclose(model, adaptive_steps=8)
    for label, report in reports.items():
        if report["status"] != "ok":
            raise ArithmeticError(f"Unexpected enclosure abstention for {label}")
        EnclosedNetwork.from_report(report)
        dump(dest / (label + ".json"), report)
    spec = json.loads((EXAMPLES / "ranges/return_coupon.range").read_bytes())
    for suffix in ("", "_fine", "_adaptive"):
        result = enclosed_ranges(reports["return_coupon" + suffix], spec)
        if [t["budget"] for t in result["targets"]] != ["exceeded", "within"]:
            raise ArithmeticError("Unexpected C0 voltage budgets")
        dump(dest / ("return_limits" + suffix + ".json"), result)
    spec["targets"][1]["limit_v"] = 6e-6
    result = enclosed_ranges(reports["return_coupon_fine"], spec)
    if result["status"] != "abstain":
        raise ArithmeticError("Should abstain for the 6 uV limit")
    dump(dest / "return_limits_6uv.json", result)
    result = enclosed_ranges(reports["return_coupon_adaptive"], spec)
    if result["targets"][1]["budget"] != "exceeded" or any(
        t["width_check"]["status"] != "within" for t in result["targets"]
    ):
        raise ArithmeticError("Adaptive C0 decision or full-box resolution failed")
    dump(dest / "return_limits_6uv_adaptive.json", result)
    if cli(
        [
            "batch",
            str(dest / "return_coupon.json"),
            str(EXAMPLES / "batch.json"),
            "-o",
            str(dest / "batch.json"),
        ]
    ):
        raise ArithmeticError("Interval bulk evaluation failed")
    print("DC enclosures and budgets replayed", flush=True)


def examples():
    validator = Draft202012Validator(report_schema())
    for source in sorted(EXAMPLES.rglob("*.json")):
        if source.name == "batch.json" or source.relative_to(EXAMPLES).parts[0] in {
            "si",
            "loop",
            "multilayer",
            "coupling",
            "board",
            "planes",
            "bounce",
            "emi",
            "devices",
            "calibration",
        }:
            continue
        dest = OUT / (source.stem + ".json")
        extra = ["--fields", str(OUT / "strip.npz")] if source.stem == "strip" else []
        code = cli(["solve", str(source), "-o", str(dest), *extra])
        if code != (3 if source.stem == "underresolved" else 0):
            raise ArithmeticError(f"Unexpected exit {code} on {source.name}")
        report = json.loads(dest.read_bytes())
        validator.validate(report)
        print(source.stem, report["status"], report["quality"]["levels"][-1]["mesh_nodes"], flush=True)
    for spec in sorted((EXAMPLES / "ranges").glob("*.range")):
        name = spec.stem + ".json"
        if cli(["ranges", str(OUT / name), str(spec), "-o", str(OUT / "ranges" / name)]):
            raise ArithmeticError(f"Failed range replay for {name}")
    if cli(
        [
            "batch",
            str(OUT / "shared_return.json"),
            str(EXAMPLES / "batch.json"),
            "-o",
            str(OUT / "batch.json"),
        ]
    ):
        raise ArithmeticError("Batch replay failed")
    candidates = {}
    for label in ("strip", "constriction", "side_notch", "slot"):
        candidates[label] = solve(fixture_job(label, 0.4, 2)).report
        validator.validate(candidates[label])
        dump(OUT / "compare" / (label + ".json"), candidates[label])
    for margin, decision in ((1e-5, "left_lower"), (0.00208, "abstain"), (0.003, "equivalent")):
        result = compare_power(
            candidates["strip"], candidates["constriction"], case_id="drive", margin_w=margin
        )
        if result["decision"] != decision:
            raise ArithmeticError("Unexpected comparison outcome")
        dump(OUT / "compare" / ("result_" + decision + ".json"), result)
    bounds()
    build(OUT / "shared-return.html")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--benchmarks",
        action="store_true",
        help="Include convergence, public data, scenarios and timing",
    )
    args = parser.parse_args()
    examples()
    if args.benchmarks:
        for name in (
            "compare",
            "windings",
            "coupon_sweep",
            "shell",
            "analog",
            "resistors",
            "return_sweep",
            "adaptive",
            "throughput",
        ):
            subprocess.run([sys.executable, "-m", "benchmarks." + name], check=True, cwd=ROOT)
        build_overview()


if __name__ == "__main__":
    main()
