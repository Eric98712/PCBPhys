"""Render a single validated loop task or saved result as a portable offline HTML file."""

from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

from pcbphys.contract import decode
from pcbphys.loops import slot, solve
from pcbphys.loops.evaluate import loop_code_hash, verify_result
from pcbphys.loops.schema import LoopJob, Slot

TEMPLATE = Path(__file__).with_name("loop_report.template.html")


def _identity_views(r):
    """Omit the task source text and all input paths, retaining relevant geometry identifiers."""
    board = r["geometry"]
    geo = {
        k: board[k]
        for k in (
            "type",
            "net",
            "reference_net",
            "board_sha256",
            "layers",
            "signal_centre_mm",
            "trace_centre_mm",
            "along_unit",
            "positive_unit",
            "aperture_corners_mm",
            "trace_uuids",
            "zone_uuid",
            "layer_zone_uuids",
        )
        if k in board
    }
    quality = {key: val for key, val in r["quality"].items() if key != "detail"}
    spec = r["specification"]
    return {
        "name": r["name"],
        "status": r["status"],
        "geometry": geo,
        "resolved": r["resolved"],
        "metrics": r["metrics"],
        "fields": r["fields"],
        "quality": quality,
        "settings": spec["settings"],
        "test_frequency_hz": spec["test_frequency_hz"],
        "reference_ohm": spec["reference_ohm"],
        "er": spec["er"],
        "provenance": r["provenance"],
        "result_sha256": r["result_sha256"],
        "hardware_validation": r["hardware_validation"],
    }


def prepare(report):
    r = verify_result(report, accepted=False)
    if r["provenance"]["code_sha256"] != loop_code_hash():
        raise ValueError("Local model source has changed. Re-run the original loop task")
    display = _identity_views(r)
    if r["status"] == "ok" and r["resolved"]["kind"] == "slot" and not r["resolved"]["aperture"]:
        # A continuous plane has no excess-current field. Only evaluate its known straight line.
        spec = Slot.model_validate(r["resolved"])
        y = np.unique(
            np.r_[
                np.linspace(-spec.negative_mm, spec.positive_mm, 512),
                np.linspace(
                    max(-spec.negative_mm, -5 * spec.height_mm),
                    min(spec.positive_mm, 5 * spec.height_mm),
                    512,
                ),
            ]
        )
        u, value, _ = slot.background(spec, y)
        if not np.isclose(value, r["metrics"]["straight_nh_per_mm"], rtol=1e-8, atol=1e-12):
            raise ValueError("Inconsistent unbroken-plane baseline")
        display["baseline"] = {"y_mm": y.tolist(), "return_cumulative": u.tolist()}
    return display


def render(report):
    data = json.dumps(prepare(report), ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    data = data.replace("&", r"\u0026").replace("<", r"\u003c").replace(">", r"\u003e")
    template = TEMPLATE.read_text(encoding="utf-8")
    if template.count("@@REPORT@@") != 1:
        raise ValueError("Invalid report template")
    return template.replace("@@REPORT@@", data)


def _same_file(a, b):
    return a.resolve() == b.resolve() or (a.exists() and b.exists() and a.samefile(b))


def write_report(source, destination):
    source = Path(source)
    destination = Path(destination)
    if destination.suffix.lower() != ".html":
        raise ValueError("Use .html as the output extension")
    if any(_same_file(p, destination) for p in (source, TEMPLATE)):
        raise ValueError("Choose a distinct HTML output path")
    value = decode(source.read_bytes())
    if not isinstance(value, dict):
        raise TypeError("A single JSON loop task or result is required")
    if value.get("format") == "pcbphys.loop/1":
        job = LoopJob.model_validate(value)
        if hasattr(job.geometry, "path") and _same_file(source.parent / job.geometry.path, destination):
            raise ValueError("The output would overwrite the input board")
        report = solve(job, base_dir=source.parent, fields=True)
    elif value.get("format") == "pcbphys.loop.result/1":
        report = value
    else:
        raise ValueError("Expected pcbphys.loop/1 or pcbphys.loop.result/1")
    text = render(report)
    destination.parent.mkdir(exist_ok=True, parents=True)
    # Stage in the output folder. Invalid input never truncates an older report.
    with tempfile.TemporaryDirectory(dir=destination.parent) as folder:
        temp = Path(folder) / "case.html"
        temp.write_text(text, encoding="utf-8", newline="\n")
        os.replace(temp, destination)
    return {"status": report["status"], "result_sha256": report["result_sha256"]}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Single loop task or existing JSON result")
    parser.add_argument("-o", "--output", required=True, type=Path)
    args = parser.parse_args(argv)
    try:
        summary = write_report(args.source, args.output)
    except (
        ValueError,
        OSError,
        KeyError,
        IndexError,
        TypeError,
        AttributeError,
        ArithmeticError,
    ) as exc:
        print(json.dumps({"status": "invalid", "error": str(exc)}), file=sys.stderr)
        return 2
    print(json.dumps(summary))
    return 0 if summary["status"] == "ok" else 3


if __name__ == "__main__":
    sys.exit(main())
