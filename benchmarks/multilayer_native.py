"""Check the optional KiCad 10 window adapter on public demos and controlled boards.

Only save local, replayable numerical requests and their provenance. The external
designs and temporary native polygons do not belong in the deliverable.
"""

from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import numpy as np
from tools import line_windows as windows
from tools.multilayer_replay import EX, OUT, REF, SI, read, sha, signed, write

from pcbphys.si.analysis import si_code_hash

DEMOS = {
    "CM5_MINIMA_3": ("cm5_minima", 6),
    "kit-dev-coldfire-xilinx_5213": ("kit-dev-coldfire-xilinx_5213", 4),
    "One-Air-Max": ("openair-max", 4),
    "tinytapeout-demo": ("tiny_tapeout", 4),
    "video": ("video", 4),
}
CONTROLS = (*SI, "buried-6-gap", "buried-6-mixed", "surface-4-gap")
CONFIG = {"minimum": 2.0, "limit": 100, "mode": "both", "stop_hz": 1.0e9}
REQUESTS = OUT / "native-tasks.jsonl"


def control_options(name):
    source = read(EX / (name + ".json"))["kicad"]
    return {
        **CONFIG,
        "nets": source["nets"],
        "side_er": source.get("side_er"),
        "inset": 3.0,
        "layer": source.get("signal_layer"),
    }


def verify_control(name, r):
    direct = read(OUT / (name + ".json"))
    if r["status"] != direct["status"] or r["selection"] != "fixed_inset":
        raise ValueError("Direct/local decision mismatch " + name)
    if name in SI:
        (row,) = r["windows"]
        (base,) = direct["sections"]
        if row["length_mm"] != (50 if name.startswith("buried") else 44):
            raise ValueError("Unexpected port geometry " + name)
        np.testing.assert_allclose(
            row["z_quasistatic_ohm"], base["z_quasistatic_ohm"], atol=1e-10, rtol=0
        )
        np.testing.assert_allclose(
            [row["width_mm"], row["gap_mm"]], [base["width_mm"], base["gap_mm"]], atol=1e-9, rtol=0
        )
        if row["reference_layers"] != direct["geometry"]["reference_layers"]:
            raise ValueError("Reference selection " + name)
    elif r["windows"] or r["blocked_candidates"] != {"saved_reference_gap": 1}:
        raise ValueError("Fixed window missed a cut or a different reference " + name)
    else:
        (where,) = r["blocked_examples"]
        if (
            where["affected_layer"] != direct["geometry"]["affected_reference"]
            or where["reason"] != "saved_reference_gap"
            or len(where["witness_mm"]) != 2
        ):
            raise ValueError("Fixed window reference localization " + name)


def task_bytes(reports):
    return b"".join(windows.task_lines(reports[name]) for name in DEMOS)


def summary(reports):
    rows = [row for r in reports.values() for row in r["windows"]]
    return {
        "demo_boards": len(reports),
        "with_accepted_windows": sum(r["accepted"] > 0 for r in reports.values()),
        "eligible": sum(r["eligible"] for r in reports.values()),
        "evaluated": len(rows),
        "accepted": sum(r["accepted"] for r in reports.values()),
        "accepted_by_kind": dict(
            Counter("single" if len(r["ports"]) == 1 else "pair" for r in rows if r["status"] == "ok")
        ),
        "accepted_by_layer": dict(Counter(r["layer"] for r in rows if r["status"] == "ok")),
    }


def benchmark(python, demos):
    copies = {}
    for name in CONTROLS:
        r = windows.run(EX / "boards" / (name + ".kicad_pcb"), python, "GND", **control_options(name))
        verify_control(name, r)
        copies[name] = r
        print("Control", name, r["status"], flush=True)
    reports = {}
    for name, (folder, layers) in DEMOS.items():
        start = perf_counter()
        src = demos / folder / (name + ".kicad_pcb")
        raw, stack, files = windows.capture(src, python, "GND")
        captured = perf_counter()
        if len(raw["layers"]) != layers:
            raise ValueError("Unexpected demo stack " + name)
        r = windows.evaluate(raw, stack, files, **CONFIG)
        print(
            name,
            f"native read {captured - start:.2f}s, search and solve {perf_counter() - captured:.2f}s",
            "windows",
            r["accepted"],
            "/",
            r["eligible"],
            "out of",
            len(raw["tracks"]),
            "named straight tracks",
            flush=True,
        )
        if windows.inspect_board(src) != stack:
            raise ValueError("Reduced and complete stack reader disagree " + name)
        reports[name] = r
        del raw
    blob = task_bytes(reports)
    body = {
        "format": "pcbphys.multilayer.windows/1",
        "hardware_validation": "not_established",
        "scope": "Local straight windows on KiCad examples, plus fixed control windows. Counts refer to candidate windows, not route coverage. Re-extraction requires matching original files and KiCad.",
        "script_sha256": sha(Path(__file__)),
        "code_sha256": si_code_hash(),
        "stack_checked_with_full_reader": list(DEMOS),
        "controls": copies,
        "demos": reports,
        "summary": summary(reports),
        "jsonl_sha256": sha256(blob).hexdigest(),
    }
    return signed(body), blob


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kicad-python", required=True, type=Path)
    parser.add_argument("--demos", required=True, type=Path)
    opt = parser.parse_args()
    record, blob = benchmark(opt.kicad_python, opt.demos)
    write(REF / "windows.json", record)
    REQUESTS.write_bytes(blob)
    print(record["summary"])
