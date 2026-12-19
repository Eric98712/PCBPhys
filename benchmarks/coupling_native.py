"""Replayable local field requests from five public KiCad boards and synthetic controls."""

from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path

from tools import line_windows as windows
from tools.multilayer_replay import ROOT, sha, signed, write

from benchmarks.multilayer_native import DEMOS
from pcbphys.contract import digest
from pcbphys.coupling import code_hash

OUTPUT = ROOT / "artifacts/coupling"
CONTROL = ("partial-4", "partial-4-wide", "partial-4-slot", "stepped-4")
CONFIG = {"mode": "coupling", "limit": 100, "minimum": 2.0}


def statistics(demos):
    rows = [w for v in demos.values() for w in v["windows"] if w["status"] == "ok"]
    return {
        "boards": len(demos),
        "with_solution": sum(r["accepted"] > 0 for r in demos.values()),
        "eligible": sum(r["eligible"] for r in demos.values()),
        "evaluated": sum(r["evaluated"] for r in demos.values()),
        "accepted": len(rows),
        "unequal": sum(w["widths_mm"][0] != w["widths_mm"][1] for w in rows),
        "layers": dict(Counter(w["layer"] for w in rows)),
        "unique_sections": len(
            {(tuple(sorted(w["widths_mm"])), w["gap_mm"], digest(w["stackup"])) for w in rows}
        ),
    }


def requests(demos):
    return b"".join(windows.task_lines(demos[name]) for name in DEMOS)


def benchmark(python, demos):
    controls = {}
    for key in CONTROL:
        src = ROOT / "examples/coupling/boards" / f"{key}.kicad_pcb"
        r = windows.run(src, python, "GND", **CONFIG, nets=["AGG", "VIC"], layer="F.Cu")
        controls[key] = r
        print(key, r["eligible"], r["accepted"], r["blocked_candidates"], flush=True)
    reports = {}
    for key, (folder, layers) in DEMOS.items():
        src = demos / folder / f"{key}.kicad_pcb"
        r = windows.run(src, python, "GND", **CONFIG)
        if (
            len(r["layers"]) != layers
            or windows.inspect_board(src)["result_sha256"] != r["stackup_sha256"]
        ):
            raise ValueError("Layer stack mismatch " + key)
        reports[key] = r
        print(key, r["eligible"], r["accepted"], r["blocked_candidates"], flush=True)
    data = requests(reports)
    result = signed(
        {
            "format": "pcbphys.coupling.native-windows/1",
            "scope": "Single straight windows, both saved and refilled copper. No full-net or whole-board result. No assumed terminations.",
            "hardware_validation": "not_established",
            "script_sha256": sha(Path(__file__)),
            "code_sha256": code_hash(),
            "controls": controls,
            "demos": reports,
            "summary": statistics(reports),
            "jsonl_sha256": sha256(data).hexdigest(),
        }
    )
    return result, data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kicad-python", required=True, type=Path)
    parser.add_argument("--demos", required=True, type=Path)
    opt = parser.parse_args()
    record, blob = benchmark(opt.kicad_python, opt.demos)
    write(OUTPUT / "reference/windows.json", record)
    (OUTPUT / "native-tasks.jsonl").write_bytes(blob)
    print(record["summary"])
