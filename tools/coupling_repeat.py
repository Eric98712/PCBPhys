"""Reprocess a separate 24-drive acquisition without replacing the release evidence."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from benchmarks import coupling_multiport as multi
from benchmarks import coupling_wave as wave
from benchmarks import loads_frequency, loads_terminations

from tools.coupling_replay import solve_all, write
from tools.loads_replay import loaded_wave
from tools.s4p_replay import generate


def process(folder, dest):
    """Read the provided acquisition only. All derived files go to a fresh directory."""
    folder = Path(folder).resolve(strict=True)
    dest = Path(dest)
    if not folder.is_dir():
        raise ValueError("Provide the directory with the 24 acquisition records")
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(dest)
    reports = solve_all()
    first = wave.benchmark(reports, folder)
    full = multi.benchmark(reports, folder)
    loaded = loaded_wave(full, reports)
    terminations = loads_terminations.benchmark(full, reports)
    refined = loads_frequency.benchmark(full, reports, terminations, folder)
    exports = {k: multi.network_bytes(full, k) for k in wave.CASES}
    dest.mkdir(parents=True, exist_ok=False)
    for key, data in exports.items():
        with (dest / (key + "-fdtd.s4p")).open("xb") as f:
            f.write(data)
    multi.verify_files(full, dest)
    verdicts = generate(full, reports, dest, contracts=False)
    for name, report in (
        ("fullwave", first),
        ("multiport", full),
        ("loads-wave", loaded),
        ("termination-results", terminations),
        ("termination-frequency", refined),
    ):
        write(dest / (name + ".json"), report)
    return {
        "summary": full["summary"],
        "comparisons": verdicts,
        "same_passive": loaded["common_passive"],
        "terminations": terminations["summary"],
        "refined": refined["summary"],
        "hardware_validation": "not_established",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(process(args.folder, args.out), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
