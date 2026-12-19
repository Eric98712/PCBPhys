"""Compare frozen load studies, new geometry proposals and transient capacitance scans."""

from __future__ import annotations

import argparse
import json
import platform
from contextlib import nullcontext
from copy import deepcopy
from pathlib import Path
from time import perf_counter_ns

import numpy as np

from benchmarks.core_meta import provenance
from pcbphys import caprange
from pcbphys.contract import decode, digest
from pcbphys.core import NativeCore
from pcbphys.feedback.stream import CandidateStudy
from pcbphys.feedback.stream import code_hash as candidate_code_hash
from pcbphys.loads import LoadStudy, code_hash

EX = Path(__file__).resolve().parents[1] / "examples"
BOARD = EX / "coupling"


def _read(name):
    return decode((BOARD / name).read_bytes())


def _snapshots():
    return tuple(
        LoadStudy(_read(stem + ".json"), base_dir=BOARD) for stem in ("partial-4", "partial-4-wide")
    )


def _candidates():
    return CandidateStudy(_read("contiguous.json"), load=_read("loads/band.load"))


def _requests(group, count):
    for x in np.linspace(0.0, 1.0, count):
        if group.startswith("frozen"):
            disk = group == "frozen_disk"
            case = _read("loads/passive.load" if disk else "loads/spacing.load")
            if disk:
                case["unknown"]["max_reflection"] = round(0.35 + 0.65 * float(x), 8)
            elif group == "frozen_source":
                case["source_ohm"] = round(40 + 20 * float(x), 8)
            else:
                case["unknown"]["min_pf"] = round(0.5 + float(x), 8)
            yield case
        elif group.startswith("candidate"):
            parts = _read("contiguous.json")["sections"]
            if group == "candidate_gap":
                parts[1]["gap_mm"] = round(0.36 + 0.29 * float(x), 8)
            else:
                # Change two launch lengths. The paired cross-section is
                # unchanged throughout and each line retains its total length.
                offset = round(6 * float(x) - 3, 8)
                parts[1]["gap_mm"] = 0.67
                for index, sign in ((0, 1), (2, -1)):
                    parts[index]["lengths_mm"] = [n + sign * offset for n in (19, 34)]
            yield {"id": "layout", "sections": parts}
        else:
            job = decode((EX / "si/near100-pair.range").read_bytes())
            job["window"]["start_ps"] = round(3130 + 40 * float(x), 8)
            yield job


def _readout(group, response):
    if response["status"] != "ok":
        raise ArithmeticError(f"{group} did not produce a usable comparison: {response!r}"[:700])
    if group == "transient":
        m = response["metrics"]
        return m["worst_case_budget"], [
            m[key] for key in ("peak_lower_v", "peak_upper_v", "screened_floor_v", "screened_ceiling_v")
        ]
    if group.startswith("candidate"):
        m = response["result"]["metrics"]
    else:
        m = response["metrics"]
    if group == "frozen_disk":
        return m["direction"], [m["smaller_over_larger_max"]]
    return m["direction"], m["delta_window_v_per_v"]


def _summary(samples):
    return {
        "median_ms": float(np.median(samples)),
        "p95_ms": float(np.percentile(samples, 95)),
        "samples_ms": samples,
    }


def _trial(core, group, count, start):
    def prepare():
        if group.startswith("frozen"):
            a, b = _snapshots()
            return lambda case: a.compare(b, case)
        if group.startswith("candidate"):
            return _candidates().evaluate
        return lambda job: caprange.evaluate(job, base_dir=EX / "si")

    solvers = [prepare()]
    with core.activate():
        solvers.append(prepare())
    rows = list(_requests(group, count))
    if len(set(map(digest, rows))) != count:
        raise ValueError("Each timed task must be distinct")
    warm = deepcopy(rows[-1])
    if group == "candidate_gap":
        warm["sections"][1]["gap_mm"] = 0.70
    with core.activate():
        solvers[1](warm)
    solvers[0](warm)
    samples = [[], []]
    changes = []
    outcomes = []
    for i, row in enumerate(rows):
        pair = [None, None]
        for j in (0, 1) if (i + start) % 2 else (1, 0):
            with core.activate() if j else nullcontext():
                begin = perf_counter_ns()
                pair[j] = solvers[j](row)
                samples[j].append((perf_counter_ns() - begin) * 1e-6)
        (a, left), (b, right) = [_readout(group, report) for report in pair]
        if a != b or not np.allclose(left, right, rtol=1e-7, atol=2e-9):
            raise ArithmeticError(f"{group} comparison diverged at input {i}")
        changes.append(float(np.max(np.abs(np.subtract(left, right)))))
        outcomes.append(a)
    reference, native = map(_summary, samples)
    return {
        "group": group,
        "trials": count,
        "inputs_sha256": digest(rows),
        "directions": {name: outcomes.count(name) for name in sorted(set(outcomes))},
        "units": "V" if group == "transient" else "1" if group == "frozen_disk" else "V/V",
        "max_readout_abs_difference": max(changes),
        "python": reference,
        "native": native,
        "median_speedup": reference["median_ms"] / native["median_ms"],
    }


def benchmark(library, trials=31):
    if not 3 <= trials <= 401:
        raise ValueError("Expected 3 to 401 trials")
    core = NativeCore(library)
    schedule = [
        ("frozen_rc", trials),
        ("frozen_disk", trials),
        ("frozen_source", trials),
        ("candidate_shift", trials),
        ("candidate_gap", min(trials, 31)),
        ("transient", min(trials, 9)),
    ]
    groups = [_trial(core, name, count, i) for i, (name, count) in enumerate(schedule)]
    body = {
        "format": "pcbphys.loads.native/1",
        **provenance(__file__),
        "scope": (
            "Paired, alternating in-process Python API calls. Excludes startup, initial preparation, "
            "disk output, transport and final JSON encoding. Frozen 161-point spectra compare the same "
            "unknown load. Explicit 61-point layout edits include candidate networks, 0.5-5 pF "
            "comparisons and numerical screens. Transient includes board extraction and replay."
        ),
        "backend": core.identity,
        "python_code_sha256": code_hash(),
        "candidate_code_sha256": candidate_code_hash(),
        "caprange_code_sha256": caprange.code_hash(),
        "environment": {
            "python": platform.python_version(),
            "system": platform.system(),
            "numpy": np.__version__,
        },
        "groups": groups,
    }
    return {**body, "result_sha256": digest(body)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", required=True, type=Path)
    parser.add_argument("--trials", type=int, default=31)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = benchmark(args.library, args.trials)
    text = json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("x", encoding="utf-8", newline="\n") as file:
            file.write(text + "\n")
    else:
        print(text)
