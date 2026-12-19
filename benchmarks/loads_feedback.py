"""Repeated requests against fixed board snapshots, with and without new shunts."""

from __future__ import annotations

import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from threading import Timer
from time import perf_counter_ns

import numpy as np
from tools.multilayer_replay import ROOT, read, sha, signed

from pcbphys.contract import decode, digest
from pcbphys.loads import LoadStudy, code_hash

EX = ROOT / "examples/coupling"
COUNT = 100
GROUPS = ("disk", "range", "shunts", "compare")


def prepared():
    return [
        LoadStudy(read(EX / (name + ".json")), base_dir=EX) for name in ("partial-4", "partial-4-wide")
    ]


def inputs(group):
    if group not in GROUPS:
        raise ValueError(group)
    cfg = read(EX / ("loads/passive.load" if group == "disk" else "loads/spacing.load"))
    lines = []
    for n in range(COUNT):
        if group == "disk":
            cfg["unknown"]["max_reflection"] = round(0.25 + 0.0075 * n, 6)
        elif group == "shunts":
            cfg["other_victim"]["r_ohm"] = round(40 + 0.3 * n, 6)
        else:
            cfg["unknown"]["min_pf"] = round(0.5 + 0.01 * n, 6)
        lines.append(json.dumps(cfg, separators=(",", ":")).encode())
    return lines


def trial(group, boards):
    a, b = boards
    lines = inputs(group)

    def one(line):
        job = decode(line)
        out = a.compare(b, job) if group == "compare" else a.evaluate(job)
        return json.dumps(out, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()

    one(lines[-1])
    times = []
    hashes = []
    for line in lines:
        before = perf_counter_ns()
        body = one(line)
        times.append((perf_counter_ns() - before) * 1e-6)
        data = decode(body)
        if data["status"] != "ok" or (group == "compare" and data["metrics"]["direction"] != "lower"):
            raise ArithmeticError(data["quality"])
        hashes.append(data["result_sha256"])
    if len(set(hashes)) != COUNT or len(set(lines)) != COUNT:
        raise ValueError("Benchmarks must use distinct loads")
    return {
        "samples_ms": times,
        "distinct": len(set(hashes)),
        "inputs_sha256": digest([decode(v) for v in lines]),
        "results_sha256": digest(hashes),
    }


def statistics(row):
    samples = row["samples_ms"]
    return {"median_ms": float(np.median(samples)), "p95_ms": float(np.percentile(samples, 95))}


def transport(expected):
    """One outstanding comparison per round trip. Read every line before submitting the next."""
    args = [
        sys.executable,
        "-m",
        "pcbphys.loads",
        "--stream",
        str(EX / "partial-4.json"),
        "--candidate",
        str(EX / "partial-4-wide.json"),
        "--stats",
    ]
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    rows = inputs("compare")
    packets = [
        json.dumps({"id": str(i), "conditions": decode(x)}, separators=(",", ":")).encode() + b"\n"
        for i, x in enumerate(rows)
    ]
    hashes, times = [], []
    started = perf_counter_ns()
    with subprocess.Popen(
        args, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env, cwd=ROOT
    ) as process:
        deadline = Timer(120, process.kill)
        deadline.start()
        try:

            def one(packet):
                process.stdin.write(packet)
                process.stdin.flush()
                answer = process.stdout.readline()
                stop = perf_counter_ns()
                if not answer:
                    raise RuntimeError("Resident evaluator did not return a line")
                r = decode(answer)
                if r["status"] != "ok" or r["id"] != decode(packet)["id"]:
                    raise ValueError("Request mismatch")
                return stop, r["result"]["result_sha256"]

            first, warm = one(packets[-1])
            for packet in packets:
                before = perf_counter_ns()
                stop, key = one(packet)
                times.append((stop - before) * 1e-6)
                hashes.append(key)
            process.stdin.close()
            if (
                process.wait(timeout=15) != 0
                or process.stdout.read()
                or decode(process.stderr.read())
                != {"ok": COUNT + 1, "total": COUNT + 1, "invalid": 0, "abstain": 0}
            ):
                raise ValueError("Resident evaluator did not shut down cleanly")
        finally:
            deadline.cancel()
            if process.poll() is None:
                process.kill()
                process.wait(timeout=10)
    if digest(hashes) != expected["results_sha256"] or hashes[-1] != warm:
        raise ValueError("Transport and direct answers differ")
    return {
        "first_response_ms": (first - started) * 1e-6,
        "samples_ms": times,
        "distinct": len(set(hashes)),
        "results_sha256": digest(hashes),
        "inputs_sha256": digest([decode(v) for v in rows]),
        "scope": "Fresh Python process. First reply includes interpreter startup, both board preparations and a warm-up comparison. Timed samples measure one flushed JSONL request through the complete reply line on local pipes, excluding client encode/decode. Same 100 loads and hashes as the compare group.",
    }


def benchmark():
    models = prepared()
    runs = {group: trial(group, models) for group in GROUPS}
    resident = transport(runs["compare"])
    return signed(
        {
            "format": "pcbphys.loads.timing/1",
            "hardware_validation": "not_established",
            "script_sha256": sha(Path(__file__)),
            "code_sha256": code_hash(),
            "count": COUNT,
            "measurements": runs,
            "summary": {k: statistics(v) for k, v in runs.items()},
            "resident": {**resident, "summary": statistics(resident)},
            "environment": {
                "python": platform.python_version(),
                "system": platform.system(),
                "processor": platform.processor(),
                "numpy": np.__version__,
                "threads": {
                    k: os.getenv(k)
                    for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")
                },
            },
            "scope": "Warm LoadStudy snapshots, distinct requests. Includes UTF-8 decode, validation, evaluation and compact response encoding. Excludes field solve, initial four-port preparation, transport, process startup and files. No completed answers reused. Only shunts changes the three fixed terminations.",
        }
    )
