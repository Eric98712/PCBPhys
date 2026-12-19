"""Measure local time to compare a fresh layout with one fixed baseline.

There is one outstanding request. The parent waits for the full JSON line
before writing the next proposal. Complete verdicts are never reused.
"""

from __future__ import annotations

import json
import os
import platform
import subprocess
import sys
from collections import Counter
from pathlib import Path
from threading import Timer
from time import perf_counter_ns

import numpy as np
from tools.multilayer_replay import ROOT, read, sha, signed

from pcbphys.contract import decode, digest
from pcbphys.feedback.stream import CandidateStudy, code_hash

EX = ROOT / "examples/coupling"
BASE = EX / "contiguous.json"
LOAD = EX / "loads/band.load"
FILM = {"model": "rectangular_conformal", "er": 3.4, "thickness_mm": 0.015, "source": "Assumed 15 um"}
GROUPS = ("move", "gap", "gap_rc", "gap_rc_film", "gap_rc_film_24")
COUNT = 32


def settings(key):
    if key not in GROUPS:
        raise ValueError(key)
    cli, opts = (
        (["--load", str(LOAD)], {"load": read(LOAD)})
        if "_rc" in key
        else (["--metric", "next"], {"metric": "next"})
    )
    if "film" in key:
        opts.update(additional_coatings=[FILM])
        cli.extend(["--add-film", "0.015", "3.4", FILM["source"]])
    if key.endswith("_24"):
        opts["resolution"] = 24
        cli.extend(["--resolution", "24"])
    return cli, opts


def inputs(key):
    settings(key)
    baseline = read(BASE)["sections"]
    result = [{"id": "warm-up", "sections": baseline}]
    for i in range(COUNT):
        left, pair, right = read(BASE)["sections"]
        if key == "move":
            # Shift the overlap along the victim only, without changing the terminal lengths.
            shift = (i - 15.5) * 1.6
            left["lengths_mm"][1] = round(34 + shift, 6)
            right["lengths_mm"][1] = round(34 - shift, 6)
        else:
            pair["gap_mm"] = round(0.18 + i * 0.016, 6)
        result.append({"id": key + "-" + str(i), "sections": [left, pair, right]})
    if len({digest(item["sections"]) for item in result}) != COUNT + 1:
        raise ValueError("Each layout must be distinct from the others and the initial board")
    return result


def checked(response, packet):
    body = response["result"]
    if (
        response["id"] != packet["id"]
        or response["status"] not in ("ok", "abstain")
        or response["error"] is not None
        or body["result_sha256"] != digest({k: v for k, v in body.items() if k != "result_sha256"})
    ):
        raise ValueError("Invalid resident proposal reply")
    return (
        (body["metrics"] or {}).get("direction", "abstain"),
        body["result_sha256"],
        body["candidate_evaluated"],
    )


def labels(replies):
    dirs, keys, evaluated = zip(*replies, strict=True)
    if len(set(keys)) != COUNT or len(replies) != COUNT:
        raise ValueError("Expected distinct results for every revision")
    return dict(Counter(dirs)), digest(keys), sum(evaluated)


def trial(key):
    flags, _ = settings(key)
    cmd = [sys.executable, "-m", "pcbphys.feedback.stream", str(BASE), *flags, "--stats"]
    data = inputs(key)
    lines = [json.dumps(row, separators=(",", ":")).encode() + b"\n" for row in data]
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    samples, replies = [], []
    started = perf_counter_ns()
    with subprocess.Popen(
        cmd, cwd=ROOT, env=env, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    ) as proc:
        guard = Timer(900, proc.kill)
        guard.start()
        try:
            for i, packet in enumerate(lines):
                before = perf_counter_ns()
                proc.stdin.write(packet)
                proc.stdin.flush()
                answer = proc.stdout.readline()
                end = perf_counter_ns()
                pair = checked(decode(answer), data[i])
                if i == 0:
                    first = (end - started) * 1e-6
                    if pair[0] != "abstain":
                        raise ValueError("Self-comparison must not score")
                else:
                    samples.append((end - before) * 1e-6)
                    replies.append(pair)
            proc.stdin.close()
            counts, checksum, evaluated = labels(replies)
            refusals = counts.get("abstain", 0)
            if (
                proc.wait(timeout=10) != 3
                or proc.stdout.read()
                or decode(proc.stderr.read())
                != {"ok": COUNT - refusals, "abstain": refusals + 1, "invalid": 0, "total": COUNT + 1}
            ):
                raise RuntimeError("Missing or unexpected resident reply")
        finally:
            guard.cancel()
            if proc.poll() is None:
                proc.kill()
                proc.wait(timeout=10)
    return {
        "first_response_ms": first,
        "samples_ms": samples,
        "counts": counts,
        "evaluated": evaluated,
        "inputs_sha256": digest(data),
        "results_sha256": checksum,
        "median_ms": float(np.median(samples)),
        "p95_ms": float(np.percentile(samples, 95)),
    }


def benchmark():
    records = {k: trial(k) for k in GROUPS}
    return signed(
        {
            "format": "pcbphys.feedback.stream.timing/1",
            "hardware_validation": "not_established",
            "script_sha256": sha(Path(__file__)),
            "code_sha256": code_hash(),
            "count": COUNT,
            "base_sha256": sha(BASE),
            "load_sha256": sha(LOAD),
            "measurements": records,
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
            "scope": "Local sequential pipe round trips, from sending a UTF-8 JSONL request to receiving the full response line. Each group starts a fresh process. Time to first reply includes Python startup, baseline preparation and self-comparison. Other samples are distinct revisions including refusals. Move reuses sections. Each gap is new. All RC series use the same fixed uncertain receiver. Explicit 50 and 80 mm lines, 61 frequency samples. No client-side encoding or decoding. If the fixed baseline is unresolved, evaluated=0 and times cover only an early refusal, not the candidate solve. The last group explicitly doubles section resolution, keeping all thresholds.",
        }
    )


def audit(data):
    if (
        data["format"] != "pcbphys.feedback.stream.timing/1"
        or data["result_sha256"] != digest({k: v for k, v in data.items() if k != "result_sha256"})
        or data["code_sha256"] != code_hash()
        or data["script_sha256"] != sha(Path(__file__))
        or data["base_sha256"] != sha(BASE)
        or data["load_sha256"] != sha(LOAD)
        or data["count"] != COUNT
        or set(data["measurements"]) != set(GROUPS)
    ):
        raise ValueError("Stale proposal timings")
    results = {}
    for key, row in data["measurements"].items():
        _, opts = settings(key)
        engine = CandidateStudy(read(BASE), **opts)
        items = inputs(key)
        replies = [checked(engine.evaluate(req), req) for req in items]
        counts, checksum, evaluated = labels(replies[1:])
        samples = row["samples_ms"]
        if (
            replies[0][0] != "abstain"
            or evaluated != row["evaluated"]
            or evaluated != (0 if key == "gap_rc_film" else COUNT)
            or counts != row["counts"]
            or checksum != row["results_sha256"]
            or digest(items) != row["inputs_sha256"]
            or len(samples) != COUNT
            or min(samples) <= 0
            or row["first_response_ms"] <= 0
            or np.median(samples) != row["median_ms"]
            or np.percentile(samples, 95) != row["p95_ms"]
        ):
            raise ValueError("Changing proposal answers or timings disagree")
        results[key] = {
            k: row[k] for k in ("counts", "evaluated", "first_response_ms", "median_ms", "p95_ms")
        }
    return results
