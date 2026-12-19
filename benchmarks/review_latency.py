"""Measure one full JSONL request/reply at a time on unchanged EasyEDA Pro boards."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
from collections import Counter
from contextlib import ExitStack, contextmanager
from pathlib import Path
from threading import Timer
from time import perf_counter_ns

import numpy as np

from pcbphys.contract import decode, digest
from pcbphys.jlceda import JlcTask

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/jlceda"
COUNT = 61
THREADS = dict.fromkeys(("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"), "1")


def packets(name):
    """Vary an analysis input and keep all board bytes fixed."""
    if name not in ("step", "plane", "slot"):
        raise ValueError(name)
    raw = (EX / f"{name}.jlc").read_bytes()
    for i in range(COUNT):
        if name == "slot":
            yield {"id": f"slot-{i}", "path": "slot.jlc"}
            continue
        task = decode(raw)
        analysis = task["analysis"]
        if name == "step":
            analysis["bitrate_bps"] = 4_000_000_000 + 25_000_000 * i
        else:
            c2 = next(r for r in analysis["shunts"] if r["id"] == "C2")
            c2["c_nf"] = 60 + 1.5 * i
        yield {"id": f"{name}-{i}", "task": task}


def _exchange(proc, request):
    t0 = perf_counter_ns()
    line = json.dumps(request, ensure_ascii=False, separators=(",", ":")).encode() + b"\n"
    proc.stdin.write(line)
    proc.stdin.flush()
    raw = proc.stdout.readline()
    if not raw:
        raise RuntimeError("Resident solver closed its output")
    result = decode(raw)
    elapsed_ms = (perf_counter_ns() - t0) / 1e6
    if result["id"] != request["id"] or result["result_sha256"] != digest(
        {k: v for k, v in result.items() if k != "result_sha256"}
    ):
        raise ValueError("Unmatched response ID or digest")
    if "task" in request:
        job = JlcTask.model_validate(request["task"])
        if result["source"]["request_sha256"] != digest(job.model_dump()):
            raise ValueError("Solver did not use this request")
    return result, elapsed_ms


@contextmanager
def _start(native, eye_native=None):
    cmd = [sys.executable, "-m", "pcbphys.review", "--root", str(EX)]
    if native is not None:
        cmd.extend(("--native", str(native.resolve(strict=True))))
    if eye_native is not None:
        cmd.extend(("--eye-native", str(eye_native.resolve(strict=True))))
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"), **THREADS)
    with subprocess.Popen(
        cmd, cwd=ROOT, env=env, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    ) as proc:
        guard = Timer(180, proc.kill)
        guard.start()
        try:
            yield proc
            proc.stdin.close()
            code = proc.wait(timeout=15)
            if code not in (0, 3):
                raise RuntimeError(f"Solver exited with {code}: {proc.stderr.read()[:500]!r}")
        finally:
            guard.cancel()
            if proc.poll() is None:
                proc.kill()


def _timing(times):
    return {
        "median_ms": float(np.median(times)),
        "p95_ms": float(np.percentile(times, 95)),
        "round_trips_ms": times,
    }


def _compare(a, b):
    def positions(row):
        return [
            (m["port"], m["pad_id"], m["at_mm"], m["drive_pad_id"], m["drive_mm"])
            for m in row["markers"]
        ]

    if a["verdict"] != b["verdict"] or positions(a) != positions(b):
        raise ValueError("Native and default thresholds or locations differed")
    if a["source"]["task_sha256"] != b["source"]["task_sha256"]:
        raise ValueError("Native and default task digests differed")
    delta = []
    for p, q in zip(a["metrics"]["probes"], b["metrics"]["probes"], strict=True):
        if (p["id"], p["verdict"]) != (q["id"], q["verdict"]):
            raise ValueError("Probe mismatch")
        np.testing.assert_allclose(
            [p["peak_mohm"], p["worst_ratio"]], [q["peak_mohm"], q["worst_ratio"]], rtol=1e-8
        )
        delta.append(abs(p["peak_mohm"] - q["peak_mohm"]))
    return max(delta)


def _compare_eye(a, b):
    for key in ("status", "verdict", "reasons"):
        if a[key] != b[key]:
            raise ValueError(f"Eye {key} mismatch")
    for key in ("input_sha256", "route_sha256", "board_sha256", "request_sha256"):
        if a["source"][key] != b["source"][key]:
            raise ValueError(f"Eye {key} mismatch")
    p, q = a["metrics"], b["metrics"]
    if p["observation"] != q["observation"] or p["mode"] != q["mode"]:
        raise ValueError("Eye observation mismatch")
    for x, y in zip(p["checks"], q["checks"], strict=True):
        for key in ("metric", "relation", "limit", "verdict", "section"):
            if x[key] != y[key]:
                raise ValueError(f"Eye limit {key} mismatch")
        np.testing.assert_allclose(
            [x[k] for k in ("value", "change", "margin")],
            [y[k] for k in ("value", "change", "margin")],
            rtol=0,
            atol=1e-10,
        )
    for x, y in zip(a["markers"], b["markers"], strict=True):
        for key in ("kind", "metrics", "section", "port", "locations", "offset_mm", "length_mm"):
            if x.get(key) != y.get(key):
                raise ValueError(f"Eye marker {key} mismatch")
    keys = ("height_v", "width_ui", "sample_margin_v")
    np.testing.assert_allclose([p[k] for k in keys], [q[k] for k in keys], rtol=0, atol=1e-10)
    return [abs(p[k] - q[k]) for k in keys]


def _case(name, processes):
    tasks = list(packets(name))
    for proc in processes.values():
        for key in (0, COUNT // 2, COUNT - 1):
            _exchange(proc, tasks[key])
    times = {k: [] for k in processes}
    results = []
    max_delta = 0.0
    eye_delta = []
    for i, packet in enumerate(tasks):
        responses = {}
        for key in list(processes)[:: -1 if i % 2 else 1]:
            answer, ms = _exchange(processes[key], packet)
            if answer["status"] != ("abstain" if name == "slot" else "ok"):
                raise ValueError(f"Unexpected verdict for {packet['id']}")
            if name == "slot" and (
                answer["metrics"] is not None or answer["reasons"] != ["reference_gap"]
            ):
                raise ValueError("Expected explicit model exclusion")
            times[key].append(ms)
            responses[key] = answer
        if name == "step" and "native" in responses:
            eye_delta.append(_compare_eye(responses["numpy"], responses["native"]))
        elif "native" in responses:
            max_delta = max(max_delta, _compare(responses["numpy"], responses["native"]))
        results.append(responses["numpy"])
    source = results[0]["source"]
    boards = {r["source"]["board_sha256"] for r in results}
    distinct = len({r["source"]["request_sha256"] for r in results})
    if len(boards) != 1 or distinct != (1 if name == "slot" else COUNT):
        raise ValueError("Unexpected geometry or scenario reuse")
    item = {
        "requests_sha256": digest(tasks),
        "board_sha256": source["board_sha256"],
        "project_sha256": source["project_sha256"],
        "distinct_scenarios": distinct,
        "solver_sha256": source.get("code_sha256"),
        "adapter_sha256": source["adapter_sha256"],
        "review_sha256": source["review_code_sha256"],
        "verdict_counts": dict(Counter(r["verdict"] for r in results)),
        "numpy": _timing(times["numpy"]),
    }
    if "native" in times:
        item["native"] = _timing(times["native"])
        item["backend"] = responses["native"]["source"]["backend"]
        item["speedup"] = item["numpy"]["median_ms"] / item["native"]["median_ms"]
        if name == "step":
            item["max_eye_delta"] = dict(
                zip(
                    ("height_v", "width_ui", "sample_margin_v"),
                    np.max(eye_delta, axis=0).tolist(),
                    strict=True,
                )
            )
            item["matched_checks"] = sum(len(r["metrics"]["checks"]) for r in results)
            item["matched_markers"] = sum(len(r["markers"]) for r in results)
        else:
            item["frequency_backend"] = responses["native"]["quality"].get(
                "frequency_backend", "python_with_native_blocks"
            )
            item["max_peak_delta_mohm"] = max_delta
    return item


def run(native=None, eye_native=None):
    with ExitStack() as stack:
        numpy = stack.enter_context(_start(None))
        pair = {"numpy": numpy}
        if native is not None or eye_native is not None:
            pair["native"] = stack.enter_context(_start(native, eye_native))
        cases = {
            "step": _case("step", pair if eye_native is not None else {"numpy": numpy}),
            "slot": _case("slot", {"numpy": numpy}),
            "plane": _case("plane", pair if native is not None else {"numpy": numpy}),
        }
    result = {
        "format": "pcbphys.review.latency/1",
        "system": platform.system(),
        "machine": platform.machine(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "threads": THREADS,
        "method": "One in-flight UTF-8 line. Includes client JSON encoding/decoding, pipes, board reads, solver and server JSON. Three warm-ups per group. Alternating paired trials when a native library is provided.",
        "scope": "Unchanged synthetic boards. Excludes process start and first geometry build. No design edits, native format validation or rendering.",
        "benchmark_sha256": hashlib.sha256(
            Path(__file__).read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest(),
        "cases": cases,
    }
    result["result_sha256"] = digest(result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, help="Optional trusted local PDN library")
    parser.add_argument("--eye-native", type=Path, help="Optional trusted local SI library")
    parser.add_argument("--out", type=Path, help="New detached JSON file, defaults to stdout")
    args = parser.parse_args()
    out = args.out
    if out:
        if out.suffix.lower() != ".json" or out.exists() or out.resolve().is_relative_to(EX.resolve()):
            parser.error("Choose a new JSON file outside the source project")
        out.parent.mkdir(parents=True, exist_ok=True)
    text = (
        json.dumps(run(args.native, args.eye_native), ensure_ascii=False, indent=2, allow_nan=False)
        + "\n"
    )
    if out:
        with out.open("x", encoding="utf-8", newline="\n") as f:
            f.write(text)
    else:
        print(text, end="")
