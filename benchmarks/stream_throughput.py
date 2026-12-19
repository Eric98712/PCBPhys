"""Time the actual streaming loop in memory. Never substitute cache hits for new layouts."""

from __future__ import annotations

import os
import platform
from hashlib import sha256
from io import BytesIO
from itertools import pairwise
from pathlib import Path
from statistics import median
from time import perf_counter_ns

from benchmarks.loop_throughput import jobs as loop_jobs
from pcbphys.contract import decode, digest
from pcbphys.loops.evaluate import clear_cache
from pcbphys.si.analysis import _cached
from pcbphys.stream import Evaluator, _serialize, stream_code_hash
from pcbphys.stream.__main__ import run

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
EXAMPLE = EX / "evaluations.jsonl"
GROUPS = ("dc_strip", "si_sampling", "slot", "via")
N = 8
REPEATS = 7


def candidates():
    """Interleave four different geometry families. Every task has a distinct layout."""
    slots, vias = (loop_jobs(kind, N) for kind in ("slot", "via"))
    requests = []
    for i in range(N):
        length = 18.0 + i * 0.5
        dc = decode((EX / "strip.json").read_bytes())
        for point in dc["copper"][0]["outline_mm"]:
            if point[0] != 0:
                point[0] = length
        for point in dc["contacts"][1]["edge_mm"]:
            point[0] = length
        dc["probes"][1]["at_mm"][0] = length - 3
        dc["name"] = "Variable length DC strip"

        si = decode((EX / "si/sampling.json").read_bytes())
        si.pop("kicad")
        si["segments"] = [{"length_mm": 50.0, "width_mm": 0.4, "gap_mm": round(0.30 + i * 0.06, 4)}]
        for label, task in zip(GROUPS, [dc, si, slots[i], vias[i]], strict=True):
            requests.append({"id": f"{label}-{i}", "task": task})
    geometry = [
        next(r["task"][k] for k in ("copper", "segments", "geometry") if k in r["task"])
        for r in requests
    ]
    if len({digest(g) for g in geometry}) != len(requests):
        raise ValueError("Candidate layouts must be distinct")
    return b"".join(_serialize(item) + b"\n" for item in requests)


def phase_scan():
    """One fixed circuit, 128 distinct time intervals and no repeated responses."""
    return b"".join(
        _serialize(
            {
                "id": f"phase-{i}",
                "path": "si/sampling.json",
                "sampling_windows": [
                    {
                        "id": "phase",
                        "port": "far",
                        "start_ps": 150 + 20 * i,
                        "stop_ps": 250 + 20 * i,
                        "limit_v": 1e-3,
                    }
                ],
            }
        )
        + b"\n"
        for i in range(128)
    )


def readings(blob):
    """Record a physically interpretable quantity from each different, accepted design."""
    series = {}
    for line in blob.splitlines():
        r = decode(line)
        if r["status"] != "ok":
            raise ArithmeticError((r["id"], r["quality"]))
        m = r["metrics"]
        if r["family"] == "dc":
            field, value = "drive_resistance_ohm", m["z_ohm"][0][0]
        elif r["family"] == "si":
            field, value = "loaded_far_peak_v", m["loaded_far_peak_v"]
        else:
            field, value = m["quantity"], m["value_nh"]
        if r["id"] in series:
            raise ValueError("Duplicate benchmark identifier")
        series[r["id"]] = {field: value}
    return series


class TimedSink(BytesIO):
    def __init__(self):
        super().__init__()
        self.instants = []

    def flush(self):
        super().flush()
        self.instants.append(perf_counter_ns())


def summary(durations):
    return {
        "min_ms": min(durations),
        "median_ms": median(durations),
        "max_ms": max(durations),
    }


def measure(blob, mode, repeats=REPEATS):
    if mode not in ("first_pass", "hot", "distinct", "phase"):
        raise ValueError(mode)
    hot = mode == "hot"
    distinct = mode == "distinct"
    phase = mode == "phase"
    count = len(blob.splitlines())
    timings, samples = [], []
    ref = None
    if hot:
        engine = Evaluator(EX)
        target = BytesIO()
        run(BytesIO(blob), target, engine)
        ref = target.getvalue()
    for _ in range(repeats):
        if not hot:
            clear_cache()
            _cached.cache_clear()
            engine = Evaluator(cache_size=0) if distinct else Evaluator(EX)
        source, sink = BytesIO(blob), TimedSink()
        initial = engine.waveform_hits
        start = perf_counter_ns()
        stats = run(source, sink, engine)
        timings.append((perf_counter_ns() - start) / 1e6)
        ticks = [start, *sink.instants]
        elapsed = [(b - a) / 1e6 for a, b in pairwise(ticks)]
        samples.append(elapsed)
        if len(elapsed) != count or stats["invalid"] or ((distinct or phase) and stats["ok"] != count):
            raise ArithmeticError(f"Unexpected results {stats}")
        if stats["cache_hits"] != (count if hot else 0 if distinct or phase else 1):
            raise ArithmeticError(f"Cache mix changed {stats}")
        reused = engine.waveform_hits - initial
        if reused != (count - 1 if phase else 0):
            raise ArithmeticError("Unexpected waveform reuse count")
        if ref is not None and ref != sink.getvalue():
            raise ArithmeticError("Repeated or cached evaluation changed a result")
        ref = sink.getvalue()
    result = {
        **summary(timings),
        "repetitions": repeats,
        "per_pass_ms": timings,
        "median_per_request_ms": median(timings) / count,
        "rows_per_second_at_median": count * 1000 / median(timings),
        "input_sha256": sha256(blob).hexdigest(),
        "output_sha256": sha256(ref).hexdigest(),
        "input_bytes": len(blob),
        "output_bytes": len(ref),
        "counts": stats,
        "cache_size": engine.cache_size,
        "waveform_hits": reused,
    }
    if phase:
        rows = [decode(line) for line in ref.splitlines()]
        result["readings_v"] = [r["sampling"]["readings"][0]["worst_abs_v"] for r in rows]
        result["first_row_ms"] = [row[0] for row in samples]
        result["later_rows_ms"] = summary([v for row in samples for v in row[1:]])
        if len({r["evaluation_sha256"] for r in rows}) != count:
            raise ArithmeticError("Distinct timing windows must produce distinct reports")
    if distinct:
        result["readings"] = readings(ref)
        result["row_ms"] = samples
        result["families"] = {
            label: summary([t for group in samples for t in group[i :: len(GROUPS)]])
            for i, label in enumerate(GROUPS)
        }
    return result


def benchmark():
    demo = EXAMPLE.read_bytes()
    data = {
        "format": "pcbphys.stream.throughput/1",
        "code_sha256": stream_code_hash(),
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "geometry_script_sha256": sha256(
            Path(__file__).with_name("loop_throughput.py").read_bytes()
        ).hexdigest(),
        "python": platform.python_version(),
        "processor": platform.processor(),
        "thread_limits": {
            key: os.getenv(key) for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")
        },
        "scope": (
            "Warm process, in-memory UTF-8 JSONL through flush. Includes path IO and board hashing "
            "when files are selected. Excludes engine construction, process startup and OS pipe IO. "
            "First pass clears field caches before each pass, one repeated row within the pass. "
            "Hot preloads the same inputs. Distinct disables response caching, clears field caches "
            "before each pass and allows internal reuse within each pass. Phase changes the requested "
            "window each time, including one fresh solve and 127 waveform reuses per pass."
        ),
    }
    for mode, inputs in (
        ("first_pass", demo),
        ("hot", demo),
        ("distinct", candidates()),
        ("phase", phase_scan()),
    ):
        data[mode] = measure(inputs, mode)
        print(mode, data[mode]["median_per_request_ms"], "ms / row", flush=True)
    if data["first_pass"]["output_sha256"] != data["hot"]["output_sha256"]:
        raise ArithmeticError("Warm stream did not reproduce the first pass")
    return {**data, "result_sha256": digest(data)}
