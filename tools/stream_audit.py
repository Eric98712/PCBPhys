"""Replay mixed evaluation examples and verify timing inputs, units and cache accounting."""

from __future__ import annotations

import math
from bisect import bisect_left
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from statistics import median

from benchmarks import stream_throughput as bench
from benchmarks import stream_windows as windows
from jsonschema import Draft202012Validator

from pcbphys import __version__
from pcbphys.contract import decode, digest
from pcbphys.stream import Evaluator, Request, result_schema, stream_code_hash
from pcbphys.stream.__main__ import run
from tools.stream_replay import EXPECTED, OUT, ROOT, render


def require(condition, label):
    if not condition:
        raise ValueError("Stream evidence check failed: " + label)


def _same(a, b, where):
    if isinstance(a, dict):
        require(a.keys() == b.keys(), where + " fields")
        for key, value in a.items():
            _same(value, b[key], where + "." + key)
    elif isinstance(a, list):
        require(len(a) == len(b), where + " length")
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            _same(x, y, where + "." + str(i))
    elif isinstance(a, float):
        require(math.isclose(a, b, rel_tol=1e-7, abs_tol=2e-10), where + " replay")
    else:
        require(a == b, where + " value")


def _payload(row):
    # Solver settings and board identity must match. Installed library versions can differ.
    return {
        **{k: v for k, v in row.items() if k not in {"provenance", "evaluation_sha256"}},
        "provenance": {
            k: row["provenance"][k]
            for k in (
                "code_sha256",
                "input_sha256",
                "board_sha256",
                "local_check_hz",
                "sampling_windows",
                "version",
            )
        },
    }


def _validate_contract(kind, current, rows):
    saved = decode((ROOT / f"docs/stream.{kind}.schema.json").read_bytes())
    require(saved == current, "stale " + kind + " schema")
    Draft202012Validator.check_schema(saved)
    validator = Draft202012Validator(saved)
    for row in rows:
        validator.validate(row)


def _demo(source, blob, code):
    submitted = [decode(s) for s in source.splitlines()]
    rows = [decode(s) for s in blob.splitlines()]
    _validate_contract("request", Request.model_json_schema(), submitted)
    _validate_contract("result", result_schema(), rows)
    output = BytesIO()
    stats = run(BytesIO(source), output, Evaluator(bench.EX))
    require(stats == EXPECTED, "demo mix")
    require(len(rows) == len(submitted) == stats["total"], "row count")
    for request, row, new in zip(submitted, rows, output.getvalue().splitlines(), strict=True):
        name = request["id"]
        identity = {k: v for k, v in row.items() if k not in {"id", "evaluation_sha256"}}
        require(digest(identity) == row["evaluation_sha256"] and row["id"] == name, "digest " + name)
        provenance = row["provenance"]
        require(
            provenance["code_sha256"] == code and provenance["version"] == __version__, "solver identity"
        )
        _same(_payload(row), _payload(decode(new)), name)
    require(rows[5]["evaluation_sha256"] == rows[8]["evaluation_sha256"], "repeated result")
    gap = rows[4]
    local = gap["local_diagnostic"]
    require(
        gap["status"] == "abstain"
        and gap["metrics"] is None
        and gap["quality"]["reasons"] == ["reference_gap"]
        and gap["quality"]["coordinates_mm"] == [125, 76]
        and local["metrics"] == rows[5]["metrics"]
        and local["board_sha256"] == gap["provenance"]["board_sha256"]
        and local["supplementary_only"],
        "diagnosis does not override SI refusal",
    )
    require(rows[7]["quality"]["reasons"] == ["no_return_conductor"], "missing return")
    return stats


def _stats(data, mode, source, expected):
    entry = data[mode]
    require(entry["input_sha256"] == sha256(source).hexdigest(), mode + " source")
    require(entry["input_bytes"] == len(source) and entry["output_bytes"] > 0, mode + " size")
    durations = entry["per_pass_ms"]
    require(entry["repetitions"] == len(durations) == bench.REPEATS, mode + " passes")
    require(all(math.isfinite(val) and val > 0 for val in durations), mode + " duration")
    require(entry["cache_size"] == (0 if mode == "distinct" else 64), mode + " cache")
    require(entry["counts"] == expected, mode + " counts")
    require(entry["waveform_hits"] == (127 if mode == "phase" else 0), mode + " waveform reuse")
    for field, value in bench.summary(durations).items():
        require(entry[field] == value, mode + " " + field)
    total = expected["total"]
    require(entry["median_per_request_ms"] == median(durations) / total, mode + " per row")
    require(entry["rows_per_second_at_median"] == total * 1000 / median(durations), mode + " throughput")
    return entry


def _timing(data, code, source, blob):
    require(data["format"] == "pcbphys.stream.throughput/1", "timing format")
    require(data["code_sha256"] == code, "timing source")
    require(
        data["result_sha256"] == digest({k: v for k, v in data.items() if k != "result_sha256"}),
        "timing digest",
    )
    require(
        data["script_sha256"] == sha256(Path(bench.__file__).read_bytes()).hexdigest(), "timing script"
    )
    geometry = ROOT / "benchmarks/loop_throughput.py"
    require(
        data["geometry_script_sha256"] == sha256(geometry.read_bytes()).hexdigest(), "geometry generator"
    )
    for mode in ("first_pass", "hot"):
        stats = (
            EXPECTED
            if mode == "first_pass"
            else {**EXPECTED, "cache_hits": EXPECTED["total"], "cache_misses": 0}
        )
        entry = _stats(data, mode, source, stats)
        require(
            entry["output_bytes"] == len(blob) and entry["output_sha256"] == sha256(blob).hexdigest(),
            mode + " results",
        )

    variants = bench.candidates()
    n = len(bench.GROUPS) * bench.N
    expected = {"total": n, "ok": n, "abstain": 0, "invalid": 0, "cache_hits": 0, "cache_misses": n}
    distinct = _stats(data, "distinct", variants, expected)
    times = distinct["row_ms"]
    require(len(times) == bench.REPEATS, "distinct passes")
    for vector, elapsed in zip(times, distinct["per_pass_ms"], strict=True):
        require(len(vector) == n and min(vector) > 0 and sum(vector) <= elapsed + 1e-8, "row clocks")
    for i, label in enumerate(bench.GROUPS):
        values = [t for vector in times for t in vector[i :: len(bench.GROUPS)]]
        require(distinct["families"][label] == bench.summary(values), "family timing " + label)
    sink = BytesIO()
    require(run(BytesIO(variants), sink, Evaluator(cache_size=0)) == expected, "distinct replay")
    _same(distinct["readings"], bench.readings(sink.getvalue()), "variant metrics")
    phase = bench.phase_scan()
    expected = {
        "total": 128,
        "ok": 128,
        "invalid": 0,
        "abstain": 0,
        "cache_hits": 0,
        "cache_misses": 128,
    }
    scan = _stats(data, "phase", phase, expected)
    require(
        len(scan["first_row_ms"]) == bench.REPEATS and len(scan["readings_v"]) == 128,
        "time window scan length",
    )
    require(
        all(0 < ms < total for ms, total in zip(scan["first_row_ms"], scan["per_pass_ms"], strict=True)),
        "time window timings",
    )
    later = scan["later_rows_ms"]
    require(0 < later["min_ms"] <= later["median_ms"] <= later["max_ms"], "time window reuse statistics")
    # Independently read the saved SI waveform. No streaming or response caches on this path.
    report = decode((ROOT / "artifacts/si/sampling.json").read_bytes())
    t = report["time"]["time_ps"]
    v = report["time"]["loaded_victim"]["far_v"]
    for req, value in zip(phase.splitlines(), scan["readings_v"], strict=True):
        win = decode(req)["sampling_windows"][0]
        a, b = win["start_ps"], win["stop_ps"]
        expect = max(abs(y) for x, y in zip(t, v, strict=True) if a <= x <= b)
        for x in (a, b):
            i = bisect_left(t, x)
            voltage = v[i - 1] + (v[i] - v[i - 1]) * (x - t[i - 1]) / (t[i] - t[i - 1])
            expect = max(expect, abs(voltage))
        _same(expect, value, "time window physical metric")
    return n


def _sampling():
    source = windows.native.DATA.read_bytes()
    blob = (OUT / "windows.jsonl").read_bytes()
    stored = decode((OUT / "windows.json").read_bytes())
    submitted = [decode(s) for s in source.splitlines()]
    rows = [decode(s) for s in blob.splitlines()]
    _validate_contract("request", Request.model_json_schema(), submitted)
    _validate_contract("result", result_schema(), rows)
    for row, replayed in zip(rows, windows.stream_rows().splitlines(), strict=True):
        _same(_payload(row), _payload(decode(replayed)), row["id"])
    data, curves = windows.evaluate(blob, display=True)
    require(
        stored["result_sha256"] == digest({k: v for k, v in stored.items() if k != "result_sha256"}),
        "window digest",
    )
    _same(
        {k: v for k, v in data.items() if k != "result_sha256"},
        {k: v for k, v in stored.items() if k != "result_sha256"},
        "spice recheck",
    )
    html = (OUT / "index.html").read_text(encoding="utf-8")
    # Compare numeric payloads with the same roundoff tolerance as other replays.
    start = "const db="
    end = ";\nconst $="
    layout, sep, tail = html.partition(start)
    raw, marker, footer = tail.partition(end)
    require(sep and marker, "missing viewer data")
    target = render(stored, curves)
    front, _, rest = target.partition(start)
    expected, _, finish = rest.partition(end)
    require(layout == front and footer == finish, "sampling HTML")
    _same(decode(raw), decode(expected), "sampling viewer")
    s = stored["summary"]
    require(
        s["matching_budget_count"] == s["windows"] == 24
        and s["max_abs_peak_difference_v"] < 6e-6
        and s["max_abs_mean_difference_v"] < 1e-5,
        "window budget and voltage comparisons",
    )
    return {"result_sha256": stored["result_sha256"], **s}


def audit_stream():
    code = stream_code_hash()
    source = bench.EXAMPLE.read_bytes()
    blob = (OUT / "examples.jsonl").read_bytes()
    stats = _demo(source, blob, code)
    timing = decode((OUT / "timing.json").read_bytes())
    n = _timing(timing, code, source, blob)
    return {
        "stream_code_sha256": code,
        "stream": {
            "demo": stats,
            "sampling": _sampling(),
            "examples_sha256": sha256(blob).hexdigest(),
            "timing_sha256": timing["result_sha256"],
            "distinct_geometries": n,
            "distinct_response_cache_hits": 0,
            "phase_waveform_hits": timing["phase"]["waveform_hits"],
        },
    }
