"""Replay the read-only examples and bind the offline inspector to the source and numeric checks."""

from __future__ import annotations

from hashlib import sha256
from math import isclose
from pathlib import Path

from benchmarks import pdn_standalone, review_latency

from pcbphys.contract import decode, digest
from pcbphys.eye.analysis import eye_code_hash
from pcbphys.jlceda import _code_hash as jlceda_code_hash
from pcbphys.pdn.analysis import _code_hash as pdn_code_hash
from pcbphys.review import code_hash, json_for_html
from tools import review_demo

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts"


def _require(ok, label):
    if not ok:
        raise ValueError(f"Review evidence mismatch: {label}")


def _checked(doc):
    _require(
        digest({k: v for k, v in doc.items() if k != "result_sha256"}) == doc["result_sha256"],
        doc["format"],
    )
    return doc


def _source(path):
    return sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _page(path, stats):
    page = path.read_bytes()
    _require(sha256(page).hexdigest() == stats["index_sha256"], "HTML bytes")
    template = review_demo.TEMPLATE.read_text(encoding="utf-8")
    before, after = template.split("__REVIEW_DATA__")
    text = page.decode("utf-8")
    _require(text.startswith(before) and text.endswith(after), "inspector template")
    data = decode(text[len(before) : len(text) - len(after)])
    _require(template.replace("__REVIEW_DATA__", json_for_html(data)) == text, "embedded JSON")
    return data


def _replay(folder, stats):
    # Only the archived run calls the optional EDA checker. No installed native
    # applications are required to replay the actual boards, eyes and curves.
    saved = _page(folder / "index.html", stats)
    expected, raw_rows, replay_page = review_demo.collect()
    generated = decode(
        replay_page.split(b'<script type="application/json" id="data">', 1)[1].split(b"</script>", 1)[0]
    )
    for key in ("board_bytes_unchanged", "mixed_reviews", "template_sha256", "generator_sha256"):
        _require(stats[key] == expected[key], key)
    _require(saved["native_format"] == stats["native_format"], "native format record")
    _require(set(saved["cases"]) == set(stats["cases"]) == set(review_demo.CASES), "case set")
    for name, case in stats["cases"].items():
        native = stats["native_format"]["checks"][name]
        _require(native["ok"] and native["summary"]["error"] == native["summary"]["warning"] == 0, name)
        data = saved["cases"][name]
        _require(case == {k: v for k, v in data.items() if k not in {"drawing", "eye"}}, name)
        actual = expected["cases"][name]
        drawing = generated["cases"][name]
        _require(drawing["drawing"] == data["drawing"], f"{name} drawing")
        for key in ("name", "board", "status", "verdict"):
            _require(actual[key] == case[key], f"{name} {key}")
        if "metrics" in case:
            for k in ("height_v", "width_ui"):
                _require(isclose(actual["metrics"][k], case["metrics"][k], abs_tol=1e-7), f"{name} {k}")
            _require(len(data["eye"]["mv"]) == 127 * 128, "display period")
            _require(data["eye"]["bits"] == drawing["eye"]["bits"], "eye sequence")
            _require(
                max(abs(u - v) for u, v in zip(data["eye"]["mv"], drawing["eye"]["mv"], strict=True))
                < 0.002,
                "displayed eye voltage",
            )
        if name == "slot":
            _require(case["reason"] == "reference_gap" and "eye" not in data, "reference gap")
    variants = stats["fixed_layout_variants"]
    _require(len(variants) == len(saved["variants"]) == 9, "component scenarios")
    for a, b, c in zip(variants, saved["variants"], expected["fixed_layout_variants"], strict=True):
        _require(a["task_sha256"] == b["task_sha256"] == c["task_sha256"], "same scenario input")
        _require(a["markers"] == b["markers"], "PDN marker positions")
        for p, q, fresh in zip(a["probes"], b["probes"], c["probes"], strict=True):
            _require(p == {k: v for k, v in q.items() if k != "curve_mohm"}, "PDN inspector probe")
            _require(len(b["frequency_hz"]) == len(q["curve_mohm"]), "PDN data shape")
            _require(isclose(max(q["curve_mohm"]), p["peak_mohm"], abs_tol=1e-7), "PDN plotted peak")
            for field in ("band_verdict", "at_13mhz_verdict", "observe"):
                _require(p[field] == fresh[field], f"PDN {field}")
            for field in ("peak_mohm", "at_13mhz_mohm", "worst_ratio"):
                _require(isclose(p[field], fresh[field], rel_tol=1e-6), f"PDN {field}")
    rows = (folder / "review.jsonl").read_bytes()
    _require(sha256(rows).hexdigest() == stats["batch_sha256"], "mixed JSONL")
    for line, fresh in zip(rows.splitlines(), raw_rows.splitlines(), strict=True):
        a, b = _checked(decode(line)), _checked(decode(fresh))
        for field in ("id", "status", "verdict", "family", "reasons"):
            _require(a[field] == b[field], f"review {field}")
        for key in (
            "review_code_sha256",
            "adapter_sha256",
            "code_sha256",
            "board_sha256",
            "task_sha256",
            "input_sha256",
        ):
            _require(a["source"].get(key) == b["source"].get(key), key)
        _require((a["status"] == "ok") == (a["metrics"] is not None), "withheld metrics")


def _latency(doc, stats, timing):
    _require(doc["benchmark_sha256"] == _source(ROOT / "benchmarks/review_latency.py"), "latency script")
    for name, solver in (("step", eye_code_hash()), ("slot", None), ("plane", pdn_code_hash())):
        row = doc["cases"][name]
        for key in ("board_sha256", "project_sha256", "adapter_sha256"):
            _require(row[key] == stats["cases"][name]["board"][key], f"timing {name} {key}")
        _require(row["review_sha256"] == code_hash() and row["solver_sha256"] == solver, "timed source")
        _require(row["requests_sha256"] == digest(list(review_latency.packets(name))), "timed packets")
        _require(sum(row["verdict_counts"].values()) == review_latency.COUNT, "review count")
        for backend in ("numpy", "native") if name == "plane" else ("numpy",):
            t = row[backend]
            ms = t["round_trips_ms"]
            _require(len(ms) == review_latency.COUNT and min(ms) > 0, "round trip times")
            fresh = review_latency._timing(ms)
            _require(all(isclose(t[k], fresh[k]) for k in ("median_ms", "p95_ms")), "timing summary")
    plane = doc["cases"]["plane"]
    _require(plane["backend"] == timing["native"], "same PDN library")
    _require(plane["max_peak_delta_mohm"] < 1e-7, "AI feedback peak difference")
    _require(
        isclose(plane["speedup"], plane["numpy"]["median_ms"] / plane["native"]["median_ms"]),
        "AI speedup",
    )


def audit_review():
    def record(name):
        return _checked(decode((OUT / name).read_bytes()))

    stats = record("review/results.json")
    _replay(OUT / "review", stats)
    eye = record("eye/reference.json")
    pdn = record("pdn/reference.json")
    timing = record("pdn/backend.json")
    standalone = record("pdn/standalone.json")
    _require(standalone["source_sha256"] == pdn_standalone.sources(), "standalone plane API")
    _require(standalone["code_sha256"] == pdn_code_hash(), "standalone comparison")
    for entry in standalone["cases"].values():
        _require(entry["max_complex_difference_ohm"] < 1e-10, "C++ matrix comparison")
        _require(sum(entry["matched_limits"].values()) == entry["samples"], "C++ limits")
    latency = record("review/latency.json")
    _latency(latency, stats, timing)
    src = ROOT / "benchmarks/external"
    _require(eye["solver_code_sha256"] == eye_code_hash(), "eye sources")
    _require(eye["driver_sha256"] == _source(src / "eye_spice.py"), "eye driver")
    _require(eye["engine_sha256"] == _source(src / "si_spice.py"), "circuit driver")
    _require(pdn["reference_source_sha256"] == _source(src / "pdn_reference.py"), "PDN driver")
    finest = []
    for case in pdn["finite_volume"]:
        _require(case["solver_code_sha256"] == pdn_code_hash(), "PDN sources")
        finest.append(case["levels"][-1]["solver_vs_mesh"])
    for file in ("native/pdn/pcbphys_pdn.h", "native/pdn/pcbphys_pdn.cpp", "benchmarks/pdn_backend.py"):
        _require(timing["source_sha256"][Path(file).name] == _source(ROOT / file), file)
    return {
        "eye_code_sha256": eye_code_hash(),
        "pdn_code_sha256": pdn_code_hash(),
        "jlceda_code_sha256": jlceda_code_hash(),
        "review_code_sha256": code_hash(),
        "review": {
            "demo_sha256": stats["result_sha256"],
            "mixed_reviews": stats["mixed_reviews"],
            "fixed_layout_variants": len(stats["fixed_layout_variants"]),
            "board_bytes_unchanged": stats["board_bytes_unchanged"],
            "archived_format_checks": len(stats["native_format"]["checks"]),
            "eye_cases": len(eye["cases"]),
            "eye_finest_max_waveform_difference_v": max(
                v["levels"][-1]["max_abs_difference_v"] for v in eye["cases"].values()
            ),
            "pdn_grid_elements": sum(r["samples"] for r in finest),
            "pdn_grid_max_relative_complex_difference": max(
                r["max_relative_complex_difference"] for r in finest
            ),
            "pdn_ngspice_decks": pdn["ngspice"]["decks"],
            "native_benchmark_sha256": timing["result_sha256"],
            "standalone_sha256": standalone["result_sha256"],
            "standalone_matrix_entries": sum(v["entries"] for v in standalone["cases"].values()),
            "latency_sha256": latency["result_sha256"],
            "native_max_difference_ohm": max(row["max_delta_ohm"] for row in timing["timing"]),
            "hardware_validation": "not_established",
        },
    }
