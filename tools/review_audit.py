"""Replay the read-only examples and bind the offline inspector to the source and numeric checks."""

from __future__ import annotations

from hashlib import sha256
from math import isclose
from pathlib import Path

from benchmarks import eye_native, pdn_adaptive, pdn_backend, pdn_standalone, review_latency
from benchmarks.external import eye_spice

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


def _latency(doc, stats, timing, channel):
    _require(doc["benchmark_sha256"] == _source(ROOT / "benchmarks/review_latency.py"), "latency script")
    for name, solver in (("step", eye_code_hash()), ("slot", None), ("plane", pdn_code_hash())):
        row = doc["cases"][name]
        for key in ("board_sha256", "project_sha256", "adapter_sha256"):
            _require(row[key] == stats["cases"][name]["board"][key], f"timing {name} {key}")
        _require(row["review_sha256"] == code_hash() and row["solver_sha256"] == solver, "timed source")
        _require(row["requests_sha256"] == digest(list(review_latency.packets(name))), "timed packets")
        _require(sum(row["verdict_counts"].values()) == review_latency.COUNT, "review count")
        for backend in ("numpy", "native") if name != "slot" else ("numpy",):
            t = row[backend]
            ms = t["round_trips_ms"]
            _require(len(ms) == review_latency.COUNT and min(ms) > 0, "round trip times")
            fresh = review_latency._timing(ms)
            _require(all(isclose(t[k], fresh[k]) for k in ("median_ms", "p95_ms")), "timing summary")
    step = doc["cases"]["step"]
    _require(step["backend"] == channel["native"], "same SI library")
    _require(step["matched_checks"] == 5 * review_latency.COUNT, "timed eye checks")
    _require(step["matched_markers"] == 2 * review_latency.COUNT, "timed eye coordinates")
    _require(max(step["max_eye_delta"].values()) < 1e-10, "timed eye metrics")
    _require(
        isclose(step["speedup"], step["numpy"]["median_ms"] / step["native"]["median_ms"]),
        "timed eye speedup",
    )
    plane = doc["cases"]["plane"]
    _require(plane["backend"] == timing["native"], "same PDN library")
    _require(plane["frequency_backend"] == "cpp17_adaptive_v1", "review adaptive solver")
    _require(plane["max_peak_delta_mohm"] < 1e-7, "AI feedback peak difference")
    _require(
        isclose(plane["speedup"], plane["numpy"]["median_ms"] / plane["native"]["median_ms"]),
        "AI speedup",
    )


def _native_eye(doc, reference, stats):
    _require(doc["native"].startswith("cpp17/si1:"), "SI C ABI")
    _require(doc["source_sha256"] == eye_native.sources(), "native channel sources")
    _require(doc["code_sha256"] == eye_code_hash(), "eye backend source")
    _require(doc["jlceda_sha256"] == jlceda_code_hash(), "eye adapter source")
    _require(doc["hardware_validation"] == "not_established", "native channel scope")
    cases = doc["cases"]
    _require(set(cases) == set(dict(eye_native.fixtures())), "native eye case set")
    for name, path in eye_native.fixtures():
        row = cases[name]
        _require(_source(path) == row["file_sha256"], name + " input")
        if name.startswith("jlceda/"):
            saved = stats["cases"][path.stem]
            _require(row["board_sha256"] == saved["board"]["board_sha256"], name + " board")
            _require(row["verdict"] == saved["verdict"], name + " decision")
        if path.stem in {"slot", "split", "buried-6-gap"}:
            _require(
                row["status"] == "abstain" and row["reason"] == "reference_gap" and "samples" not in row,
                name + " exclusion",
            )
            continue
        _require(row["status"] == "ok" and row["samples"] == 127 * 256, name + " samples")
        _require(
            row["ports"] in (2, 4)
            and row["matrix_entries"] == 3 * row["ports"] ** 2 * row["frequencies"],
            name + " matrix",
        )
        for key in ("complex_max_abs", "voltage_max_abs_v", "height_delta_v", "width_delta_ui"):
            _require(0 <= row[key] < 2e-11, name + " " + key)
        standalone = row["standalone"]
        _require(
            standalone["matrix_entries"] * 3 == row["matrix_entries"]
            and standalone["samples"] == row["samples"],
            name + " standalone size",
        )
        for key in (
            ("stdin", "builtin")
            if path.suffix == ".eye" and path.stem in eye_native.BUILTIN
            else ("stdin",)
        ):
            _require(max(standalone[key].values()) < 2e-11, name + " " + key)
    for field in ("matrix_entries", "samples", "checks", "markers"):
        _require(
            doc["totals"][field] == sum(v.get(field, 0) for v in cases.values()), "native total " + field
        )
    stress = doc["line_stress"]
    _require(
        stress["cases"] == 48
        and stress["matrix_entries"] == 31200
        and max(stress["max_abs"].values()) < 1e-9,
        "native ABCD",
    )
    _require([x["ohm"] for x in doc["pulse_echoes"]] == [32, 50, 95], "echo cases")
    for row in doc["pulse_echoes"]:
        _require(row["max_abs_v"] < min(row["tail_v"], 3e-8), "independent echo series")
    _require(doc["ngspice"]["library_sha256"] == reference["library_sha256"], "channel circuit library")
    for name in eye_spice.CASES:
        levels = doc["ngspice"]["cases"][name]
        eye_spice.check_levels(levels)
        ref = reference["cases"][name]
        row = cases["eye/" + name]
        _require(
            row["input_sha256"] == ref["task_sha256"] and row["board_sha256"] == ref["board_sha256"],
            name + " ngspice input",
        )
        for level, source in zip(levels, ref["levels"], strict=True):
            _require(
                level["netlist_sha256"] == source["netlist_sha256"]
                and level["ngspice"] == source["ngspice"],
                name + " netlist",
            )
            for k in ("max_abs_difference_v", "height_difference_v", "width_difference_ui"):
                _require(isclose(level[k], source[k], abs_tol=2e-11), name + " " + k)
    _require(tuple(t["case"] for t in doc["timing"]) == eye_native.TIMED, "channel timing cases")
    for row in doc["timing"]:
        for label in ("cold_summary", "warm_summary", "prepared"):
            t = row[label]
            rates = row["varying_rates_bps"]
            n = len(set(rates))
            if label == "cold_summary":
                n = min(21, n)
                _require(
                    len(set(t["rates_bps"])) == n and set(t["rates_bps"]) <= set(rates), "cold tasks"
                )
            for backend in ("python", "native"):
                values = t[backend + "_ms"]
                _require(len(values) == n and min(values) > 0, label + " samples")
                fresh = review_latency._timing(values)
                for field in ("median_ms", "p95_ms"):
                    _require(isclose(t[backend + "_" + field], fresh[field]), label + " " + field)
            _require(
                t["trials"] == n
                and min(t["python_median_ms"], t["native_median_ms"]) > 0
                and isclose(t["median_speedup"], t["python_median_ms"] / t["native_median_ms"]),
                label,
            )


def _adaptive(doc, timing):
    _require(doc["native"] == timing["native"], "same adaptive library")
    _require(doc["code_sha256"] == pdn_code_hash(), "adaptive comparison")
    _require(doc["source_sha256"] == pdn_adaptive.sources(), "adaptive native sources")
    rows = doc["cases"]
    for (name, job), row in zip(pdn_adaptive.fixtures(), rows, strict=True):
        _require(row["id"] == name and row["task_sha256"] == digest(job.model_dump(mode="json")), name)
        if name.startswith("exclude-"):
            _require(
                row["verdict"] == "inconclusive"
                and not row["markers"]
                and row["reason"] in ("thin_gap", "modal_budget"),
                name,
            )
            continue
        _require(row["matched_limits"] == row["points"][1] * len(job.probes), name + " grid")
        _require(row["probes"] == len(job.probes), name + " probes")
        _require(
            row["peak_or_ratio_relative_difference"] < (2e-5 if name.startswith("narrow-") else 2e-7),
            name + " peaks",
        )
        if name.startswith("stripe-"):
            exact = row["analytic"]
            _require(
                exact["samples"] == row["matched_limits"]
                and exact["max_relative_complex_difference"] < 1e-5,
                name + " analytic",
            )
        if name.startswith("narrow-"):
            _require(
                row["verdict"] == "fail" and isclose(row["peak_hz"], 6096536, rel_tol=1e-6), name + " LC"
            )
    _require(
        doc["matched_limits"] == sum(row.get("matched_limits", 0) for row in rows), "adaptive decisions"
    )
    _require(doc["matched_observations"] == sum(row["markers"] for row in rows), "adaptive markers")
    _require(doc["probes"] == sum(row["probes"] for row in rows), "adaptive probes")
    _require(
        doc["verdicts"]
        == {v: sum(row["verdict"] == v for row in rows) for v in ("pass", "fail", "inconclusive")},
        "adaptive verdicts",
    )


def audit_review():
    def record(name):
        return _checked(decode((OUT / name).read_bytes()))

    stats = record("review/results.json")
    _replay(OUT / "review", stats)
    eye = record("eye/reference.json")
    channel = record("eye/native.json")
    _native_eye(channel, eye, stats)
    pdn = record("pdn/reference.json")
    timing = record("pdn/backend.json")
    adaptive = record("pdn/adaptive.json")
    _adaptive(adaptive, timing)
    standalone = record("pdn/standalone.json")
    _require(standalone["source_sha256"] == pdn_standalone.sources(), "standalone plane API")
    _require(standalone["code_sha256"] == pdn_code_hash(), "standalone comparison")
    for entry in standalone["cases"].values():
        _require(entry["max_complex_difference_ohm"] < 1e-10, "C++ matrix comparison")
        _require(sum(entry["matched_limits"].values()) == entry["samples"], "C++ limits")
        grid = entry["adaptive"]
        _require(grid["entries"] == grid["frequencies"] * len(grid["probes"]), "adaptive CSV")
        for p in grid["probes"]:
            _require(
                sum(p["matched_limits"].values()) == grid["frequencies"]
                and p["max_complex_difference_ohm"] < 1e-10,
                "adaptive CSV decisions",
            )
    variants = standalone["cases"]["shared"]["variants"]["sense"]
    _require(len(variants) == 9 and all(v["verdict"] == "fail" for v in variants), "standalone variants")
    _require(
        [(v["c_nf"], v["l_nh"]) for v in variants if v["point_limit"] == "below"] == [(140, 1.2)],
        "standalone 13 MHz",
    )
    latency = record("review/latency.json")
    _latency(latency, stats, timing, channel)
    src = ROOT / "benchmarks/external"
    _require(eye["solver_code_sha256"] == eye_code_hash(), "eye sources")
    _require(eye["driver_sha256"] == _source(src / "eye_spice.py"), "eye driver")
    _require(eye["engine_sha256"] == _source(src / "si_spice.py"), "circuit driver")
    _require(pdn["reference_source_sha256"] == _source(src / "pdn_reference.py"), "PDN driver")
    finest = []
    for case in pdn["finite_volume"]:
        _require(case["solver_code_sha256"] == pdn_code_hash(), "PDN sources")
        finest.append(case["levels"][-1]["solver_vs_mesh"])
    _require(timing["source_sha256"] == pdn_backend.sources(), "native PDN benchmark sources")
    _require(timing["code_sha256"] == pdn_code_hash(), "native PDN timing")
    for row in timing["timing"]:
        _require(row["frequency_backend"] == "cpp17_adaptive_v1", "adaptive solver")
        for kind in ("adaptive_summary", "rebuild_summary"):
            t = row[kind]
            _require(
                t["trials"] == timing["trials"]
                and isclose(t["median_speedup"], t["numpy_median_ms"] / t["cpp_median_ms"])
                and isclose(t["speedup_over_block"], t["block_median_ms"] / t["cpp_median_ms"]),
                kind,
            )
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
            "native_eye_sha256": channel["result_sha256"],
            "native_eye_samples": channel["totals"]["samples"],
            "native_eye_matrix_entries": channel["totals"]["matrix_entries"],
            "native_eye_checks": channel["totals"]["checks"],
            "native_eye_markers": channel["totals"]["markers"],
            "native_eye_max_abs_v": max(
                c.get("voltage_max_abs_v", 0) for c in channel["cases"].values()
            ),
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
            "standalone_adaptive_entries": sum(
                v["adaptive"]["entries"] for v in standalone["cases"].values()
            ),
            "adaptive_sha256": adaptive["result_sha256"],
            "adaptive_cases": len(adaptive["cases"]),
            "adaptive_limits": adaptive["matched_limits"],
            "adaptive_observations": adaptive["matched_observations"],
            "adaptive_analytic_max_relative_difference": max(
                r["analytic"]["max_relative_complex_difference"]
                for r in adaptive["cases"]
                if "analytic" in r
            ),
            "latency_sha256": latency["result_sha256"],
            "native_max_difference_ohm": max(row["max_delta_ohm"] for row in timing["timing"]),
            "hardware_validation": "not_established",
        },
    }
