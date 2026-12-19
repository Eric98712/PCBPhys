"""Audit both archived load intervals, direct sums and two-level circuit checks."""

from statistics import median

from benchmarks import caprange_check as ref
from jsonschema import Draft202012Validator

from pcbphys.caprange import RESULT, code_hash, solve_file
from pcbphys.contract import decode, digest
from tools import caprange_replay as replay
from tools.stream_audit import _same, require


def _checked(name):
    r = decode((replay.OUT / f"caprange-{name}.json").read_bytes())
    require(r["result_sha256"] == digest(_unsigned(r)), "caprange " + name + " digest")
    return r


def _unsigned(r):
    return {k: v for k, v in r.items() if k != "result_sha256"}


def audit_caprange():
    code = code_hash()
    results = {k: _checked(k) for k in replay.FILES}
    for kind, schema in replay.SCHEMAS.items():
        saved = decode((replay.ROOT / f"docs/caprange.{kind}.schema.json").read_bytes())
        require(saved == schema, "caprange " + kind + " schema")
        Draft202012Validator.check_schema(schema)
        validator = Draft202012Validator(schema)
        for key, file in replay.FILES.items():
            validator.validate(decode(file.read_bytes()) if kind == "request" else results[key])
    for key, r in results.items():
        RESULT.validate_python(r)
        _same(_unsigned(solve_file(replay.FILES[key])), _unsigned(r), "caprange " + key)
        require(r["provenance"]["code_sha256"] == code and r["status"] == "ok", "caprange identity")
    check = _checked("check")
    _same(_unsigned(ref.evaluate(results)), _unsigned(check), "caprange reference")
    a, b = [check["cases"][k] for k in ("pair", "wide")]
    s = check["summary"]
    require(
        max(a["sampled_2_5_10_v"]) < max(b["sampled_2_5_10_v"]) < 0.001
        and a["worst_case_budget"] == "exceeded"
        and b["worst_case_budget"] == "within"
        and a["screened_peak_v"][0] > 0.001 > b["screened_peak_v"][1]
        and s["matching_budget_count"] == s["circuit_points"] == 10
        and s["max_abs_ngspice_160_v"] < 1e-6
        and s["direct_checks"] > 500,
        "capacitance counterexample and controls",
    )
    require(
        (replay.OUT / "caprange.html").read_text(encoding="utf-8") == replay.render(check),
        "caprange viewer",
    )
    timing = _checked("timing")
    require(
        timing["code_sha256"] == code and timing["script_sha256"] == ref.sha(replay.__file__),
        "caprange timing",
    )
    for key, r in results.items():
        t = timing["cases"][key]
        values = t["durations_ms"]
        require(
            t["result_sha256"] == r["result_sha256"]
            and len(values) == 7
            and min(values) > 0
            and median(values) == t["median_ms"],
            "caprange timings " + key,
        )
    return {
        "caprange_code_sha256": code,
        "caprange": {
            "summary": s,
            "checks_sha256": check["result_sha256"],
            "timing_sha256": timing["result_sha256"],
            "verdicts": {key: r["metrics"]["worst_case_budget"] for key, r in results.items()},
            "median_ms": {key: timing["cases"][key]["median_ms"] for key in results},
        },
    }
