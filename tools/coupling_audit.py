"""Audit the two-line solver, public field inputs, circuit references, and UI."""

from __future__ import annotations

from hashlib import sha256
from itertools import pairwise
from pathlib import Path

import numpy as np
from benchmarks import coupling_extent as extent
from benchmarks import coupling_feedback as fb
from benchmarks import coupling_multiport as multi
from benchmarks import coupling_native as native
from benchmarks import coupling_ranking as ranking
from benchmarks import coupling_reference as ref
from benchmarks import coupling_refinement as refinement
from benchmarks import coupling_survey as survey
from benchmarks import coupling_wave as wave
from benchmarks import coupling_windows as fields
from benchmarks.external import coupling_spice as spice
from jsonschema import Draft202012Validator

from pcbphys.contract import decode, digest
from pcbphys.coupling import CouplingTask, code_hash, solve
from pcbphys.coupling.report import RESULT
from pcbphys.feedback import code_hash as feedback_code_hash
from pcbphys.stream import Evaluator, stream_code_hash
from tools import coupling_replay as replay
from tools import line_windows
from tools.coupling_replay import EX, OUT, REF, ROOT, read, sha


def require(ok, label):
    if not ok:
        raise ValueError("Coupling evidence failed: " + str(label))


def signed(r):
    require(
        digest({k: v for k, v in r.items() if k != "result_sha256"}) == r["result_sha256"], r["format"]
    )
    return r


def examples():
    for key, schema in (("task", CouplingTask.model_json_schema()), ("result", RESULT.json_schema())):
        require(schema == read(ROOT / f"docs/coupling.{key}.schema.json"), key + " schema")
        Draft202012Validator.check_schema(schema)
    validator = Draft202012Validator(RESULT.json_schema())
    reports = replay.solve_all()
    for key, r in reports.items():
        stored = signed(read(OUT / (key + ".json")))
        validator.validate(stored)
        require(stored == r, "solve and hash " + key)
        require(r["hardware_validation"] == "not_established", key)
        if key in replay.REJECT:
            require(
                r["metrics"] is r["sweep"] is None
                and not r["intervals"]
                and r["quality"]["coordinates_mm"][0] == 125,
                key,
            )
            continue
        if key == "intrinsic":
            require(r["reference_ohm"] is r["metrics"]["next"] is r["sweep"] is None, key)
        else:
            for channel in ("next", "fext"):
                peak = r["metrics"][channel]
                vector = sum(
                    complex(*p[channel][term])
                    for p in r["intervals"]
                    for term in ("electric_ri", "magnetic_ri")
                )
                require(abs(vector - complex(*peak["response_ri"])) < 1e-10, key + " attribution")
                require(
                    abs(sum(p[channel]["projection"] for p in r["intervals"]) - peak["peak_abs"])
                    < 1e-10,
                    key + " signed projection",
                )
        s = r["metrics"]["sensitivity_abs"]
        require(all(0 < x < r["metrics"][k] for k, x in s.items()), key + " sensitivity")
    require((OUT / "evaluations.jsonl").read_bytes() == replay.stream(), "stream replay")
    coated = (OUT / "coating.jsonl").read_bytes()
    require(coated == replay.stream(coated=True), "coating stream")
    narrow, wide, buried = map(decode, coated.splitlines())
    for job, bare in ((narrow, "partial-4"), (wide, "partial-4-wide")):
        m, b = job["metrics"], reports[bare]["metrics"]
        require(
            m["integrated_cm_pf"] > b["integrated_cm_pf"]
            and m["integrated_lm_nh"] == b["integrated_lm_nh"],
            "coated surface",
        )
    require(
        buried["metrics"] is None and buried["quality"]["reasons"] == ["coating_requires_surface"],
        "invalid inner coating",
    )
    require(read(REF / "touchstone.json") == replay.touchstone(reports), "Touchstone")
    a, b = reports["partial-4"]["metrics"], reports["partial-4-wide"]["metrics"]
    for key in ("integrated_cm_pf", "integrated_lm_nh", "max_k_c", "max_k_l"):
        require(
            a[key] - b[key] > a["sensitivity_abs"][key] + b["sensitivity_abs"][key], "spacing signal"
        )
    x, y = reports["contiguous"]["metrics"], reports["separated"]["metrics"]
    require(
        x["integrated_cm_pf"] == y["integrated_cm_pf"]
        and x["integrated_lm_nh"] == y["integrated_lm_nh"]
        and x["next"]["peak_abs"] > 7 * y["next"]["peak_abs"],
        "phase control",
    )
    return reports


def field_and_circuit(reports):
    p2 = signed(read(REF / "p2.json"))
    require(
        p2["script_sha256"] == sha(Path(ref.__file__))
        and set(p2["cases"]) == set(ref.CASES)
        and p2["extent_h"] == ref.EXTENT,
        "independent fields",
    )
    for v in p2["cases"].values():
        require(tuple(i["n"] for i in v["levels"]) == ref.LEVELS, "P2 grades")
        previous = 0
        for row in v["levels"]:
            require(row["dofs"] > previous and 0 <= row["residual"] < 1e-7, "P2 residual")
            previous = row["dofs"]
            for kind in ("c_f_m", "vacuum_f_m"):
                a = np.array(row[kind])
                require(
                    a.shape == (2, 2) and a[0, 1] < 0 and np.linalg.eigvalsh(a).min() > 0,
                    "Maxwell matrix",
                )
                np.testing.assert_allclose(a, a.T, rtol=1e-7, atol=1e-22)
    direct = signed(read(REF / "direct.json"))
    require(ref.benchmark(p2, reports) == direct, "independent circuit or field changed")
    summary = direct["summary"]
    require(
        summary["max_c_rel"] < 0.001
        and summary["max_l_rel"] < 0.001
        and summary["max_s_abs"] < 1e-10
        and summary["term_difference_abs"] < 1e-10,
        "field and matrix exponential",
    )
    ac = signed(read(REF / "ngspice.json"))
    require(spice.benchmark(reports) == ac, "external netlists or currents")
    for records in ac["cases"].values():
        require(
            records[-1]["max_s_abs"] < 0.0002
            and all(0 < y["max_s_abs"] < 0.4 * x["max_s_abs"] for x, y in pairwise(records)),
            "LC refinement",
        )
    return {
        "section_count": len(p2["cases"]),
        "triangular_grids": len(ref.LEVELS),
        "direct": summary,
        "ngspice": ac["summary"],
        "ac_drives": 4 * len(ac["cases"]) * len(spice.LEVELS),
    }


def native_windows(reports):
    r = signed(read(REF / "native.json"))
    require(r["code_sha256"] == code_hash() and set(r["boards"]) == set(native.CONTROL), "native set")
    for key, item in r["boards"].items():
        ref_result = reports[key]
        require(
            item["violations"] == item["unconnected"] == 0
            and item["copper_count"] == 4
            and item["before"] == sha(EX / f"boards/{key}.kicad_pcb")
            and item["original_result_sha256"] == ref_result["result_sha256"]
            and item["status"] == ref_result["status"]
            and item["reasons"] == ref_result["quality"]["reasons"]
            and (
                item["max_s_abs"] is None
                if ref_result["status"] == "abstain"
                else item["max_s_abs"] < 1e-10
            ),
            "resave " + key,
        )
    study = signed(read(REF / "windows.json"))
    require(
        study["script_sha256"] == sha(Path(native.__file__))
        and study["code_sha256"] == code_hash()
        and set(study["demos"]) == set(native.DEMOS)
        and set(study["controls"]) == set(native.CONTROL)
        and study["summary"] == native.statistics(study["demos"]),
        "native sources",
    )
    source = read(ROOT / "artifacts/multilayer/reference/windows.json")["demos"]
    for key, item in (study["controls"] | study["demos"]).items():
        signed(item)
        provenance = item["provenance"]
        require(
            item["hardware_validation"] == "not_established"
            and not item["whole_route_evaluated"]
            and item["format"] == "pcbphys.native-coupling.result/1"
            and item["input"]["mode"] == "coupling"
            and item["input"]["stop_hz"] is None
            and item["input"]["reference"] == "GND"
            and item["evaluated"] == len(item["windows"]) == item["accepted"]
            and provenance["code_sha256"] == code_hash()
            and provenance["adapter_sha256"] == sha(Path(line_windows.__file__))
            and provenance["capture_sha256"] == sha(line_windows.NATIVE),
            "window " + key,
        )
        if key in source:
            require(
                source[key]["provenance"]["files"] == provenance["files"]
                and source[key]["stackup_sha256"] == item["stackup_sha256"],
                key + " native identity",
            )
        else:
            require(
                provenance["files"][".kicad_pcb"] == r["boards"][key]["before"], key + " coupon identity"
            )
        for row in item["windows"]:
            a, b = row["ports"]
            job = row["task"]
            result = solve(job)
            require(
                result["status"] == row["status"] == "ok"
                and result["result_sha256"] == row["coupling_sha256"]
                and result["metrics"] == row["metrics"]
                and result["intervals"][0] == row["local_interval"]
                and job["stackup"] == row["stackup"]
                and job["sections"]
                == [{"kind": "pair", **{k: row[k] for k in ("widths_mm", "length_mm", "gap_mm")}}]
                and result["reference_ohm"] is None
                and a["uuid"] != b["uuid"]
                and a["net"] != b["net"],
                "local field " + key,
            )
            v = np.subtract(a["end_mm"], a["start_mm"])
            np.testing.assert_allclose(v, np.subtract(b["end_mm"], b["start_mm"]), atol=5e-9, rtol=0)
            np.testing.assert_allclose(np.linalg.norm(v), row["length_mm"], atol=5e-9, rtol=0)
            normal = np.subtract(a["start_mm"], b["start_mm"])
            np.testing.assert_allclose(
                np.linalg.norm(normal), sum(row["widths_mm"]) / 2 + row["gap_mm"], atol=5e-9, rtol=0
            )
            if key == "partial-4-slot":
                require(
                    min(a["start_mm"][0], a["end_mm"][0]) > 126
                    or max(a["start_mm"][0], a["end_mm"][0]) < 124,
                    "local span crosses cut",
                )
    blob = native.requests(study["demos"])
    require(
        blob == (OUT / "native-tasks.jsonl").read_bytes()
        and sha256(blob).hexdigest() == study["jsonl_sha256"],
        "portable windows",
    )
    require(
        study["summary"]["accepted"] == len(blob.splitlines()) == 7 and study["summary"]["unequal"] == 3,
        "public sample scope",
    )
    return study["summary"]


def public_fields():
    data = signed(read(REF / "public-fields.json"))
    study = read(REF / "windows.json")
    require(
        data["code_sha256"] == code_hash()
        and data["script_sha256"] == sha(Path(fields.__file__))
        and data["helper_sha256"] == sha(Path(ref.__file__))
        and data["source_sha256"] == study["result_sha256"]
        and data["mask_mm"] == fields.COAT
        and data["mask_er"] == fields.COAT_ER
        and data["extent_h"] == ref.EXTENT,
        "coating provenance",
    )
    for (_, meta), row in zip(fields.inputs(study), data["records"], strict=True):
        require({k: v for k, v in row.items() if k != "levels"} == meta, "coating field comparison")
        prev = 0
        for n, level in zip(fields.LEVELS, row["levels"], strict=True):
            require(n == level["n"] and level["dofs"] > prev, "triangle grades")
            prev = level["dofs"]
            require(set(level["matrices"]) == {"vacuum", "bare", "coated"}, "coating scenarios")
            for record in level["matrices"].values():
                a = np.asarray(record["pf_per_m"])
                require(
                    0 <= record["residual"] < 1e-7
                    and a.shape == (2, 2)
                    and np.linalg.eigvalsh(a).min() > 0
                    and a[0, 1] < 0,
                    "coating charge",
                )
                np.testing.assert_allclose(a, a.T, rtol=1e-7, atol=1e-9)
    summary = fields.summarize(data["records"])
    require(
        summary == data["summary"]
        and max(
            summary[k]
            for k in ("cm_pf_per_m_rel", "lm_nh_per_m_rel", "mask_cm_pf_per_m_rel", "mask_k_c_rel")
        )
        < 0.001,
        "public P2 differences",
    )
    return summary


def feedback():
    variations = signed(read(OUT / "variations.json"))
    require(fb.variations() == variations, "variation sweep")
    timing = signed(read(OUT / "timing.json"))
    require(
        timing["code_sha256"] == code_hash()
        and timing["script_sha256"] == sha(Path(fb.__file__))
        and timing["stream_code_sha256"] == stream_code_hash()
        and set(timing["measurements"]) == set(fb.WORKLOADS),
        "timing sources",
    )
    ev = Evaluator(EX, cache_size=0)
    for key, row in timing["measurements"].items():
        values = row["samples_ms"]
        require(
            len(values) == row["distinct_tasks"] == fb.COUNT
            and min(values) > 0
            and row["results_reused"] == 0,
            "timing counts",
        )
        fresh = key.startswith("new_section")
        coated = "coated" in key
        film_stats = row["field_cache"]["coated"]
        require(
            row["field_cache"]["asymmetric"]["misses"] == (3 * fb.COUNT if fresh else 0)
            and film_stats["misses"] == (3 * fb.COUNT + 6 if fresh and coated else 0)
            and (film_stats["hits"] > 0) == coated,
            "field reuse",
        )
        lines = fb.workload(key)
        require(digest([decode(s) for s in lines]) == row["requests_sha256"], "timed inputs")
        require(
            digest([fb.compact(ev.evaluate(s)) for s in lines]) == row["metrics_sha256"], "timed results"
        )
        stats = {"median_ms": float(np.median(values)), "p95_ms": float(np.percentile(values, 95))}
        require(
            stats == timing["summary"][key] and all(row[k] == v for k, v in stats.items()),
            "timing percentiles",
        )
    return {
        "variations": len(variations["records"]),
        "timed_per_workload": fb.COUNT,
        "timing": timing["summary"],
    }


def rank_checks():
    record = signed(read(ranking.FIELDS))
    data = signed(read(ranking.RESULT))
    require(data == ranking.benchmark(record), "paired layout comparison")
    for key, job in zip(ranking.GEOMETRIES, ranking.inputs(), strict=True):
        report = signed(read(OUT / (key + ".json")))
        require(report == solve(job), "ranking example " + key)
        RESULT.validate_python(report)
    for i, material in enumerate(ranking.MATERIALS):
        sign = 1 if i else -1
        s = data["summary"][material]
        require(
            all(sign * sample[material]["delta"] > 0.01 for sample in data["p2_expm"])
            and all(
                sign * trial["comparison"]["scenarios"][i]["change"]["delta"] > 0.01
                for trial in data["reversal"]
            )
            and s["independent_last_change_abs"] < 1e-4
            and s["default_vs_independent_max_peak_abs"] < 1e-4,
            "unstable material sensitivity control",
        )
    return data["summary"]


def verify_retry(original, retry):
    """Every retry has one particular original refusal, with its original reference."""

    def key(r):
        return r["base"], r["change"], r["metric"]

    first = {key(r): r for r in original["rows"] if r["outcome"] == "solver_abstained"}
    require(
        retry["survey_sha256"] == original["result_sha256"]
        and len(first) == original["summary"]["all"]["solver_abstained"] == len(retry["rows"])
        and set(first) == {key(r) for r in retry["rows"]},
        "resolution retry inventory",
    )
    for row in retry["rows"]:
        prior = first[key(row)]
        require(
            row["first_sha256"] == prior["prediction"]["result_sha256"]
            and row["reference_direction"] == prior["reference"]["direction"]
            and row["outcome"] == survey.outcome(row["prediction"], prior["reference"]),
            "resolution retry linkage",
        )


def retry_checks():
    original = signed(read(survey.RESULT))
    retry = signed(read(refinement.DEST))
    verify_retry(original, retry)
    require(retry == refinement.benchmark(original), "resolution retry replay")
    return retry["summary"]


def fullwave(reports):
    result = signed(read(REF / "fullwave.json"))
    require(wave.benchmark(reports) == result, "full-wave trace replay")
    for levels in result["cases"].values():
        previous = 0
        for row in levels:
            g = np.prod(row["grid_points"])
            q = row["checks"]
            require(
                g > previous
                and q["tail_peak_fraction"] < 1e-4
                and q["time_cut_change_abs"] < 1e-4
                and q["passive_incident_abs"] < 0.01
                and 0.99 < q["power_ratio_min"] <= q["power_ratio_max"] < 1.01,
                "full-wave acquisition",
            )
            previous = g
    return result["summary"]


def multiport(reports):
    """Reject incomplete or inconsistent recordings, never force the model to agree."""
    data = signed(read(REF / "multiport.json"))
    require(multi.benchmark(reports) == data, "four independent drives and model reports")
    multi.verify_files(data)
    summary = data["summary"]
    require(
        summary["independent_drives"] == 24
        and summary["points"] == 141
        and data["hardware_validation"] == "not_established",
        "four-drive inventory",
    )
    for rows in data["cases"].values():
        for mesh, row in zip(wave.MESHES, rows, strict=True):
            q = row["checks"]
            require(
                row["mesh"] == mesh
                and q["max_condition"] < 1.1
                and q["cut_condition"] < 1.1
                and q["max_reconstruction_abs"] < 1e-10
                and q["max_cut_change_abs"] < 1e-4
                and q["reciprocity_abs"] < 0.002
                and q["x_mirror_abs"] < 0.002
                and 0.99 < q["sigma_min"] <= q["sigma_max"] < 1.01,
                "four-drive numerical consistency",
            )
            delta = np.subtract(row["s_ri"], row["s_cut_ri"])
            require(
                delta.shape == (141, 4, 4, 2)
                and abs(np.hypot(delta[..., 0], delta[..., 1]).max() - q["max_cut_change_abs"]) < 1e-14,
                "retained 80 percent record",
            )
            for port, r in enumerate(row["drives"], 1):
                diag = r["checks"]
                require(
                    r["drive"] == port
                    and diag["passive_incident_abs"] < 0.01
                    and diag["tail_peak_fraction"] < 1e-4
                    and diag["time_cut_change_abs"] < 1e-4
                    and 0.99 < diag["power_ratio_min"] <= diag["power_ratio_max"] < 1.01,
                    "four-drive wave quality",
                )
    # Disagreement with the fast model is a result to report, not a failed acquisition.
    return {**summary, "fine_ranking": data["ranking"]["fine"]}


def audit_coupling():
    from tools.coupling_view import assemble, render

    reports = examples()
    data = {
        "tasks": len(reports),
        "accepted": len(replay.ACCEPT),
        "abstained": len(replay.REJECT),
        "references": field_and_circuit(reports),
        "native": native_windows(reports),
        "public_fields": public_fields(),
        "feedback": feedback(),
        "comparison": rank_checks(),
        "transfer_survey": survey.audit(),
        "transfer_refinement": retry_checks(),
        "surface_domain": extent.audit(),
        "fullwave": fullwave(reports),
        "multiport": multiport(reports),
    }
    payload = assemble()
    require(
        read(OUT / "summary.json") == payload
        and (OUT / "index.html").read_text(encoding="utf8") == render(payload),
        "offline page",
    )
    return {
        "coupling_code_sha256": code_hash(),
        "feedback_code_sha256": feedback_code_hash(),
        "coupling": data,
    }
