"""Validate the stored C++ comparisons without compiling or loading a shared library."""

from __future__ import annotations

import re
import tempfile
from hashlib import sha256
from math import isclose, isfinite
from pathlib import Path
from statistics import median

import numpy as np
from benchmarks import core_meta, core_native, dc_native, field_native, load_native

from pcbphys import caprange, coupling, loads
from pcbphys.contract import decode, digest
from pcbphys.evaluate import _code_hash
from pcbphys.feedback.stream import code_hash as candidate_code_hash
from pcbphys.si.analysis import si_code_hash
from pcbphys.stream import Request, stream_code_hash

OUT = Path(__file__).resolve().parents[1] / "artifacts"
DRIVERS = {
    "signal": (core_native, "pcbphys.core.native/1"),
    "field": (field_native, "pcbphys.field-benchmark/1"),
    "loads": (load_native, "pcbphys.loads.native/1"),
    "dc": (dc_native, "pcbphys.dc.native-check/1"),
}


def _require(ok, label):
    if not ok:
        raise ValueError(f"Core evidence mismatch: {label}")


def _read(path):
    return decode(path.read_bytes())


def _bound(value, maximum, label):
    _require(isfinite(value) and 0 <= value <= maximum, label)


def _samples(values, n, mid, tail=None):
    _require(len(values) == n and 3 <= n <= 1001, "trial count")
    _require(all(isfinite(v) and v > 0 for v in values), "positive durations")
    _require(isclose(median(values), mid, rel_tol=1e-12), "median")
    if tail is not None:
        _require(isclose(float(np.percentile(values, 95)), tail, rel_tol=1e-12), "p95")


def _paired(row, n):
    for k in ("reference", "cpp17"):
        tail = row["p95_ms"][k] if "p95_ms" in row else None
        _samples(row["runtime_ms"][k], n, row["median_ms"][k], tail)
    ratio = row["median_ms"]["reference"] / row["median_ms"]["cpp17"]
    _require(isclose(row.get("speedup", row.get("median_speedup")), ratio), "speedup")


def _signal_inputs(group, n):
    # Reconstruct the edited input sequence in a private directory. No field solve
    # and no access to any board outside the fixed public examples.
    keys = []
    with tempfile.TemporaryDirectory(prefix="pcbphys-check-") as tmp:
        for root, item in core_native.requests(group, n, Path(tmp)):
            request = Request.model_validate(item)
            job = request.task
            board = sha256((root / job.kicad.path).read_bytes()).hexdigest() if job.kicad else None
            windows = [w.model_dump() for w in request.sampling_windows]
            keys.append(digest([digest(job.model_dump()), board, windows]))
    _require(len(set(keys)) == n + 1, "unique inputs")
    return digest(keys)


def _signal(doc):
    _require(doc["code_sha256"] == stream_code_hash(), "stream code")
    rows = doc["comparisons"]
    tasks = [p.relative_to(core_native.EX).as_posix() for p in core_native.CASES]
    _require([r["file"] for r in rows] == tasks, "SI task set")
    for row in rows:
        name = row["file"]
        original = _read(OUT / name)
        source, q = original["provenance"], original["quality"]
        _require(row["reference_result_sha256"] == original["result_sha256"], name + " result")
        _require(row["input_sha256"] == source["input_sha256"], name + " task")
        _require(
            row["board_sha256"]
            == original.get("geometry", {}).get("board_sha256", source.get("board_sha256")),
            name + " board",
        )
        _require(
            row["status"] == original["status"]
            and row["reasons"] == q["reasons"]
            and row["coordinates_mm"] == q.get("coordinates_mm"),
            name + " gate",
        )
        _require(
            re.fullmatch("[0-9a-f]{64}", row["cpp_result_sha256"])
            and row["cpp_result_sha256"] != original["result_sha256"],
            name + " backend result",
        )
        sweep = original.get("sweep")
        if not sweep:
            _require("complex_entries" not in row, name + " absent sweep")
            continue
        _require(row["complex_entries"] == np.size(sweep["s_real"]), name + " matrix size")
        _bound(row["max_complex_abs"], 5e-10, name + " spectrum")
        if name.startswith("coupling/"):
            for key in ("reconstruction_max_abs", "terminal_wave_residual"):
                _bound(row[key], 1e-9, name + " " + key)
            continue
        for key in ("r_ohm_m", "l_h_m", "g_s_m", "c_f_m"):
            _bound(row["max_relative_to_matrix_peak"][key], 1e-8, name + " " + key)
        if t := original["time"]:
            points = len(t["time_ps"])
            traces = 2 + 2 * ("next_v" in t) + 2 * ("loaded_victim" in t)
            _require(row["voltage_samples"] == points * traces, name + " waveform size")
            _require(
                row["tdr_samples"] == points * (1 + ("differential_tdr_ohm" in t)), name + " TDR size"
            )
            _bound(row["max_step_abs_v"], 1e-10, name + " step")
            _bound(row["max_tdr_abs_ohm"], 1e-7, name + " TDR")
    ref = _read(OUT / "stream/windows.json")
    window = doc["ngspice_windows"]
    _require(doc["ngspice_trace_sha256"] == ref["native_sha256"], "ngspice trace")
    _require(window["windows"] == window["matching_budget_count"] == 24, "ngspice budgets")
    for key, value in ref["summary"].items():
        same = (
            isclose(window[key], value, abs_tol=1e-10)
            if isinstance(value, float)
            else window[key] == value
        )
        _require(same, "ngspice " + key)
    _require(tuple(r["group"] for r in doc["timing"]) == core_native.GROUPS, "workloads")
    for r in doc["timing"]:
        n, group = r["trials"], r["group"]
        _paired(r, n)
        _require(r["inputs_sha256"] == _signal_inputs(group, n), group + " edits")
        _require(r["response_hits"] == 0, "full response hit")
        _require(r["waveform_hits"] == (n if group == "window_only" else 0), group + " waveform")
        if group == "cascade_64":
            stat = r["final_cache"]["signal"]["sweep"]
            _require(
                stat["calculated"] == 64 + n
                and stat["reused"] == 63 * n
                and stat["joined"] == 63 + 6 * n,
                "incremental cascade",
            )
        if group == "unequal_edit":
            stat = r["final_cache"]["coupling"]["nominal"]
            _require(stat["calculated"] == 7 + n and stat["reused"] == 6 * n, "unequal cascade")
    return {
        "tasks": len(rows),
        "abstained": sum(r["status"] == "abstain" for r in rows),
        "ngspice_windows": window["windows"],
        **{
            k: sum(r.get(k, 0) for r in rows)
            for k in ("complex_entries", "voltage_samples", "tdr_samples")
        },
        **{
            k: max(r.get(k, 0) for r in rows)
            for k in ("max_complex_abs", "max_step_abs_v", "max_tdr_abs_ohm")
        },
    }


def _field(doc):
    _require(
        doc["code_sha256"] == si_code_hash() and doc["coupling_code_sha256"] == coupling.code_hash(),
        "field code",
    )
    n = doc["trials"]
    _require(3 <= n <= 1001 and doc["grids"] == list(map(list, field_native.GRIDS)), "field grids")
    _require(doc["factors"] == np.linspace(1.001, 1.05, n).tolist(), "material and width sweeps")
    rows = doc["rows"]
    pairs = [(case, sweep) for case in field_native.CASES for sweep in ("cold_width", "reuse_material")]
    _require([(r["case"], r["sweep"]) for r in rows] == pairs, "field cases")
    for r in rows:
        _paired(r, n)
        _require(r["matrix_checks"] == 3 * len(field_native.GRIDS) * n, "field matrix count")
        _bound(r["max_scaled_error"], 1e-8, "field matrix")
        _bound(r["max_cpp17_residual"], 1e-8, "field charge and energy")
    return {
        "matrices": sum(r["matrix_checks"] for r in rows),
        "max_scaled_error": max(r["max_scaled_error"] for r in rows),
    }


def _loads(doc):
    _require(doc["python_code_sha256"] == loads.code_hash(), "load code")
    _require(doc["candidate_code_sha256"] == candidate_code_hash(), "candidate code")
    _require(doc["caprange_code_sha256"] == caprange.code_hash(), "capacitance code")
    groups = doc["groups"]
    names = [
        "frozen_rc",
        "frozen_disk",
        "frozen_source",
        "candidate_shift",
        "candidate_gap",
        "transient",
    ]
    _require([r["group"] for r in groups] == names, "load groups")
    for r in groups:
        n = r["trials"]
        for key in ("python", "native"):
            t = r[key]
            _samples(t["samples_ms"], n, t["median_ms"], t["p95_ms"])
        _require(
            isclose(r["median_speedup"], r["python"]["median_ms"] / r["native"]["median_ms"]),
            "load speedup",
        )
        _require(sum(r["directions"].values()) == n, "load verdicts")
        _require(r["inputs_sha256"] == digest(list(load_native._requests(r["group"], n))), "load inputs")
        _bound(r["max_readout_abs_difference"], 2e-9, "load readout")
    return {"comparisons": sum(r["trials"] for r in groups), "groups": len(groups)}


def _dc(doc):
    rows = doc["comparisons"]
    _require([r["task"] for r in rows] == [name + ".json" for name in dc_native.CASES], "DC tasks")
    code = _code_hash()
    for row in rows:
        name = row["task"]
        saved = _read(OUT / (name if name.startswith("multilayer/") else Path(name).name))
        source = saved["provenance"]
        _require(row["code_sha256"] == source["code_sha256"] == code, name + " DC code")
        for key in ("geometry_sha256", "protocol_sha256", "input_sha256", "kicad_sha256"):
            _require(row[key] == source.get(key), name + " " + key)
        _require(
            row["status"] == saved["status"] and row["reasons"] == saved["quality"]["reasons"],
            name + " gate",
        )
        _require(row["checks"]["passed"] and row["cases"] == len(saved["cases"]), name + " checks")
        _require(row["drives"] == len(saved["ports"]), name + " drives")
        _bound(row["max_abs_delta"]["z_normalized"], 2e-8, name + " impedance")
        for key in (
            "max_kcl_a_per_unit_a",
            "max_power_mismatch_normalized",
            "max_reciprocity_mismatch_normalized",
        ):
            _bound(row["checks"][key], 1e-7, name + " " + key)
    _require(tuple(r["task"] for r in doc["timing"]) == dc_native.TIMED, "DC timings")
    for r in doc["timing"]:
        for scope in ("prepared_mesh_ms", "fresh_meshes_ms", "cached_meshes_ms"):
            pair = r[scope]
            for key in ("reference", "native"):
                _samples(pair[key], r["trials"], pair[key + "_median"])
            _require(
                isclose(pair["speedup"], pair["reference_median"] / pair["native_median"]), "DC speedup"
            )
    edits = doc["local_edits"]
    n = edits["trials"]
    for key in ("incremental", "fresh"):
        _samples(edits[key + "_ms"], n, edits[key + "_median_ms"])
    _require(edits["layer_hits"] == [4] * n, "DC layer reuse")
    _require(len(set(edits["split_case_inner_voltage_v"])) == n, "DC distinct edits")
    _require(
        isclose(edits["speedup"], edits["fresh_median_ms"] / edits["incremental_median_ms"]),
        "DC edit speedup",
    )
    return {"tasks": len(rows), "cases": sum(r["cases"] for r in rows), "local_edits": n}


def audit_core():
    docs = {}
    sources = core_meta.sources()
    for name, (module, schema) in DRIVERS.items():
        doc = _read(OUT / "core" / (name + ".json"))
        docs[name] = doc
        _require(
            doc["format"] == schema and doc["hardware_validation"] == "not_established", name + " scope"
        )
        _require(
            doc["result_sha256"] == digest({k: v for k, v in doc.items() if k != "result_sha256"}),
            name + " digest",
        )
        _require(doc["driver_sha256"] == core_meta.code(module.__file__), name + " driver")
        _require(doc["identity_script_sha256"] == core_meta.code(core_meta.__file__), name + " identity")
        _require(doc["native_sources_sha256"] == sources, name + " native sources")
        _require(re.fullmatch("cpp17/core1:[0-9a-f]{64}", doc["backend"]), name + " backend")
        _require(
            doc["thread_limits"]
            == dict.fromkeys(("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"), "1"),
            name + " threads",
        )
    _require(len({doc["backend"] for doc in docs.values()}) == 1, "different libraries")
    return {
        "core_sources_sha256": sources,
        "core": {
            "backend": docs["signal"]["backend"],
            "results": {k: v["result_sha256"] for k, v in docs.items()},
            "signal": _signal(docs["signal"]),
            "field": _field(docs["field"]),
            "loads": _loads(docs["loads"]),
            "dc": _dc(docs["dc"]),
        },
    }
