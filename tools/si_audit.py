"""Cross-check the SI evidence without invoking measurement or external solver software."""

from __future__ import annotations

import math
from hashlib import sha256

import numpy as np
from benchmarks.external.si_spice import CASES, LEVELS, ladder
from jsonschema import Draft202012Validator

from pcbphys import __version__
from pcbphys.contract import decode, digest
from pcbphys.si.analysis import si_code_hash
from pcbphys.si.export import accepted_arrays
from pcbphys.si.schema import load_task, schema_for
from pcbphys.si.variants import BatchSpec, CompareSpec
from tools.si_replay import EX, EXPORTS, OUT, ROOT, TRIALS, circuit_view, compact, read, report_files

REF = OUT / "reference"


def require(cond, label):
    if not cond:
        raise ValueError("SI evidence check failed: " + label)


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def _schemas():
    result = {}
    for kind in ("task", "result", "batch", "compare"):
        schema = schema_for(kind)
        require(read(ROOT / f"docs/si.{kind}.schema.json") == schema, f"outdated {kind} schema")
        Draft202012Validator.check_schema(schema)
        result[kind] = Draft202012Validator(schema)
    return result


def _hashes(result, code, spec):
    name = result["name"]
    meta = result["provenance"]
    require(meta["version"] == __version__ and meta["code_sha256"] == code, name + " source")
    require(meta["input_sha256"] == digest(spec), name + " input")
    require(result["hardware_validation"] == "not_established", name + " scope")
    body = {k: v for k, v in result.items() if k != "result_sha256"}
    require(digest(body) == result["result_sha256"], name + " report hash")


def _reports(code, schemas):
    results = {}
    for path in report_files():
        schemas["task"].validate(read(path))
        job = load_task(path)
        r = read(OUT / path.name)
        schemas["result"].validate(r)
        require(r["specification"] == job.model_dump(), path.name + " task")
        # Diagnose a mismatched input board independently of the archive's
        # release version. Both source and complete report hashes remain mandatory.
        if job.kicad:
            require(
                r["geometry"]["board_sha256"] == file_hash(EX / job.kicad.path),
                path.name + " board",
            )
        _hashes(r, code, r["specification"])
        if path.stem == "split":
            require(
                r["status"] == "abstain"
                and r["quality"]["reasons"] == ["reference_gap"]
                and r["quality"]["coordinates_mm"] == [125.0, 76.0]
                and r["metrics"] is None
                and "sweep" not in r
                and not (OUT / "split.s2p").exists(),
                "unsupported plane gap",
            )
        else:
            f, s = accepted_arrays(r)
            require(
                math.isclose(r["metrics"]["max_s11_abs"], float(abs(s[:, 0, 0]).max()), rel_tol=1e-13)
                and len(f) == job.sweep.points,
                path.name + " reflection",
            )
            if job.kicad:
                require(len(r["geometry"]["slices"]) == len(r["sections"]), path.name + " slices")
            if job.edge and job.lines == 2:
                curves = {"next_peak_v": r["time"]["next_v"], "fext_peak_v": r["time"]["fext_v"]}
                if job.victim:
                    for side in ("near", "far"):
                        curves[f"loaded_{side}_peak_v"] = r["time"]["loaded_victim"][side + "_v"]
                for key, curve in curves.items():
                    require(
                        math.isclose(r["metrics"][key], max(map(abs, curve)), rel_tol=1e-13),
                        path.name + " wave " + key,
                    )
        results[path.stem] = r
    require(len(results) == 13, "missing single-task reports")
    require(
        {p.stem for p in EX.glob("*.json")} == set(results) | set(TRIALS) | {"batch"},
        "uncovered inputs",
    )
    return results


def _variants(code, reports, schemas):
    decisions = {}
    for name, (left, right, expected) in TRIALS.items():
        raw = read(EX / (name + ".json"))
        schemas["compare"].validate(raw)
        cfg = CompareSpec.model_validate(raw)
        r = read(OUT / (name + ".json"))
        _hashes(r, code, reports[left]["specification"])
        require(
            r["left_specification"] == reports[left]["specification"]
            and r["right_specification"] == reports[right]["specification"]
            and r["right_input_sha256"] == reports[right]["provenance"]["input_sha256"]
            and r["spec_sha256"] == digest(cfg.model_dump())
            and (r["metric"], r["margin"]) == (cfg.metric, cfg.margin),
            name + " paired inputs",
        )
        for side, source in [("left", left), ("right", right)]:
            require(
                r["geometry"][side] == reports[source]["geometry"]
                and r["rows"][0][side]["metrics"] == reports[source]["metrics"]
                and r["rows"][0][side]["metric_changes"] == reports[source]["metric_changes"],
                name + " nominal " + side,
            )
        scenarios = [{"id": "nominal"}, *(q.model_dump(exclude_none=True) for q in cfg.scenarios)]
        choices = set()
        for condition, row in zip(scenarios, r["rows"], strict=True):
            require(row["scenario"] == condition, name + " scenario")
            a, b = row["left"], row["right"]
            require(a["quality"]["passed"] and b["quality"]["passed"], name + " quality")
            d = a["metrics"][cfg.metric] - b["metrics"][cfg.metric]
            change = a["metric_changes"][cfg.metric] + b["metric_changes"][cfg.metric]
            require(
                row["left_minus_right"] == d and row["observed_change_sum"] == change,
                name + " sensitivity",
            )
            if abs(d) + change <= cfg.margin:
                verdict = "equivalent"
            elif abs(d) - change > cfg.margin:
                verdict = "left_lower" if d < 0 else "right_lower"
            else:
                verdict = "abstain"
            require(row["decision"] == verdict, name + " scenario verdict")
            choices.add(verdict)
        overall = next(iter(choices)) if len(choices) == 1 else "abstain"
        require(r["decision"] == expected == overall, name + " overall")
        require((r["status"] == "ok") == (overall != "abstain"), name + " status")
        if name == "reversal":
            require(choices == {"left_lower", "right_lower"}, "Dk ranking reversal")
        decisions[name] = {"decision": overall, "scenarios": len(scenarios)}

    raw = read(EX / "batch.json")
    schemas["batch"].validate(raw)
    cfg = BatchSpec.model_validate(raw)
    batch = read(OUT / "batch.json")
    base = reports["pair-wide"]
    _hashes(batch, code, base["specification"])
    require(
        batch["spec_sha256"] == digest(cfg.model_dump())
        and batch["specification"] == base["specification"]
        and batch["accepted"] == batch["total"] == len(cfg.variants) == 5
        and batch["unique_responses"] == 4
        and batch["status"] == "ok"
        and batch["rows"][0]["metrics"] == base["metrics"],
        "SI batch",
    )
    for row, variant in zip(batch["rows"], cfg.variants, strict=True):
        require(
            row["variant"] == variant.model_dump(exclude_none=True)
            and row["status"] == "ok"
            and row["quality"]["passed"],
            "SI variant " + variant.id,
        )
    for key, value in base["metrics"].items():
        np.testing.assert_allclose(
            batch["rows"][-1]["metrics"][key],
            value * (0.2 if key.endswith("_v") else 1),
            rtol=1e-12,
            atol=1e-14,
        )
    return {"comparisons": decisions, "batch_accepted": batch["accepted"]}


def _touchstone(reports):
    evidence = read(REF / "touchstone.json")
    require(
        evidence["reader"] == "scikit-rf" and evidence["reports"].keys() == EXPORTS.keys(),
        "external Touchstone roundtrip",
    )
    for name, n in EXPORTS.items():
        r = reports[name]
        path = OUT / f"{name}.s{n}p"
        rows = path.read_text(encoding="ascii").splitlines()
        f, s = accepted_arrays(r)
        record = evidence["reports"][name]
        require(
            record["ports"] == n
            and record["points"] == len(f)
            and record["result_sha256"] == r["result_sha256"]
            and record["max_abs_difference"] <= 1e-14
            and rows[1] == "! Ports: " + ", ".join(r["port_order"])
            and rows[2] == "! result_sha256 " + r["result_sha256"]
            and rows[3] == f"# Hz S RI R {r['reference_ohm']:.17g}",
            name + " Touchstone header and reader",
        )
        table = np.asarray(" ".join(rows[4:]).split(), float).reshape(len(f), 2 * n * n + 1)
        np.testing.assert_array_equal(table[:, 0], f)
        complex_s = (table[:, 1::2] + 1j * table[:, 2::2]).reshape(len(f), n, n)
        np.testing.assert_array_equal(complex_s if n == 4 else complex_s.transpose(0, 2, 1), s)
    return {"reader": evidence["reader"], "version": evidence["version"], "files": len(EXPORTS)}


def _reference(code, name, script):
    data = read(REF / (name + ".json"))
    require(data["code_sha256"] == code, name + " reference source")
    require(
        data.get("source", data)["benchmark_sha256"] == file_hash(ROOT / "benchmarks" / script),
        name + " benchmark source",
    )
    return data


def _fields(code):
    reference = _reference(code, "coupled", "si_coupled_reference.py")
    cases = reference["cases"]
    require(len(cases) == 6, "thin pairs")
    for row in cases:
        require(row["spectral_order_40_difference"]["s_max_abs"] < 1e-10, "independent potentials")
    fine = [r["section_comparisons"][-1]["difference"] for r in cases]
    z_max = max(r["z_max_rel"] for r in fine)
    s_max = max(r["s_max_abs"] for r in fine)
    require(z_max < 0.0007 and s_max < 0.0016, "coupled lines")
    thick = _reference(code, "rectangular", "si_rectangular.py")["records"]
    require(len(thick) == 3, "finite copper")
    maximum = []
    for item in thick:
        levels = item["triangles"]
        require([r["n"] for r in levels] == [8, 16, 32], "P1 numerical levels")
        errors = []
        for r in levels:
            delta = np.array(item["si"]) / r["reference"] - 1
            np.testing.assert_allclose(delta, r["relative_difference"], rtol=1e-9, atol=1e-14)
            errors.append(float(np.max(abs(delta))))
        require(errors[0] > errors[1] > errors[2] and errors[2] < 8e-4, "P1 agreement")
        maximum.append(errors[-1])
    return {
        "zero_thickness_pairs": len(cases),
        "max_relative_z_difference": z_max,
        "max_complex_s_difference": s_max,
        "finite_thickness_cases": len(thick),
        "max_relative_p1_difference": max(maximum),
    }


def _measurements(code):
    record = _reference(code, "vna", "si_vna.py")
    source = record["source"]
    folder = ROOT / "validation/measurements/mtrl"
    manifest = folder / "provenance.json"
    info = read(manifest)
    require(
        file_hash(manifest) == source["manifest_sha256"]
        and file_hash(ROOT / "validation/rf.py") == source["calibration_sha256"]
        and info["upstream"] == source["url"]
        and info["revision"] == source["revision"],
        "mTRL provenance",
    )
    for filename, value in info["files_sha256"].items():
        require(file_hash(folder / filename) == value, "mTRL " + filename)
    f = np.array(record["frequency_hz"])
    np.testing.assert_allclose(f, np.linspace(1e8, 14e9, 279), rtol=0, atol=1e-3)
    require(
        record["status_low_band"] == "ok"
        and record["status_full_band"] == "abstain"
        and record["quality_full_band"]["reasons"] == ["transverse_size_exceeds_quasi_tem_screen"],
        "VNA band scope",
    )
    curves = record["curves"]
    for band, mask in (("0.1-6GHz", f <= 6e9), ("above6-14GHz", f > 6e9)):
        stats = record["bands"][band]
        require(int(mask.sum()) == stats["points"], "VNA band points")
        for a, b, key in [
            ("model", "tug", "model_vs_tug"),
            ("nist", "tug", "nist_vs_tug"),
            ("model", "tug4", "model_vs_four_standard_cal"),
            ("transfer", "tug4", "transfer_vs_four_standard_cal"),
        ]:
            for port in ("s11", "s21"):
                x, y = (np.array(curves[n][port + "_abs"]) for n in (a, b))
                require(
                    x.shape == y.shape == f.shape
                    and min(x.min(), y.min()) >= 0
                    and math.isclose(
                        float(abs(x - y)[mask].mean()), stats[key][port + "_mag_mae"], rel_tol=1e-12
                    ),
                    "VNA MAE " + key,
                )
    for name, series in curves.items():
        for feature, lo, hi, pick in [("peak", 1, 3, np.argmax), ("dip", 3, 5.5, np.argmin)]:
            valid = (f * 1e-9 >= lo) & (f * 1e-9 <= hi)
            y = np.array(series["s11_abs"])[valid]
            ix = pick(y)
            actual = record["features"][name]
            require(
                math.isclose(actual[feature + "_GHz"], f[valid][ix] * 1e-9)
                and actual[feature + "_abs"] == y[ix],
                "VNA " + feature,
            )
    mae = [record["bands"][b]["model_vs_tug"]["s11_mag_mae"] for b in ("0.1-6GHz", "above6-14GHz")]
    require(0.034 < mae[0] < 0.036 and 0.14 < mae[1] < 0.16, "measurement regression")
    return record, {
        "physical_dut_count": 1,
        "frequency_points": len(f),
        "model_tug_s11_mag_mae_to_6GHz": mae[0],
        "model_tug_s11_mag_mae_above_6GHz": mae[1],
        "full_band": record["status_full_band"],
    }


def _same_circuit(stored, expected):
    # The PWL source's last digits depend on the C library's erfc.
    if stored == expected:
        return True
    for a, b in zip(stored.split(), expected.split(), strict=True):
        if a != b and not math.isclose(float(a), float(b), rel_tol=1e-12, abs_tol=1e-30):
            return False
    return True


def _circuit(code, reports):
    spice = _reference(code, "ngspice", "external/si_spice.py")
    require(set(CASES) == set(spice["cases"]), "ngspice cases")
    residuals = {}
    for name in CASES:
        report, saved = reports[name], spice["cases"][name]
        require(report["result_sha256"] == saved["result_sha256"], "SPICE report " + name)
        for (cells, steps), row in zip(LEVELS, saved["levels"], strict=True):
            deck, _ = ladder(report, cells, steps)
            label = name if cells == LEVELS[-1][0] else f"{name}-{cells}"
            path = OUT / f"spice/{label}.cir"
            require(
                (cells, steps) == (row["cells"], row["steps_per_rise"])
                and row["points"] > 1000
                and row["deck"] == path.relative_to(OUT).as_posix()
                and row["deck_sha256"] == file_hash(path)
                and _same_circuit(path.read_text(encoding="ascii"), deck),
                "SPICE circuit " + name,
            )
        last = saved["levels"][-1]
        require(len(last["signals"]) == 2, "SPICE recorded signals")
        signals = {}
        t = report["time"]
        for key, item in last["signals"].items():
            errors = [r["signals"][key]["max_abs_error_v"] for r in saved["levels"]]
            require(errors[0] > errors[1] > errors[2] >= 0 and errors[2] < 1e-3, "SPICE refinement")
            if key.startswith("loaded_"):
                series = t["loaded_victim"][key.removeprefix("loaded_") + "_v"]
            else:
                series = t[key + "_v"]
            for level in saved["levels"]:
                result = level["signals"][key]
                spice_trace = np.asarray(result["spice_on_si_grid_v"])
                delta = np.array(series) - spice_trace
                j = int(np.argmax(abs(spice_trace)))
                require(
                    spice_trace.shape == (len(series),)
                    and math.isclose(max(abs(delta)), result["max_abs_error_v"], rel_tol=1e-11)
                    and math.isclose(np.sqrt(np.mean(delta**2)), result["rmse_v"], rel_tol=1e-11)
                    and result["spice_on_si_grid_peak"]
                    == {"time_ps": t["time_ps"][j], "voltage_v": spice_trace[j]},
                    "SPICE waveform " + key,
                )
            i = int(np.argmax(np.abs(series)))
            require(
                item["si_peak"] == {"time_ps": t["time_ps"][i], "voltage_v": series[i]}
                and series[i] * item["spice_raw_peak"]["voltage_v"] > 0
                and 0 <= item["rmse_v"] <= errors[2]
                and abs(series[i] - item["spice_raw_peak"]["voltage_v"]) < 1e-5,
                "SPICE trace " + key,
            )
            signals[key] = errors[-1]
        residuals[name] = signals
    return {"ngspice": spice["ngspice"], "levels": len(LEVELS), "max_wave_difference_v": residuals}


def _timing(code, reports):
    data = read(OUT / "timing.json")
    require(
        data["code_sha256"] == code
        and data["script_sha256"] == file_hash(ROOT / "benchmarks/si_throughput.py")
        and data["input_sha256"] == reports["pair"]["provenance"]["input_sha256"]
        and data["batch_task_sha256"] == reports["pair-wide"]["provenance"]["input_sha256"]
        and data["s_points"] == len(reports["pair"]["sweep"]["frequency_hz"])
        and data["time_samples"] == len(reports["pair"]["time"]["time_ps"]),
        "throughput source",
    )
    for key, count, distinct in [
        ("one_hundred_different_lengths", 100, 100),
        ("one_thousand_different_amplitudes", 1000, 1),
    ]:
        stats = data[key]
        require(
            stats["accepted"] == stats["total"] == count and stats["unique_responses"] == distinct, key
        )
    for key, d in data.items():
        if isinstance(d, dict) and "median_ms" in d:
            require(0 < d["min_ms"] <= d["median_ms"] <= d["max_ms"] and d["repetitions"] >= 5, key)
    return {k: v["median_ms"] for k, v in data.items() if isinstance(v, dict) and "median_ms" in v}


def _viewer(reports, vna):
    prefix, suffix = (
        (ROOT / "tools/si_viewer.template.html").read_text(encoding="utf-8").split("@@SI_DATA@@")
    )
    text = (OUT / "index.html").read_text(encoding="utf-8")
    require(text.startswith(prefix) and text.endswith(suffix), "viewer template")
    data = decode(text[len(prefix) : -len(suffix)])
    require(data["circuit"] and data["circuit"] == circuit_view(), "viewer circuit comparison")
    require(
        data["vna"] == {k: vna[k] for k in ("features", "bands", "curves", "frequency_hz", "transfer")}
        and data["split"] == reports["split"]["quality"],
        "viewer VNA or gap",
    )
    for mode, value, left, right in [
        ("step", "70", "step", "control"),
        ("pair", "280", "pair", "wide"),
        ("sampling", "5", "sampling", "sampling-control"),
    ]:
        require(len(data[mode]) == 3, "viewer controls")
        for i, source in enumerate((left, right)):
            entry = data[mode][value][i]
            expect = compact(reports[source], mode)
            for key, reference in expect.items():
                if isinstance(reference, list):
                    np.testing.assert_allclose(entry[key], reference, atol=1e-14, rtol=1e-13)
                else:
                    require(entry[key] == reference, "viewer nominal " + source + " " + key)
        for rows in data[mode].values():
            require(len(rows) == 2, "viewer comparison")
            for item in rows:
                if mode == "step":
                    peak, metric = max(item["s11"]), "max_s11_abs"
                else:
                    peak = max(map(abs, item["far"])) / 1000
                    metric = "fext_peak_v" if mode == "pair" else "loaded_far_peak_v"
                require(math.isclose(peak, item["metrics"][metric], rel_tol=1e-13), "viewer summary")
    return file_hash(OUT / "index.html")


def audit_si():
    code = si_code_hash()
    schemas = _schemas()
    results = _reports(code, schemas)
    record, vna = _measurements(code)
    return {
        "si_code_sha256": code,
        "si": {
            "examples": {k: v["status"] for k, v in results.items()},
            **_variants(code, results, schemas),
            "touchstone": _touchstone(results),
            "field_references": _fields(code),
            "vna": vna,
            "circuit": _circuit(code, results),
            "timing_medians_ms": _timing(code, results),
            "viewer_sha256": _viewer(results, record),
        },
    }
