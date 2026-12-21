"""Verify 0.7 evidence on a checkout without requiring a compiler, ngspice or a VNA."""

from __future__ import annotations

import math
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from statistics import median

import numpy as np
from benchmarks.calibration_reference import winding_task
from benchmarks.external.route_spice import _deck
from benchmarks.magnetic_reference import CASES as MAGNETIC_CASES

from pcbphys import board, calibration, physics
from pcbphys.board.report import render_html
from pcbphys.contract import decode, digest
from pcbphys.si.export import accepted_arrays
from tools.physics_replay import DEST, EX, _file_sha, fingerprints, fit_example

FEATURES = (
    "jlceda_s_parameters",
    "jlceda_ir_drop",
    "same_board_report",
    "critical_nets",
    "polygon_plane_pair",
    "resonance_sensitivity",
    "steady_heat",
    "thermal_resistance",
    "electrothermal_feedback",
    "ground_bounce",
    "equivalent_devices",
    "emi_screen",
    "measurement_calibration",
)


def require(value, reason):
    if not value:
        raise ValueError(f"Physics evidence mismatch: {reason}")


def _signed(data):
    return digest({k: v for k, v in data.items() if k != "result_sha256"}) == data["result_sha256"]


def _rows(folder, identity):
    lines = (folder / "responses.jsonl").read_bytes().splitlines()
    inputs = (EX / "physics.jsonl").read_bytes().splitlines()
    require(len(lines) == len(inputs) == 8, "batch count")
    output = {}
    for raw, example in zip(lines, inputs, strict=True):
        row, request = decode(raw), decode(example)
        task = decode((EX / request["task"]).read_bytes())
        kind = physics.FORMATS[task["format"]]
        api = import_module("pcbphys." + kind)
        require(_signed(row) and row["id"] == request["id"] and row["kind"] == kind, "batch identity")
        require(row["status"] == "ok" and row["summary"] is True, "batch status")
        require(
            row["backend"] == ("python/grouped" if kind == "calibration" else identity), "batch backend"
        )
        require(
            row["task_sha256"] == digest(task) and row["solver_sha256"] == api.code_hash(),
            "request revision",
        )
        require(row["physics_sha256"] == physics.code_hash(), "stale batch")
        output[row["id"]] = row
    return output


def _board_evidence(record, folder, items):
    mixed = decode((folder / "mixed.json").read_bytes())
    require(
        _signed(mixed) and mixed["result_sha256"] == items["mixed"]["report_sha256"], "same-board report"
    )
    require(
        (folder / "mixed.html").read_text(encoding="utf8") == render_html(mixed),
        "offline board rendering",
    )
    require(len(mixed["markers"]) == 7 and len(mixed["analyses"]) == 4, "same-board checks")
    require(mixed["discovery"]["mode"] == "heuristic_review_only", "net ranking scope")
    names = {n["net"] for n in mixed["critical_nets"]}
    require({"ADC_SENSE", "GND", "SPI_CLK", "USB_D+", "USB_D-"} <= names, "net ranking")
    physical = sha256((EX / "board/Mixed.epcb2").read_bytes()).hexdigest()
    require(
        mixed["board"]["board_sha256"] == physical
        and all(a["board_sha256"] == physical for a in mixed["analyses"].values()),
        "board bytes",
    )
    f, s = accepted_arrays(mixed["analyses"]["channel"]["result"])
    actual = np.loadtxt(folder / "mixed.s2p", comments=("!", "#"))
    require(actual.shape == (len(f), 9) and np.array_equal(actual[:, 0], f), "Touchstone frequency")
    matrix = (actual[:, 1::2] + 1j * actual[:, 2::2]).reshape(-1, 2, 2).transpose(0, 2, 1)
    require(np.array_equal(s, matrix), "two-port order")
    # Touchstone 1.x, four 4-port rows per frequency.
    raw = (folder / "kicad.s4p").read_text(encoding="ascii")
    require("! Ports: near1, near2, far1, far2" in raw, "four-port order")
    require(len([x for x in raw.splitlines() if x and x[0] not in "#!"]) % 4 == 0, "four-port rows")
    for data in record["board"].values():
        require(data["hardware_validation"] == "not_established", "board scope")
        ref = data["external_model"]
        require(
            len(ref["sections"]) == 3
            and max(s["abs_relative_z_difference"] for s in ref["sections"]) < 0.002,
            "Hammerstad-Jensen",
        )
        require(ref["max_abs_delta_s11"] < 0.005 and ref["max_abs_delta_s21"] < 0.011, "ABCD")
        for branch in ("bar", "barrel"):
            require(data[branch]["abs_relative_difference"] < 1e-8, "bar or barrel")
        for timing in data["timings"].values():
            require(0 < timing["min_ms"] <= timing["median_ms"] <= timing["max_ms"], "board timing")


def _thermal(record):
    for method in ("reference", "cpp17"):
        r = record["thermal"][method]
        require(r["hardware_validation"] == "not_established", "thermal scope")
        require(
            r["cosine_modes_per_axis"] == 1024 and r["cosine_512_to_1024_change_k_per_w"] < 1e-5,
            "thermal reference convergence",
        )
        errors = [x["max_abs_error_k_per_w"] for x in r["refinement"]]
        require(
            len(errors) == 5 and errors[-1] < 0.05 and errors[-1] < errors[-2] * 0.35,
            "thermal resistance",
        )
        require(r["strip_error_k"] < 1e-7 and r["strip_error_w"] < 1e-9, "electrothermal fixed point")
    ref, cpp = (record["thermal"][k]["kicad_regression"] for k in ("reference", "cpp17"))
    require([v["example"] for v in ref] == ["kicad-via", "supply-4", "supply-6"], "layer examples")
    for a, b in zip(ref, cpp, strict=True):
        require(
            a["example"] == b["example"]
            and abs(a["peak_c"] - b["peak_c"]) < 1e-6
            and abs(a["joule_w"] - b["joule_w"]) < 1e-8
            and a["iterations"] == b["iterations"],
            "thermal parity",
        )


def _planes(record, batch):
    p = record["planes"]
    require(p["hardware_validation"] == "not_established", "plane scope")
    require(abs(p["uniform_frequency_log_slope_l"] + 0.5) < 1e-6, "analytic peak slope")
    require(p["uniform_max_relative_complex_difference"] < 1e-7, "uniform port")
    peaks = p["rectangle_peak"]
    require(
        abs(peaks["fem"]["peak_hz"] / peaks["cosine"]["peak_hz"] - 1) < 0.0001, "rectangular resonance"
    )
    fine = p["refined_polygon_vs_0_25_mm_staircase"]
    require(
        len(fine) == 3 and max(q["max_relative_complex_difference"] for q in fine) < 0.006, "polygon KCL"
    )
    variables = {v["parameter"]: v for v in batch["sensitivity"]["result"]["sensitivity"]["variables"]}
    require(
        variables["r_mohm"]["frequency"]["status"] == "abstain"
        and abs(variables["c_nf"]["frequency"]["log_slope"] + 0.508) < 0.005,
        "sensitivity refusal",
    )
    for data in record["selected_frequencies"].values():
        series = data["runtime_ms"]
        require(
            data["shape"] == [3, 5, 5]
            and len(series) == 31
            and min(series) > 0
            and median(series) == data["median_ms"]
            and math.isclose(float(np.percentile(series, 95)), data["p95_ms"], rel_tol=1e-12),
            "selected-frequency timings",
        )


def _transients(record, rows):
    r = record["transients"]
    require(_signed(r) and r["hardware_validation"] == "not_established", "return reference")
    require([x["step_ps"] for x in r["transient"]] == [5, 2, 1], "ngspice grid")
    fine = r["transient"][-1]
    require(
        fine["samples"] >= 10000
        and fine["max_peak_error_mv"] < 0.001
        and fine["max_trough_error_mv"] < 0.001
        and fine["rms_waveform_error_mv"] < 0.003
        and fine["max_waveform_error_mv"] < 0.2,
        "ngspice transient",
    )
    peak = rows["return"]["result"]["markers"][0]
    require(
        peak["port"] == "ADC.GND" and abs(peak["event"]["mv"] - r["adc_peak_mv"]) < 1e-10, "quiet return"
    )
    require(
        r["field"]["loop_max_relative_error"] < 1e-8 and r["field"]["element_max_relative_error"] < 1e-8,
        "prescribed-current field",
    )
    require(
        rows["radiation"]["result"]["compliance"] == "not_assessed"
        and rows["radiation"]["result"]["verdict"] == "risk",
        "EMI scope",
    )
    fit = record["devices"]
    require(_signed(fit) and fit["scope"] == "interleaved_frequencies_of_one_capture", "device scope")
    fresh = fit_example()
    require(
        fit["holdout_max_relative_error"] < 1e-9
        and fit["model"]["data_sha256"] == fresh["model"]["data_sha256"],
        "one-port fit",
    )
    for k, row in fit["model"]["parameters"].items():
        require(
            math.isclose(row["nominal"], fresh["model"]["parameters"][k]["nominal"], rel_tol=1e-9),
            "equivalent parameter",
        )


def _routes(record):
    r = record["routes"]
    require(
        _signed(r)
        and r["format"] == "pcbphys.route.spice/1"
        and r["hardware_validation"] == "not_established"
        and r["ngspice_version"] == record["transients"]["ngspice"]
        and set(r["examples"]) == {"tree", "via-route"},
        "route reference scope",
    )
    for stem, count in (("tree", 6), ("via-route", 2)):
        e = r["examples"][stem]
        task = board.load_task(EX / "board/assembly" / (stem + ".json"))
        fresh = board.solve(task, base_dir=EX / "board/assembly")
        result = fresh["analyses"]["path"]["result"]
        require(
            fresh["status"] == e["status"] == "ok"
            and e["board_sha256"] == fresh["board"]["board_sha256"]
            and e["board_code_sha256"] == board.code_hash()
            and e["request_sha256"] == digest(task.model_dump())
            and e["backend"] == record["backend"]
            and e["windows"] == count == result["summary"]["windows_ok"],
            "route fixtures",
        )
        require(
            e["ac_points_per_direction"] == 200
            and e["deck_sha256"]
            == [sha256(_deck(stem, i, e["z0_ohm"], e["ps_per_mm"]).encode()).hexdigest() for i in (1, 2)]
            and all(
                math.isclose(e["circuit_metrics"][k], v, rel_tol=1e-7, abs_tol=1e-9)
                for k, v in result["circuit"]["metrics"].items()
            ),
            "route AC model",
        )
        errors = np.asarray(e["max_abs_ac_by_port"])
        require(
            errors.shape == (2, 2)
            and np.min(errors) >= 0
            and e["dc_closed_form_max_abs"] >= 0
            and max(e["dc_closed_form_max_abs"], np.max(errors)) == e["max_abs"] <= 1e-8,
            "route AC discrepancy",
        )


def _measurements(record):
    data = record["hardware"]
    require(_signed(data) and data["scope"] == "published_holdouts_only", "measurement scope")
    task = winding_task()
    require(task == decode((EX / "calibration/windings.json").read_bytes()), "published prediction plan")
    r = calibration.solve(task)
    require(
        data["windings"] == r
        and r["holdout"]["specimens"] == 3
        and r["holdout"]["groups"] == 1
        and r["holdout"]["after"]["mape_pct"] < 2
        and r["automatic_application"] is False,
        "winding holdout",
    )
    require(
        data["csv_sha256"]
        == sha256((EX.parent / "benchmarks/data/windings.csv").read_bytes()).hexdigest(),
        "original resistance table",
    )
    vna = data["vna"]
    source = EX.parent / "validation/measurements/mtrl"
    meta = (source / "provenance.json").read_bytes()
    require(vna["manifest_sha256"] == sha256(meta).hexdigest(), "VNA provenance")
    for name, expected in decode(meta)["files_sha256"].items():
        require(sha256((source / name).read_bytes()).hexdigest() == expected, "VNA raw data")
    require(vna["fit_line_mm"] == [0.0, 2.5, 10.0, 15.0] and vna["holdout_line_mm"] == 50.0, "VNA split")
    require([v["points"] for v in vna["bands"]] == [119, 160], "VNA band")
    low = vna["bands"][0]["transfer"]
    require(
        0 < low["magnitude_mae_db"] < 0.03 and 0 < low["wrapped_phase_mae_deg"] < 2.0, "VNA transfer"
    )


def _magnetic(record):
    study = record["magnetic"]
    integrals = study["integrals"]
    require(
        study["scope"] == "board_partial_inductance_frozen_dc"
        and study["hardware_validation"] == "not_established"
        and study["backend"] == record["backend"]
        and integrals["order"] == ["strip_self", "coplanar_mutual", "broadside_mutual", "split_barrel"],
        "magnetic scope",
    )
    independent = np.asarray(integrals["independent_nh"])
    computed = np.asarray(integrals["computed_nh"])
    target = [20.1041619051, 11.0076732221, 16.4049315865, 0.677783927374]
    require(
        independent.shape == computed.shape == (4,)
        and np.allclose(independent, target, rtol=1e-9, atol=1e-12)
        and math.isclose(
            integrals["max_relative_error"], np.max(abs(computed / independent - 1)), abs_tol=1e-14
        )
        and 0 <= integrals["max_relative_error"] < 2e-6
        and 0 <= integrals["sparse_max_abs_nh"] < 5e-6,
        "magnetic integral",
    )
    # The six-layer reference meshes only the driven net. The dormant ground
    # plane used to change DC mesh allocation. The import parity test compares
    # the two geometry paths at equal scope and checks the refined response.
    for name, count, diagonal in zip(
        MAGNETIC_CASES, [2, 4, 6], [36.394054, 59.355467, 32.469010], strict=True
    ):
        a, b = study["python"][name], study["cpp17"][name]
        task = board.load_task(EX / f"board/{name}.json")
        source = sha256((EX / "board" / task.project).read_bytes()).hexdigest()
        require(
            a["layers"] == b["layers"] == count
            and a["board_sha256"] == b["board_sha256"] == source
            and a["status"] == b["status"] == "ok"
            and a["verdict"] == b["verdict"] == ("pass" if count == 4 else "not_evaluated")
            and a["projection"] == "geos_clip"
            and b["projection"] == "cpp17_clip",
            "magnetic fixture",
        )
        spec = next(iter(task.analyses.values()))
        weights = np.array([[v.get(p.id, 0) for p in spec.ports] for v in spec.drives.values()])
        matrix = np.array(a["partial_nh"])
        require(
            matrix.shape == (len(spec.ports), len(spec.ports))
            and np.allclose(np.diag(matrix), diagonal, rtol=1e-6)
            and np.allclose(matrix, matrix.T)
            and np.linalg.eigvalsh(matrix).min() > 0
            and (count != 4 or math.isclose(matrix[0, 1], 36.384004, rel_tol=1e-6))
            and np.allclose(weights @ matrix @ weights.T, a["mode_nh"], atol=1e-10)
            and math.isclose(
                a["axial_nh"][0][0], {2: 0.3560912, 4: 0.0, 6: 0.65685555}[count], abs_tol=1e-6
            )
            and all(
                np.allclose(a[key], b[key], rtol=1e-6, atol=1e-8)
                for key in ("partial_nh", "mode_nh", "dc_resistance_ohm", "axial_nh", "max_change_nh")
            )
            and 0 <= a["max_change_nh"] < 0.05,
            "magnetic matrix",
        )


def verify(record, folder=DEST):
    require(_signed(record) and record["format"] == "pcbphys.physics.reference/1", "reference digest")
    require(record["fingerprints"] == fingerprints(), "sources or inputs")
    require(record["outputs"] == _file_sha(folder), "detached outputs")
    core = decode((EX.parent / "artifacts/core/signal.json").read_bytes())["backend"]
    require(
        core
        == record["backend"]
        == record["thermal"]["cpp17"]["backend"]
        == record["board"]["cpp17"]["backend"]
        == record["transients"]["backend"]
        == record["planes"]["backend"],
        "shared core",
    )
    rows = _rows(folder, core)
    _board_evidence(record, folder, rows)
    _thermal(record)
    _planes(record, rows)
    _transients(record, rows)
    _measurements(record)
    _routes(record)
    _magnetic(record)
    return {
        "physics_code_sha256": physics.code_hash(),
        "physics": {
            "features": list(FEATURES),
            "batch": len(rows),
            "route_fixtures": len(record["routes"]["examples"]),
            "magnetic_fixtures": len(record["magnetic"]["cpp17"]),
            "evidence_sha256": record["result_sha256"],
            "backend": core,
            "hardware_scope": "published_kit_and_windings_only",
        },
    }


def audit_physics():
    return verify(decode((Path(DEST) / "reference.json").read_bytes()))
