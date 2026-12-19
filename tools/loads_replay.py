"""Generate and replay the unknown receiver studies and underlying checks."""

from __future__ import annotations

import argparse
from io import BytesIO
from pathlib import Path

import numpy as np
from benchmarks import (
    loads_circuit,
    loads_direct,
    loads_dominance,
    loads_feedback,
    loads_frequency,
    loads_terminations,
    loads_wave,
)

from pcbphys.loads import LoadCase, LoadStudy, code_hash
from pcbphys.loads.report import RESULT
from pcbphys.loads.stream import RESPONSE, Request, run
from tools.coupling_replay import EX, OUT, REF, ROOT, read, sha, signed, write

SETS = {"band": ("contiguous", "separated"), "spacing": ("partial-4", "partial-4-wide")}


def stream():
    models = [LoadStudy(read(EX / (n + ".json")), base_dir=EX) for n in SETS["spacing"]]
    out = BytesIO()
    counts = run(BytesIO((EX / "loads/requests.jsonl").read_bytes()), out, *models)
    if counts != {"ok": 3, "abstain": 1, "invalid": 0, "total": 4}:
        raise ValueError(counts)
    return out.getvalue()


def studies():
    rows = {}
    passive = read(EX / "loads/passive.load")
    for key, names in SETS.items():
        case = LoadCase.model_validate(read(EX / f"loads/{key}.load"))
        models = [LoadStudy(read(EX / (name + ".json")), base_dir=EX) for name in names]
        comp = models[0].compare(models[1], case)
        RESULT.validate_python(comp)
        caps = np.linspace(case.unknown.min_pf, case.unknown.max_pf, 181)
        records = {}
        for m, name in zip(models, names, strict=True):
            report, rc = m._assess(case)
            RESULT.validate_python(report)
            if rc is None:
                raise ValueError("Load study abstained " + name)
            points = [rc.point(x) for x in caps]
            records[name] = {
                "peak_v_per_v": [x["peak_v_per_v"] for x in points],
                "peak_frequency_hz": [x["frequency_hz"] for x in points],
            }
            if key == "spacing":
                disk = m.evaluate(passive)
                RESULT.validate_python(disk)
                records[name]["passive"] = disk
        rows[key] = {"comparison": comp, "caps_pf": caps.tolist(), "curves": records}
        if key == "spacing":
            shared = models[0].compare(models[1], passive)
            RESULT.validate_python(shared)
            rows[key]["common_passive"] = shared
    return signed(
        {
            "format": "pcbphys.loads.demo/1",
            "hardware_validation": "not_established",
            "script_sha256": sha(Path(__file__)),
            "code_sha256": code_hash(),
            "studies": rows,
            "scope": "Sampled sinusoidal open-circuit voltage transfer. Curves are for display only. The solver maximizes over a continuous capacitance interval at each sampled frequency.",
        }
    )


def _load_curves(s, f, caps):
    """Terminate the observed four-port with three matched ports, far2 variable."""
    receiver = s[:, 3, 3]
    transmitted = s[:, 3, 0] / 2
    if not np.max(abs(receiver)) < 1:
        raise ValueError("Receiver feedback not bounded")
    y = 50 * (1.0e-6 + 2j * np.pi * f[None, :] * caps[:, None] * 1e-12)
    gamma = (1 - y) / (1 + y)
    v = transmitted * (1 + gamma) / (1 - receiver * gamma)
    if not np.isfinite(v).all():
        raise ArithmeticError("Invalid receiver voltages")
    # At rho=1 the image disk touches the origin. Its diameter gives the maximum.
    upper = abs(2 * transmitted) * abs(1 + receiver) / (1 - abs(receiver) ** 2)
    return abs(v).max(axis=1), float(upper.max())


def loaded_wave(raw, reports):
    """Numerical 3D values and model predictions on only their common positive grid."""
    caps = np.linspace(0.5, 5.0, 181)
    f = np.asarray(raw["frequency_hz"])
    cases = {}
    networks = {"model": []}
    for key in SETS["spacing"]:
        sweep = reports[key]["sweep"]
        freq = np.asarray(sweep["frequency_hz"])
        model = np.asarray(sweep["s_real"]) + 1j * np.asarray(sweep["s_imag"])
        idx = np.searchsorted(freq, f)
        np.testing.assert_array_equal(freq[idx], f)
        nominal, max_disk = _load_curves(model[idx], f, caps)
        networks["model"].append(model[idx])
        levels = []
        for row in raw["cases"][key]:
            z = np.array(row["s_ri"])
            s = z[..., 0] + 1j * z[..., 1]
            networks.setdefault(row["mesh"], []).append(s)
            peaks, disk = _load_curves(s, f, caps)
            levels.append(
                {
                    "mesh": row["mesh"],
                    "peaks_v_per_v": peaks.tolist(),
                    "disk_max_v_per_v": disk,
                    "disk_minus_fast_v_per_v": disk - max_disk,
                    "max_absolute_difference_v_per_v": float(abs(peaks - nominal).max()),
                    "max_relative_difference": float((abs(peaks - nominal) / peaks).max()),
                }
            )
        cases[key] = {
            "levels": levels,
            "fast_peaks_v_per_v": nominal.tolist(),
            "fast_disk_max_v_per_v": max_disk,
        }
    narrow, wide = (cases[k] for k in SETS["spacing"])
    ranking = {}
    for a, b in zip(narrow["levels"], wide["levels"], strict=True):
        delta = np.subtract(b["peaks_v_per_v"], a["peaks_v_per_v"])
        ranking[a["mesh"]] = {
            "max_delta_v_per_v": float(delta.max()),
            "min_delta_v_per_v": float(delta.min()),
            "wide_lower_points": int(np.sum(delta < 0)),
        }
    return signed(
        {
            "format": "pcbphys.loads.fullwave/1",
            "hardware_validation": "not_established",
            "multiport_sha256": raw["result_sha256"],
            "common_passive": {k: loads_dominance.ceiling(f, *nets) for k, nets in networks.items()},
            "ratio_check_sha256": sha(Path(loads_dominance.__file__)),
            "sensitivity_check_sha256": sha(Path(loads_wave.__file__)),
            "numerical_sensitivity": loads_wave.compare(f, caps, raw["cases"], SETS["spacing"]),
            "code_sha256": code_hash(),
            "script_sha256": sha(Path(__file__)),
            "frequency_hz": f.tolist(),
            "capacitance_pf": caps.tolist(),
            "cases": cases,
            "ranking": ranking,
            "scope": "Both models restricted to frequencies common to the 3D four-drive record. Match all other ports. Separate worst passive loads, 181 common 1 Mohm parallel C values and a separate check on all 180 intervening closed capacitance intervals. The sensitivity test widens S44 and S41/2 by the sum of mesh and time-cut changes plus 1e-12. Sampled frequencies only. Finite launches included. No discretization bound or hardware.",
        }
    )


def reports():
    return {
        k: read(OUT / (k + ".json")) for k in sorted({row[1] for row in loads_circuit.source.trials()})
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timing", action="store_true")
    parser.add_argument("--multiport", action="store_true")
    args = parser.parse_args()
    r = reports()
    write(ROOT / "docs/loads.task.schema.json", LoadCase.model_json_schema())
    write(ROOT / "docs/loads.result.schema.json", RESULT.json_schema())
    write(ROOT / "docs/loads.stream.request.schema.json", Request.model_json_schema())
    write(ROOT / "docs/loads.stream.result.schema.json", RESPONSE.json_schema())
    (OUT / "loads.jsonl").write_bytes(stream())
    sample = studies()
    write(OUT / "loads.json", sample)
    print(
        "Comparisons", {k: v["comparison"]["status"] for k, v in sample["studies"].items()}, flush=True
    )
    for name, fn in (
        ("direct", loads_direct.benchmark),
        ("ac", loads_circuit.benchmark),
        ("dominance", loads_dominance.benchmark),
    ):
        v = fn(r)
        write(REF / f"loads-{name}.json", v)
        print(name, v["summary"], flush=True)
    if args.multiport:
        raw = read(REF / "multiport.json")
        data = loaded_wave(raw, r)
        write(REF / "loads-wave.json", data)
        print("Finite launches", data["ranking"], flush=True)
        terminations = loads_terminations.benchmark(raw, r)
        write(REF / "termination-results.json", terminations)
        print("36 fixed terminations", terminations["summary"], flush=True)
        refined = loads_frequency.benchmark(raw, r, terminations)
        write(REF / "termination-frequency.json", refined)
        print("Resampled terminations", refined["summary"], flush=True)
    if args.timing:
        t = loads_feedback.benchmark()
        write(OUT / "loads-timing.json", t)
        print("Timing", t["summary"], flush=True)


if __name__ == "__main__":
    main()
