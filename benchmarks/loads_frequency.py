"""Post-hoc frequency refinement on the same four-drive transients and 36 loads.

Transform the actual probes at 1,121 nested frequencies. Keeping the same time
window cannot improve its information content. The first 141-point challenge is
never overwritten or used to select cases, change thresholds or fit parameters.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import numpy as np
from tools.multilayer_replay import read, sha, signed

from benchmarks import coupling_multiport as multi
from benchmarks import coupling_wave as wave
from benchmarks import loads_terminations as t
from pcbphys.contract import digest
from pcbphys.coupling import solve
from pcbphys.coupling.export import accepted_arrays
from pcbphys.loads import LoadStudy

FACTOR = 8


def _check(ok, msg):
    if not ok:
        raise ValueError(msg)


def _launch(folder, key, level, drive, record_hash, frequencies):
    path = Path(folder) / f"{key}-{level}{'' if drive == 1 else f'-p{drive}'}"
    record = read(path.with_suffix(".json"))
    _check(
        record_hash == sha(path.with_suffix(".json"))
        and record["npz_sha256"] == sha(path.with_suffix(".npz"))
        and record.get("driven_port", 1) == drive
        and record["case"] == key
        and record["geometry"]["mesh"] == level,
        "Different dense-sweep input",
    )
    with np.load(path.with_suffix(".npz"), allow_pickle=False) as h:
        probes = {k: h[k] for k in h}
    # Bound the temporary complex exponential matrix. Every block has the same
    # time origin and uses separate voltage and half-step current clocks.
    blocks = [
        wave.extract(probes, record, frequencies[i : i + 192], drive=drive, include_cut=True)[:4]
        for i in range(0, len(frequencies), 192)
    ]
    return [np.concatenate(x) for x in zip(*blocks, strict=True)]


def matrices(folder, key, row, f, factor=FACTOR):
    _check(
        [r["drive"] for r in row["drives"]] == [1, 2, 3, 4]
        and type(factor) is int
        and factor >= 1
        and len(f) == (len(multi.F) - 1) * factor + 1
        and np.array_equal(f, np.linspace(multi.F[0], multi.F[-1], len(f))),
        "Missing launch or non-nested frequency grid",
    )
    drives = [
        _launch(folder, key, row["mesh"], d["drive"], d["record_sha256"], f) for d in row["drives"]
    ]
    a, b, aa, bb = [np.stack(x, axis=-1) for x in zip(*drives, strict=True)]
    full, _ = multi.recover(a, b)
    short, _ = multi.recover(aa, bb)
    for s, k in ((full, "s_ri"), (short, "s_cut_ri")):
        np.testing.assert_allclose(s[::factor], t._matrix(row, k), rtol=0, atol=1e-11)
    return full, short


def _networks(raw, reports, f, folder):
    studies, nets = [], []
    for name in t.read(t.PLAN)["designs"]:
        model = reports[name]
        _check(raw["model_reports"][name] == model["result_sha256"], "Different baseline")
        sw = {"start_hz": float(f[0]), "stop_hz": float(f[-1]), "points": len(f)}
        job = dict(model["specification"], sweep=sw)
        new = solve(job, base_dir=t.EX)
        grid, fast = accepted_arrays(new)
        old, previous = accepted_arrays(model)
        np.testing.assert_array_equal(grid, f)
        keep = np.searchsorted(old, multi.F)
        np.testing.assert_array_equal(old[keep], multi.F)
        np.testing.assert_allclose(fast[::FACTOR], previous[keep], rtol=0, atol=1e-11)
        studies.append(LoadStudy(job, base_dir=t.EX))
        _, mid, high = raw["cases"][name]
        _check((mid["mesh"], high["mesh"]) == ("medium", "fine"), "Incorrect mesh sequence")
        medium, _ = matrices(folder, name, mid, f)
        fine, cut = matrices(folder, name, high, f)
        nets.append({"model": fast, "medium": medium, "fine": fine, "cut": cut})
    return studies, nets


def _sign(v):
    return t.sign(v, v) or "equal"


def diagnose(first, second):
    _check(first["case"] == second["case"], "Unpaired termination")
    readings = {}
    for end in ("baseline", "candidate"):
        original = first[end]["peaks"]
        refined = second[end]["peaks"]
        changes = {}
        for key in ("model", "fine"):
            old = original[key]["peak_v_per_v"]
            new = refined[key]["peak_v_per_v"]
            _check(new > 0 and new + 1e-9 >= old, "Nested frequency peak unexpectedly decreased")
            changes[key] = {
                "peak_v_per_v": new,
                "frequency_hz": refined[key]["frequency_hz"],
                "increase_v_per_v": new - old,
                "missed_fraction_of_dense": max(0.0, (new - old) / new),
            }
        readings[end] = changes
    # In addition to grid and time-cut changes on the dense array, widen by
    # each board's max *peak* shift from half to full frequency density.
    return {
        "case_sha256": digest(first["case"]),
        "original_comparison_sha256": first["comparison_sha256"],
        "dense_comparison_sha256": second["comparison_sha256"],
        "original_verdict": first["solver_direction"],
        "dense_verdict": second["solver_direction"],
        "dense_reasons": second["solver_reasons"],
        "dense_reference_window_v_per_v": second["reference_window_v_per_v"],
        "dense_reference_direction": second["reference_direction"],
        "dense_comparison": second["comparison"],
        "dense_delta_v_per_v": second["peak_delta_v_per_v"],
        "nominal_fine_flip": _sign(first["peak_delta_v_per_v"]["fine"])
        != _sign(second["peak_delta_v_per_v"]["fine"]),
        "original_vs_dense_reference": t.decision(
            first["solver_direction"], *second["reference_window_v_per_v"]
        ),
        **readings,
    }


def summarize(rows):
    accepted = [r for r in rows if r["original_verdict"]]
    movements = Counter(
        f"{r['original_verdict'] or 'abstain'}_to_{r['dense_verdict'] or 'abstain'}" for r in rows
    )

    def largest(items):
        return {
            key: max(
                (
                    r[side][key]["missed_fraction_of_dense"]
                    for r in items
                    for side in ("baseline", "candidate")
                ),
                default=None,
            )
            for key in ("model", "fine")
        }

    def count(k):
        tally = Counter(row[k] for row in rows)
        return {label: tally[label] for label in t.LABELS}

    return {
        "cases": len(rows),
        "original_resolved": len(accepted),
        "dense_resolved": sum(r["dense_verdict"] is not None for r in rows),
        "nominal_fine_flips": sum(r["nominal_fine_flip"] for r in rows),
        "original_accepted_fine_flips": sum(r["nominal_fine_flip"] for r in accepted),
        "public_decisions": dict(movements),
        "original_vs_dense_reference": count("original_vs_dense_reference"),
        "dense_comparison": count("dense_comparison"),
        "largest_missed_fraction": largest(rows),
        "largest_missed_fraction_original_accepted": largest(accepted),
    }


def peak_window(f, h):
    """Four original intervals around the dense peak, clipped to the recorded band."""
    f, h = np.asarray(f), np.asarray(h)
    size = 4 * FACTOR
    _check(
        f.ndim == 1
        and h.shape == f.shape
        and len(f) > size
        and (len(f) - 1) % FACTOR == 0
        and np.all(np.isfinite(h))
        and np.all(np.isfinite(f))
        and np.all(np.diff(f) > 0)
        and np.all(np.diff(f) == f[1] - f[0]),
        "A nested evenly spaced grid is required",
    )
    k = int(abs(h).argmax())
    centre = ((k + FACTOR // 2) // FACTOR) * FACTOR
    start = min(max(0, centre - size // 2), len(f) - size - 1)
    return {
        "start_index": start,
        "peak_index": k - start,
        "start_hz": float(f[start]),
        "step_hz": float(f[1] - f[0]),
        "magnitude_v_per_v": abs(h[start : start + size + 1]).tolist(),
    }


def benchmark(raw, reports, first, folder=wave.REF / "fdtd"):
    _check(
        sha(t.PLAN) == first["plan_sha256"] == t.PLAN_HASH
        and first["multiport_sha256"] == raw["result_sha256"]
        and first["result_sha256"] == digest({k: v for k, v in first.items() if k != "result_sha256"})
        and first["frequency_hz"] == raw["frequency_hz"] == multi.F.tolist()
        and [r["case"] for r in first["rows"]] == list(t.conditions(t.read(t.PLAN))),
        "The 141-point study must match the 36 frozen terminations",
    )
    f = np.linspace(multi.F[0], multi.F[-1], (len(multi.F) - 1) * FACTOR + 1)
    studies, nets = _networks(raw, reports, f, folder)
    floor = t.read(t.PLAN)["numerical_floor_v_per_v"]
    rows = []
    for old in first["rows"]:
        case = old["case"]
        detailed = t._compare(f, case, studies, nets, floor)
        result = diagnose(old, detailed)
        extra = 0.0
        for net, side in zip(nets, ("baseline", "candidate"), strict=True):
            h, _ = t.nodal(f, net["fine"], case)
            peaks = [float(abs(h[::skip]).max()) for skip in (8, 4, 2, 1)]
            np.testing.assert_allclose(
                peaks[0], old[side]["peaks"]["fine"]["peak_v_per_v"], rtol=0, atol=1e-9
            )
            result[side]["fine"]["nested_peaks_v_per_v"] = peaks
            result[side]["fine"]["peak_window"] = peak_window(f, h)
            extra += peaks[-1] - peaks[-2]
        lo, hi = result["dense_reference_window_v_per_v"]
        bounds = [lo - extra, hi + extra]
        result["last_frequency_allowance_v_per_v"] = extra
        result["expanded_reference_window_v_per_v"] = bounds
        result["original_vs_expanded_reference"] = t.decision(old["solver_direction"], *bounds)
        rows.append(result)
    summary = summarize(rows)
    counts = Counter(r["original_vs_expanded_reference"] for r in rows)
    summary["original_vs_expanded_reference"] = {k: counts[k] for k in t.LABELS}
    return signed(
        {
            "format": "pcbphys.loads.nested-frequencies/1",
            "hardware_validation": "not_established",
            "termination_results_sha256": first["result_sha256"],
            "script_sha256": sha(Path(__file__)),
            "factor": FACTOR,
            "frequency_counts": [141, 281, 561, 1121],
            "frequency_hz": f.tolist(),
            "summary": summary,
            "rows": rows,
            "scope": "Post-hoc resampling of the same finite transients. New DFTs on a denser frequency grid, not interpolation or new launches. Compare original direction with dense numerical network and separately compute the public dense direction. Expanded window adds 561 to 1121 change of each fine peak. No hardware or continuum claim.",
        }
    )
