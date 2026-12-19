"""Compare full native sweeps, same-frequency NumPy solves and analytic fixtures."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

from benchmarks import pdn_backend
from benchmarks.external import pdn_reference as ref
from pcbphys.contract import digest
from pcbphys.pdn import PdnTask, impedance, load_task, solve
from pcbphys.pdn.analysis import _code_hash
from pcbphys.pdn.native import NativeTermination
from pcbphys.pdn.sweep import target

JOBS = pdn_backend.JOBS
CAP = 8.8541878188e-12 * 4.1 * 0.064 * 0.044 / 0.00015


def sources():
    hashes = pdn_backend.sources()
    for file in (Path(__file__), Path(ref.__file__)):
        hashes[file.name] = hashlib.sha256(file.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    return hashes


def uniform(base):
    data = base.model_dump()
    data["plane"]["tan_delta"] = 0
    data["ports"] = [{"id": "A", "at_mm": [42, 32], "size_mm": [64, 44]}]
    data["shunts"] = []
    data["probes"] = [{"id": "self", "drive": "A", "observe": "A", "target_mohm": 1e9}]
    data["sweep"]["start_hz"] = 1e6
    return data


def fixtures():
    """Deterministic synthetic inputs. No design files are written."""
    base = load_task(JOBS / "shared.pdn")
    for name in ("budget", "shared", "cavity"):
        yield name, load_task(JOBS / (name + ".pdn"))
    for count in range(1, 17):
        yield f"ports-{count}", pdn_backend.synthetic(count)
    for i in range(8):
        for j in range(8):
            d = base.model_dump()
            d["plane"].update(
                er=3.2 + 0.22 * i,
                dielectric_mm=0.08 + 0.03 * i,
                tan_delta=0.002 + 0.003 * i,
                copper_um=[17.5 + 2 * i, 35],
            )
            d["ports"][2]["at_mm"] = [35 + 2 * i, 46 - 0.5 * i]
            d["shunts"][2].update(c_nf=45 + 15 * j, l_nh=0.22 + 0.15 * (7 - j), r_mohm=3 + 2 * j)
            d["shunts"][0]["l_nh"] = (0, 0.55, 1.8, 3.5)[i % 4]
            d["shunts"][1]["l_nh"] = (0, 0.5, 1.1, 2.2)[j % 4]
            d["sweep"].update(points_per_decade=(16, 23, 37, 64)[j % 4], stop_hz=6e7)
            d["probes"][0]["budget_mv"] = (40, 1400)[j % 2]
            limit = (25, 1600)[j % 2]
            curve = [
                {"hz": hz, "mohm": v * limit}
                for hz, v in [(1e4, 1), (2.2e6, 0.7), (1.17e7, 1.25), (6e7, 2)]
            ]
            d["probes"][1]["target_mohm"] = curve
            d["probes"].append(dict(d["probes"][1], id="reverse", drive="SENSE", observe="LOAD"))
            yield f"corners-{i}-{j}", PdnTask.model_validate(d)
    for key, loaded in (("open", False), ("loaded", True)):
        job = ref.stripes(base, loaded=loaded)
        d = job.model_dump()
        d["probes"] = [
            {"id": f"{i.id}_{j.id}", "observe": i.id, "drive": j.id, "target_mohm": 100}
            for i in job.ports
            for j in job.ports
        ]
        yield "stripe-" + key, PdnTask.model_validate(d)
    for ppd in (16, 17, 21, 64):
        d = uniform(base)
        d["sweep"]["points_per_decade"] = ppd
        d["shunts"] = [dict(base.shunts[0].model_dump(), port="A", r_mohm=1e-4, l_nh=1000)]
        yield f"narrow-{ppd}", PdnTask.model_validate(d)
    for index, offset in enumerate((-1e-5, -1e-8, -1e-10, 0, 1e-10, 1e-8, 1e-5, 1e-2)):
        d = uniform(base)
        d["probes"][0]["target_mohm"] = (1 + offset) * 1e3 / (math.tau * 1e6 * CAP)
        yield f"edge-{index}", PdnTask.model_validate(d)
    for kind in ("thin", "port", "modes"):
        d = base.model_dump()
        if kind == "thin":
            d["plane"]["dielectric_mm"] = 3
        elif kind == "port":
            d["ports"][1]["size_mm"] = [0.1, 1.6]
        else:
            d["sweep"]["stop_hz"] = 1e10
            d["settings"]["modes"] = 16
        yield f"exclude-{kind}", PdnTask.model_validate(d)


def _require(ok, context):
    if not ok:
        raise ArithmeticError(f"Adaptive comparison failed: {context}")


def _positions(r):
    return [(m["probe_id"], m["port"], m["at_mm"], m["drive"], m["drive_mm"]) for m in r["markers"]]


def _states(z, delta, goal):
    mag = np.abs(z)
    guard = 1e-8 + 1e-9 * np.maximum(mag, goal)
    return np.where(mag - delta - guard > goal, 1, np.where(mag + delta + guard < goal, -1, 0))


def _grid(job, hz):
    # A sweep may contain more points than a single matrix evaluation.
    ids = [p.id for p in job.ports]
    i = [ids.index(p.observe) for p in job.probes]
    j = [ids.index(p.drive) for p in job.probes]
    zs, bounds = [], []
    for start in range(0, len(hz), 512):
        r = impedance(job, hz[start : start + 512])
        _require(r.accepted, "NumPy matrix")
        zs.append(r.z_ohm[:, i, j] * 1e3)
        bounds.append(r.truncation_ohm[:, i, j] * 1e3)
    return np.vstack(zs), np.vstack(bounds), np.column_stack([target(p, hz) for p in job.probes])


def compare(name, job, backend):
    """The searches may choose different grids. Check both decisions and all native samples."""
    a = solve(job, include_curves=False)
    b = solve(job, solver=backend)
    keys = ("status", "verdict", "reason", "task_sha256")
    _require(all(a.get(k) == b.get(k) for k in keys), name + " result")
    _require(_positions(a) == _positions(b), name + " observation")
    record = {
        "id": name,
        "task_sha256": b["task_sha256"],
        "verdict": b["verdict"],
        "markers": len(b["markers"]),
        "probes": len(b["probes"]),
    }
    if name.startswith("exclude-"):
        _require(b["status"] == "abstain" and not b["markers"] and not b["probes"], name)
        return dict(record, reason=b["reason"])
    _require(b["quality"]["frequency_backend"] == "cpp17_adaptive_v1", name + " frequency backend")
    errors = []
    for p, q in zip(a["probes"], b["probes"], strict=True):
        _require(p["verdict"] == q["verdict"], name + " verdict " + p["id"])
        _require(p["peak_stable"] == q["peak_stable"], name + " stability")
        errors.extend(abs(p[k] / q[k] - 1) for k in ("peak_mohm", "worst_ratio"))
    hz = np.array(b["frequency_hz"])
    curves = [p["curve"] for p in b["probes"]]
    z = np.column_stack([np.array(c["real_mohm"]) + 1j * np.array(c["imag_mohm"]) for c in curves])
    goal = np.column_stack([c["target_mohm"] for c in curves])
    delta = np.column_stack(
        [[np.inf if x is None else x for x in c["spatial_bound_mohm"]] for c in curves]
    )
    expected, bounds, targets = _grid(job, hz)
    narrow = name.startswith("narrow-")
    np.testing.assert_allclose(goal, targets, rtol=1e-12, atol=0, err_msg=name)
    np.testing.assert_allclose(z, expected, rtol=2e-6 if narrow else 2e-9, atol=1e-8, err_msg=name)
    np.testing.assert_allclose(delta, bounds, rtol=1e-5 if narrow else 1e-7, atol=1e-8, err_msg=name)
    states = _states(z, delta, goal)
    np.testing.assert_array_equal(states, _states(expected, bounds, targets), err_msg=name)
    _require(max(errors) < (2e-5 if narrow else 2e-7), name + " peak and limit ratio")
    record.update(
        points=[a["quality"]["points"], len(hz)],
        matched_limits=int(states.size),
        max_complex_difference_ohm=float(np.max(abs(z - expected))) * 1e-3,
        max_relative_complex_difference=float(
            np.max(abs(z - expected) / np.maximum(abs(expected), 1e-300))
        ),
        peak_or_ratio_relative_difference=max(errors),
    )
    if name.startswith("stripe-"):
        exact = np.asarray([ref.stripe_exact(job, f) for f in hz]).reshape(z.shape)
        check = ref.errors(z * 1e-3, exact)
        _require(check["max_relative_complex_difference"] < 1e-5, name + " exact")
        excess = np.max(np.abs(z * 1e-3 - exact) - delta * 1e-3)
        _require(excess < 1e-10, name + " spatial estimate")
        record["analytic"] = dict(check, max_excess_over_spatial_bound_ohm=float(excess))
    if narrow:
        f0 = 1 / (math.tau * math.sqrt(1e-6 * CAP))
        p = b["probes"][0]
        _require(p["verdict"] == "fail" and p["peak_stable"], name + " missed LC")
        _require(
            abs(p["peak_hz"] / f0 - 1) < 2e-10 and abs(p["peak_mohm"] * CAP / 1e4 - 1) < 2e-5,
            name + " LC",
        )
        record.update(peak_hz=p["peak_hz"], peak_mohm=p["peak_mohm"])
    if name.startswith("edge-"):
        e = ("fail", "fail", "inconclusive", "inconclusive", "inconclusive", "pass", "pass", "pass")
        _require(b["verdict"] == e[int(name.split("-")[1])], name + " guarded threshold")
    return record


def run(library):
    backend = NativeTermination(library)
    if backend.sweep is None:
        raise ValueError("The library needs the adaptive extension")
    cases = [compare(name, job, backend) for name, job in fixtures()]
    result = {
        "format": "pcbphys.pdn.adaptive/1",
        "native": backend.backend,
        "scope": "Synthetic passive plane pairs. NumPy is an implementation check. Stripe and uniform structures have independent analytic limits. No band-wide proof or hardware measurements.",
        "source_sha256": sources(),
        "code_sha256": _code_hash(),
        "verdicts": dict(Counter(r["verdict"] for r in cases)),
        "probes": sum(r["probes"] for r in cases),
        "matched_limits": sum(r.get("matched_limits", 0) for r in cases),
        "matched_observations": sum(r["markers"] for r in cases),
        "cases": cases,
    }
    result["result_sha256"] = digest(result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, required=True, help="Trusted local PDN library")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    path = args.out
    if path and (
        path.suffix.lower() != ".json"
        or path.exists()
        or path.resolve().is_relative_to(JOBS.parent.resolve())
    ):
        parser.error("Choose a new JSON file outside the example projects")
    text = json.dumps(run(args.library), indent=2, allow_nan=False) + "\n"
    if path:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("x", encoding="utf-8", newline="\n") as f:
            f.write(text)
    else:
        print(text, end="")
