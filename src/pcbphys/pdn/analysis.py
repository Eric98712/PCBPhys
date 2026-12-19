"""Structured, per-probe sampled evidence. A marker never claims component causality."""

from __future__ import annotations

import hashlib
from functools import lru_cache
from pathlib import Path

import numpy as np

from ..contract import digest
from .cavity import Unsupported, prepare
from .network import _terminate
from .schema import PdnTask
from .sweep import sweep


@lru_cache(maxsize=1)
def _code_hash():
    sha = hashlib.sha256()
    for path in sorted(Path(__file__).parent.glob("*.py")):
        sha.update(path.name.encode())
        sha.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return sha.hexdigest()


def _finite(x):
    return float(x) if np.isfinite(x) else None


def _bands(f, ratio, definite):
    over = ratio > 1
    chunks = np.diff(np.r_[False, over, False].astype(int))
    out = []
    for a, b in zip(np.flatnonzero(chunks == 1), np.flatnonzero(chunks == -1)):
        peak = a + np.argmax(ratio[a:b])
        out.append(
            {
                "first_sample_hz": float(f[a]),
                "last_sample_hz": float(f[b - 1]),
                "previous_in_limit_hz": float(f[a - 1]) if a else None,
                "next_in_limit_hz": float(f[b]) if b < len(f) else None,
                "max_ratio": float(ratio[peak]),
                "peak_ratio_hz": float(f[peak]),
                "over_samples": int(b - a),
                "confirmed_samples": int(definite[a:b].sum()),
            }
        )
    return out


def _probe(job, samples, index, change, curves, native_decision=None):
    probe = job.probes[index]
    f, z = samples.f, samples.z[:, index]
    goal, delta = samples.goals[:, index], samples.delta[:, index]
    mag = np.abs(z)
    ratio = mag / goal
    peak, worst = np.argmax(mag), np.argmax(ratio)
    # The spatial bound excludes floating point error. Also keep a numerical
    # guard at a threshold. This is a tolerance, not an interval proof.
    guard = 1e-8 + 1e-9 * np.maximum(mag, goal)
    margin = mag - delta - guard - goal
    definite = margin > 0
    ambiguous = (mag + delta + guard >= goal) & ~definite
    stable = change <= job.settings.peak_rtol
    verdict = "inconclusive"
    if np.any(definite):
        verdict = "fail"
    elif stable and not np.any(ambiguous):
        verdict = "pass"
    if native_decision is not None:
        # Validate the native verdict from the returned samples before publishing any
        # observations. Ties in the strongest confirmed ratio can differ by an ulp.
        expected, count, witness = native_decision
        if (
            expected != verdict
            or count != int(ambiguous.sum())
            or (witness >= 0) != (verdict == "fail")
            or (
                witness >= 0
                and (not definite[witness] or abs(ratio[witness] / ratio[definite].max() - 1) > 1e-12)
            )
        ):
            raise Unsupported("native_limit_mismatch", "Native and sampled limit checks disagree")
    out = {
        "id": probe.id,
        "drive": probe.drive,
        "observe": probe.observe,
        "kind": "self" if probe.observe == probe.drive else "transfer",
        "verdict": verdict,
        "peak_mohm": float(mag[peak]),
        "peak_hz": float(f[peak]),
        "worst_ratio": float(ratio[worst]),
        "worst_hz": float(f[worst]),
        "at_worst_mohm": float(mag[worst]),
        "at_worst_target_mohm": float(goal[worst]),
        "at_worst_spatial_bound_mohm": _finite(delta[worst]),
        "at_worst_numeric_guard_mohm": float(guard[worst]),
        "peak_stable": bool(stable),
        "ambiguous_samples": int(ambiguous.sum()),
        "sampled_excess_bands": _bands(f, ratio, definite),
    }
    if curves:
        out["curve"] = {
            "real_mohm": z.real.tolist(),
            "imag_mohm": z.imag.tolist(),
            "abs_mohm": mag.tolist(),
            "target_mohm": goal.tolist(),
            "spatial_bound_mohm": [_finite(d) for d in delta],
        }
    marker = None
    if verdict == "fail":
        loc = {p.id: p.at_mm for p in job.ports}
        k = int(np.argmax(np.where(definite, ratio, -np.inf)))
        marker = {
            "type": "impedance_excess",
            "role": "observation",
            "probe_id": probe.id,
            "port": probe.observe,
            "at_mm": loc[probe.observe],
            "drive": probe.drive,
            "drive_mm": loc[probe.drive],
            "layers": job.plane.layers,
            "nets": [job.plane.power_net, job.plane.return_net],
            "frequency_hz": float(f[k]),
            "magnitude_mohm": float(mag[k]),
            "target_mohm": float(goal[k]),
            "ratio": float(ratio[k]),
            "spatial_bound_mohm": float(delta[k]),
            "numeric_guard_mohm": float(guard[k]),
            "root_cause": None,
        }
    return out, marker


def solve(task: PdnTask | dict, *, include_curves: bool = True, solver=_terminate) -> dict:
    """Evaluate a PDN task. Invalid input raises. A model refusal returns status abstain."""
    from ..core import current

    if solver is _terminate and (core := current()) is not None:
        solver = core.pdn
    job = task if isinstance(task, PdnTask) else PdnTask.model_validate(task)
    data = job.model_dump(mode="json")
    report = {
        "format": "pcbphys.pdn.result/1",
        "name": job.name,
        "status": "abstain",
        "verdict": "inconclusive",
        "scope": "sampled_passive_plane_pair",
        "hardware_validation": "not_established",
        "model": "magnetic_edges_uniform_ports_slab_diffusion_constant_tand",
        "task_sha256": digest(data),
        "code_sha256": _code_hash(),
        "backend": getattr(solver, "backend", "numpy" if solver is _terminate else "custom"),
        "task": data,
        "markers": [],
        "probes": [],
    }
    try:
        scanner = getattr(solver, "sweep", None)
        if scanner is None:
            samples, quality, changes = sweep(job, prepare(job), solver)
            decisions = [None] * len(job.probes)
        else:
            samples, quality, changes, decisions = scanner(job)
        probes, markers = [], []
        for i, (change, decision) in enumerate(zip(changes, decisions, strict=True)):
            probe, mark = _probe(job, samples, i, change, include_curves, decision)
            probes.append(probe)
            if mark:
                markers.append(mark)
        report.update(probes=probes, markers=markers)
        if include_curves:
            report["frequency_hz"] = samples.f.tolist()
        report["quality"] = quality
        verdicts = {p["verdict"] for p in report["probes"]}
        if "fail" in verdicts:
            report.update(status="ok", verdict="fail")
        elif verdicts == {"pass"}:
            report.update(status="ok", verdict="pass")
        else:
            report["reason"] = "unresolved_threshold_or_peak"
    except Unsupported as exc:
        report.update(reason=exc.reason, detail=str(exc))
    report["result_sha256"] = digest(report)
    return report
