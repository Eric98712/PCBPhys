"""Ground motion relative to a named remote return on a passive R+L multiport."""

from itertools import pairwise

import numpy as np

from ..core import current
from ..physics import common
from .polynomial import balance, reference, split
from .schema import BounceResult, BounceTask

__all__ = ["BounceTask", "code_hash", "schema_for", "solve", "verify"]


def code_hash():
    return common.sources("bounce")


def schema_for(kind):
    return common.schema(kind, BounceTask, BounceResult)


def verify(report):
    common.verify(BounceResult, report, code_hash())


def _event(x, column, knots):
    j = int(x[:, column].argmin() if column == 0 else x[:, column].argmax())
    u = float(x[j, column + 1])
    side = "right" if u == 0 else "left" if u == 1 else "interior"
    t = knots[j] + u * (knots[j + 1] - knots[j])
    return {"mv": float(x[j, column]), "time_ns": float(t), "side": side}, j, u


def solve(task, *, base_dir="."):
    task = common.validated(BounceTask, task)
    ports, net = task.ports, task.network
    knots = np.array(sorted({p.time_ns for port in ports if port.drive for p in port.drive.points}))
    dt = np.diff(knots)
    r, l = np.array(net.r_mohm), np.array(net.l_nh)
    a = np.stack([split(p.drive, knots) for p in ports], axis=1)
    core = current()
    solve_rl = core.transients.bounce if core else reference
    v, x = solve_rl(r, l, dt, a)
    error, loss, change = balance(r, l, dt, a, v)
    reasons = []
    if error > 1e-9:
        reasons.append("return network energy balance failed")
    probes, markers = [], []
    max_error = 0.0
    for i, port in enumerate(ports):
        if port.drive and any(
            p.current_a != q.current_a and q.time_ns - p.time_ns < net.min_transition_ns
            for p, q in pairwise(port.drive.points)
        ):
            reasons.append(f"{port.id}: current edge shorter than the declared model domain")
        low = _event(x[:, i], 0, knots)
        high = _event(x[:, i], 2, knots)
        worst, j, u = max((low, high), key=lambda item: (abs(item[0]["mv"]), -item[0]["time_ns"]))
        amps = a[j] @ np.array([1, u, u * u, u**3])
        slope = (a[j] @ np.array([0, 1, 2 * u, 3 * u * u])) / dt[j]
        parts = [
            {
                "drive": p.id,
                "current_a": float(amps[k]),
                "slope_a_per_ns": float(slope[k]),
                "resistive_mv": float(r[i, k] * amps[k]),
                "inductive_mv": float(1000 * l[i, k] * slope[k]),
            }
            for k, p in enumerate(ports)
            if p.drive
        ]
        check = sum(p["resistive_mv"] + p["inductive_mv"] for p in parts)
        err = abs(check - worst["mv"])
        max_error = max(max_error, err)
        if err > 1e-8 * (1 + abs(worst["mv"])):
            reasons.append(f"{port.id}: peak decomposition failed")
        pos = {"at_mm": port.at_mm, "layer": port.layer, "limit_mv": port.limit_mv}
        margin = port.limit_mv - abs(worst["mv"])
        probes.append(
            {
                "id": port.id,
                **pos,
                "minimum": low[0],
                "maximum": high[0],
                "worst": worst,
                "margin_mv": margin,
                "contributions": parts,
                "reference_current_a": -float(amps.sum()),
            }
        )
        if margin < 0:
            markers.append({"kind": "ground_bounce", "port": port.id, **pos, "event": worst})
    waveform = None
    if task.include_waveform:
        waveform = {
            "ports": [p.id for p in ports],
            "knots_ns": knots.tolist(),
            "voltage_mv": v.tolist(),
            "basis": "ascending powers of u=(t-t0)/(t1-t0)",
        }
    return common.finish(
        BounceResult,
        task,
        code_hash(),
        format="pcbphys.bounce.result/1",
        status="abstain" if reasons else "ok",
        verdict="abstain" if reasons else "fail" if markers else "pass",
        reference=net.reference,
        model_source=net.source,
        quality={
            "passed": not reasons,
            "reasons": reasons,
            "intervals": len(dt),
            "energy_balance_relative": error,
            "resistive_loss_nj": loss,
            "stored_change_nj": change,
            "max_contribution_error_mv": max_error,
        },
        probes=probes,
        markers=[] if reasons else markers,
        waveform=waveform,
    )
