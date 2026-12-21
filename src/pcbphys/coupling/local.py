"""Independent matched four-port screens at local planes on a victim trace."""

from __future__ import annotations

from collections import defaultdict
from math import fsum, hypot

from .schema import CouplingTask
from .solve import code_hash, evaluate


def local_peaks(req, field, part):
    """Port 1 drives the aggressor. Ports 2 and 4 observe the victim."""
    task = CouplingTask(
        format="pcbphys.coupling/1",
        name="Local parallel interval",
        stackup=field,
        sections=[
            {
                "kind": "pair",
                "length_mm": part["length_mm"],
                "gap_mm": part["gap_mm"],
                "widths_mm": [part["aggressor"]["width_mm"], part["width_mm"]],
            }
        ],
        reference_ohm=req.reference_ohm,
        sweep=req.sweep,
        settings=req.crosstalk.settings,
    )
    result, _ = evaluate(task, ".")
    if result["status"] != "ok":
        return {"reasons": result["quality"]["reasons"]}
    metrics = result["metrics"]
    near, far = metrics["next"], metrics["fext"]
    return {
        "next": near,
        "fext": far,
        "peak_abs": max(near["peak_abs"], far["peak_abs"]),
    }


def ranking(segments, excluded):
    segments.sort(key=lambda v: (-v["peak_abs"], v["aggressor"]["net"], v["id"]))
    totals = {}
    for channel in ("next", "fext", "worst"):
        by_net = defaultdict(float)
        for v in segments:
            peak = v["peak_abs"] if channel == "worst" else v[channel]["peak_abs"]
            by_net[v["aggressor"]["net"]] += peak
        totals[channel] = {
            "sum_abs": fsum(by_net.values()),
            "rss_abs": hypot(*by_net.values()),
        }
    return {
        "scope": "independent_local_matched_four_ports",
        "status": ("partial" if segments else "abstain") if excluded else "ok",
        "code_sha256": code_hash(),
        "segments": segments,
        "excluded": excluded,
        "aggregate": totals if segments else None,
        "assumptions": [
            "Sampled |S21| (NEXT) and |S41| (FEXT) per unit incident wave with equal matched ports. Local near ends are start_mm. No physical driver direction inferred.",
            "Lossless, bare conductors and continuous adjacent reference. Independent two-line sections omit other parallel signals, leads, reflections outside each interval and multi-line interactions.",
            "Accepted intervals only. Sum of peak magnitudes assumes aligned phases. Worst uses the larger end per interval. RSS adds same-net peaks first and assumes uncorrelated nets. Neither estimates a measured endpoint voltage.",
        ],
    }
