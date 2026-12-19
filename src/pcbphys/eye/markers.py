"""Separate local impedance checks from remote receive-eye observations."""

from __future__ import annotations

from .schema import EyeTask


def section_reports(model, job: EyeTask, info: dict, values=None) -> list[dict]:
    result = []
    offset = 0.0
    flight = 0.0
    path = info.get("slices")
    for i, (spec, line, coarse, small) in enumerate(
        zip(model.geometry.segments, model.lines, model.coarse, model.small_domain, strict=True)
    ):
        if values is None:
            z, z_coarse, z_small = (
                float(a.z_ohm[job.mode]) * job.channel.lines for a in (line, coarse, small)
            )
            delay = float(line.delay_ps[job.mode])
        else:
            z, z_coarse, z_small, delay = values[i]
        result.append(
            {
                "index": i,
                "offset_mm": offset,
                **spec.model_dump(),
                "flight_ps": delay,
                "entry_flight_ps": flight,
                "nominal_impedance_ohm": z,
                "impedance_error_ohm": abs(z - job.impedance_reference_ohm),
                "impedance_change_ohm": abs(z - z_coarse) + abs(z - z_small),
                "traces": path[i] if path else None,
            }
        )
        offset += spec.length_mm
        flight += delay
    return result


def _check(key: str, value: float, limit: float, change: float, *, section: int | None = None):
    # Classify only if the limit is not straddled by the observed numerical changes.
    margin = limit - value if section is not None else value - limit
    verdict = "pass" if margin >= change else "fail" if margin < -change else "inconclusive"
    return {
        "metric": key,
        "value": value,
        "limit": limit,
        "relation": "<=" if section is not None else ">=",
        "change": change,
        "margin": margin,
        "verdict": verdict,
        "section": section,
    }


def _locations(info: dict, traces: list | None, *, endpoint: bool):
    if not traces:
        return []
    return [
        {
            "layer": info.get("signal_layer"),
            "net": name,
            "uuid": trace["uuid"],
            **(
                {"at_mm": trace["end_mm"]}
                if endpoint
                else {"start_mm": trace["start_mm"], "end_mm": trace["end_mm"]}
            ),
        }
        for trace, name in zip(traces, info["net_names"], strict=True)
    ]


def evaluate_limits(job: EyeTask, metrics: dict, changes: dict, sections: list, info: dict) -> dict:
    lim = job.limits
    observation = {
        "port": "far",
        "offset_mm": sum(s["length_mm"] for s in sections),
        "locations": _locations(info, sections[-1]["traces"], endpoint=True),
    }
    checks = []
    markers = []
    if lim:
        for key, limit in (("height_v", lim.min_height_v), ("width_ui", lim.min_width_ui)):
            if limit is not None:
                checks.append(_check(key, metrics[key], limit, changes[key]))
        failed = [a["metric"] for a in checks if a["verdict"] == "fail"]
        if failed:
            markers.append(
                {
                    "kind": "receiver_observation",
                    "metrics": failed,
                    **observation,
                    "interpretation": "Observed at the far matched port. No causal section is identified.",
                }
            )
        if lim.max_impedance_error_ohm is not None:
            for section in sections:
                check = _check(
                    "impedance_error_ohm",
                    section["impedance_error_ohm"],
                    lim.max_impedance_error_ohm,
                    section["impedance_change_ohm"],
                    section=section["index"],
                )
                checks.append(check)
                if check["verdict"] == "fail":
                    markers.append(
                        {
                            "kind": "section_impedance",
                            "section": section["index"],
                            "offset_mm": section["offset_mm"],
                            "length_mm": section["length_mm"],
                            "locations": _locations(info, section["traces"], endpoint=False),
                            "nominal_impedance_ohm": section["nominal_impedance_ohm"],
                            "impedance_error_ohm": section["impedance_error_ohm"],
                            "limit_ohm": lim.max_impedance_error_ohm,
                            "interpretation": "Local nominal impedance exceeds its allowed deviation. No receiver eye causation is inferred.",
                        }
                    )
    statuses = {a["verdict"] for a in checks}
    verdict = next((v for v in ("fail", "inconclusive", "pass") if v in statuses), "not_evaluated")
    return {"observation": observation, "checks": checks, "markers": markers, "verdict": verdict}
