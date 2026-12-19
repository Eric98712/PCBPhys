"""Traceable two-terminal models, finite scenario sets and typed circuit adapters."""

from __future__ import annotations

from itertools import product
from math import pi, sqrt

import numpy as np

from ..contract import digest
from ..core import current
from ..physics import common
from .catalog import catalog, lookup
from .schema import PARAMETERS, Device, DeviceResult, DeviceTask, Mounting

__all__ = [
    "Device",
    "DeviceTask",
    "apply",
    "catalog",
    "code_hash",
    "lookup",
    "schema_for",
    "solve",
    "verify",
]


def code_hash():
    return common.sources("devices", "bounce", "s4p", "si", "pdn", "planes")


def schema_for(kind):
    return common.schema(kind, DeviceTask, DeviceResult)


def verify(report):
    common.verify(DeviceResult, report, code_hash())
    if digest(report["model"]) != report["model_sha256"]:
        raise ValueError("Device card digest mismatch")


def _check(model, task):
    domain = model.domain
    if model.kind in ("series_rl", "series_rlc") and model.reference_plane == "component_pins":
        if task.mounting is None:
            raise ValueError("Add mounting parasitics explicitly, including a justified zero")
    elif task.mounting is not None:
        raise ValueError("Unexpected mounting or already included in the device")
    reasons = []
    if task.frequencies_hz[0] < domain.min_hz or task.frequencies_hz[-1] > domain.max_hz:
        reasons.append("frequency outside model domain")
    if not domain.min_temp_c <= task.temperature_c <= domain.max_temp_c:
        reasons.append("temperature outside model domain")
    if not domain.min_bias_v <= task.bias_v <= domain.max_bias_v:
        reasons.append("bias outside model domain")
    return reasons


def _scenarios(model, corners, mount):
    def effective(values):
        if mount:
            values["r_mohm"] += mount.r_mohm
            values["l_nh"] += mount.l_nh
            if values["r_mohm"] > 1e9 or values["l_nh"] > 1e6:
                raise ValueError("Mounted values exceed supported impedance range")
        return values

    entries = sorted(model.parameters.items())
    nominal = {k: v.nominal for k, v in entries}
    yield "nominal", effective(nominal.copy())
    if corners:
        endpoints = [["low", "high"] if v.low != v.high else ["nominal"] for k, v in entries]
        for combination in product(*endpoints):
            values = {k: getattr(v, which) for (k, v), which in zip(entries, combination, strict=True)}
            if values != nominal:
                yield (
                    ",".join(f"{k}={which}" for (k, _), which in zip(entries, combination, strict=True)),
                    effective(values),
                )


def _impedance(kind, p, f):
    r = p["r_ohm"] if "r_ohm" in p else p["r_mohm"] * 1e-3
    l = p.get("l_nh", 0) * 1e-9
    c = p.get("c_nf", 0) * 1e-9 + p.get("c_pf", 0) * 1e-12
    if core := current():
        z = core.transients.impedance(tuple(PARAMETERS).index(kind), r, l, c, f)
    else:
        s = 2j * pi * f
        z = r + s * l
        if kind == "series_rlc":
            z += 1 / (s * c)
        if kind == "parallel_rc":
            z = 1 / (1 / r + s * c)
    if not np.isfinite(z).all() or (z.real < 0).any():
        raise ArithmeticError("Nonfinite or non-passive device impedance")
    fs = 1 / (2 * pi * sqrt(l * c)) if kind == "series_rlc" and l else None
    return {
        "z_real_ohm": z.real.tolist(),
        "z_imag_ohm": z.imag.tolist(),
        "series_resonance_hz": fs if fs is not None and f[0] <= fs <= f[-1] else None,
        "in_band_resonance": bool(fs is not None and f[0] <= fs <= f[-1]),
    }


def solve(task, *, base_dir="."):
    task = common.validated(DeviceTask, task)
    model = lookup(task.model)
    reasons = _check(model, task)
    f = np.array(task.frequencies_hz)
    variants = (
        []
        if reasons
        else [
            {"label": label, "effective_parameters": p, **_impedance(model.kind, p, f)}
            for label, p in _scenarios(model, task.corners, task.mounting)
        ]
    )
    return common.finish(
        DeviceResult,
        task,
        code_hash(),
        format="pcbphys.devices.result/1",
        status="abstain" if reasons else "ok",
        model=model.model_dump(),
        model_sha256=digest(model.model_dump()),
        frequencies_hz=task.frequencies_hz,
        temperature_c=task.temperature_c,
        bias_v=task.bias_v,
        mounting=task.mounting.model_dump() if task.mounting else None,
        reasons=reasons,
        variants=variants,
        scope="discrete_scenarios_only",
    )


def apply(job, target, model, *, temperature_c, bias_v, mounting=None, variant="nominal"):
    """Return a checked copy of a circuit task with exactly one named device replaced.

    Resolve directly from the card and recheck the real circuit band. No arbitrary
    dictionary patching, no implicit pin renaming or extrapolation.
    """
    from ..pdn.schema import PdnTask
    from ..planes.schema import PlanesTask
    from ..schema import Job
    from ..si.schema import SiTask

    formats = {
        "pcbphys.dc/1": Job,
        "pcbphys.pdn/1": PdnTask,
        "pcbphys.si/1": SiTask,
        "pcbphys.planes/1": PlanesTask,
    }
    cls = formats.get(job.get("format")) if isinstance(job, dict) else None
    if not cls:
        raise ValueError("Choose a DC, PDN, polygon or SI circuit")
    task = cls.model_validate(job)
    data = task.model_dump(mode="json")
    if cls == PlanesTask:
        task = task.pdn
    card = lookup(model)
    if cls == Job:
        if task.temperature_c != temperature_c:
            raise ValueError("Use the DC task's actual temperature")
        band = [0.0]
    else:
        start, stop = task.sweep.start_hz, task.sweep.stop_hz
        if cls == SiTask and task.edge:
            start, stop = 0.0, max(stop, 2.2e12 / task.edge.rise_ps)
        band = [start, stop]
    request = DeviceTask(
        format="pcbphys.devices/1",
        name="resolve",
        model=card,
        temperature_c=temperature_c,
        bias_v=bias_v,
        frequencies_hz=band,
        mounting=Mounting.model_validate(mounting) if mounting is not None else None,
        corners=variant != "nominal",
    )
    resolved = solve(request)
    if resolved["reasons"]:
        raise ValueError(", ".join(resolved["reasons"]))
    options = {x["label"]: x["effective_parameters"] for x in resolved["variants"]}
    if variant not in options:
        raise ValueError("Unknown scenario, use a label from the device evaluation")
    p = options[variant]
    source = f"{card.id[:56]}@{card.revision[:20]} {card.origin} {resolved['result_sha256']}"
    if cls == SiTask:
        if not task.victim or target not in {"near", "far"} or card.kind != "parallel_rc":
            raise ValueError("Select an existing near or far passive receiver")
        data["victim"][target] = {"resistance_ohm": p["r_ohm"], "capacitance_pf": p["c_pf"]}
        data["victim"]["source"] = f"{target}: {source}, previous {digest(task.victim.model_dump())}"
    else:
        group = "resistors" if cls == Job else "shunts"
        circuit = data["pdn"] if cls == PlanesTask else data
        item = next((x for x in circuit[group] if x["id"] == target), None)
        if not item:
            raise ValueError("Unknown circuit branch")
        expected = (
            "dc_resistor" if cls == Job else {"source": "series_rl", "decap": "series_rlc"}[item["kind"]]
        )
        if card.kind != expected:
            raise ValueError("Model topology does not match the circuit branch")
        item.update({"resistance_ohm": p["r_ohm"]} if cls == Job else p)
        item["source"] = source
    return cls.model_validate(data).model_dump(mode="json")
