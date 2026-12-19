"""Exact corner reduction for independent, finite, positive lumped DC resistors.

For a fixed circuit and one varying conductance, any linear voltage reading
is a linear-fractional function without poles. A branch current (including
one on the varying resistor) has this property too. Hence signed extrema
over a Cartesian product occur at vertices. The absolute maximum is one of
the signed extrema. Discretization is handled by two matrix energy bounds.
"""

from __future__ import annotations

from itertools import product
from pathlib import Path
from typing import Literal, Self

import numpy as np
from pydantic import Field, model_validator

from .contract import digest
from .enclosure import enclose
from .evaluate import _code_hash, solve
from .limits import EnclosedNetwork, _column_extrema
from .ranges import Interval, RangeSpec
from .schema import Job, Name, Spec, load_job


class ResistorSpec(Spec):
    format: Literal["pcbphys.dc.resistor-range/1"]
    source: Name
    resistance_ohm: dict[Name, Interval] = Field(min_length=1, max_length=10)
    operating: RangeSpec

    @model_validator(mode="after")
    def finite_intervals(self) -> Self:
        for name, (a, b) in self.resistance_ohm.items():
            if not 0 < a <= b:
                raise ValueError(f"{name}: resistor bounds require 0 < minimum <= maximum")
        return self


def _spec(spec):
    return ResistorSpec.model_validate(spec.model_dump() if isinstance(spec, ResistorSpec) else spec)


def prepare_resistors(
    job: Job | dict, spec: ResistorSpec | dict, *, base_dir: str | Path = ".", extra_levels: int = 0
) -> dict:
    """Solve at the largest declared resistances with an extra drive per branch."""
    spec = _spec(spec)
    job = Job.model_validate(job.model_dump() if isinstance(job, Job) else job)
    data = job.model_dump()
    resistors = {r["id"]: r for r in data["resistors"]}
    if set(spec.resistance_ohm) - resistors.keys():
        raise ValueError("Every resistor id must refer to a declared lumped resistor")
    if set(spec.operating.currents_a) != {p.id for p in job.ports}:
        raise ValueError("Every port needs a current interval")
    names = {o.id for o in job.observations}
    ids = sorted({t.id for t in spec.operating.targets})
    if set(ids) - names:
        raise ValueError("Unknown observation in resistor specification")
    refs = {o.id for o in job.observations if o.kelvin}
    if any(t.kind == "kelvin_error" and t.id not in refs for t in spec.operating.targets):
        raise ValueError("Target has no Kelvin reference")
    names.update(p.id for p in job.ports)
    branch_ids = {}
    original = {}
    for k, name in enumerate(sorted(spec.resistance_ohm)):
        r = resistors[name]
        original[name] = r["resistance_ohm"]
        r["resistance_ohm"] = spec.resistance_ohm[name][1]
        r["source"] = spec.source
        label = f"pcbphys_resistor_{k}"
        while label in names:
            label += "_"
        branch_ids[name] = label
        names.add(label)
        data["ports"].append({"id": label, "positive": r["positive"], "negative": r["negative"]})
    trial = solve(data, base_dir=base_dir)
    report = enclose(trial, observations=ids, extra_levels=extra_levels)
    out = {
        "format": "pcbphys.dc.resistor-basis/1",
        "status": report["status"],
        "reasons": report["reasons"],
        "hardware_validation": "not_established",
        "task_name": job.name,
        "original_input_sha256": digest(job.model_dump()),
        "original_resistance_ohm": original,
        "reference_resistance_ohm": {k: b for k, (_, b) in spec.resistance_ohm.items()},
        "ports": [p.id for p in job.ports],
        "virtual_ports": branch_ids,
        "enclosure": report,
    }
    out["basis_sha256"] = digest(out)
    return out


def prepare_resistor_file(path: str | Path, spec: ResistorSpec | dict, **kwargs) -> dict:
    path = Path(path)
    return prepare_resistors(load_job(path), spec, base_dir=path.parent, **kwargs)


def _model(basis, spec):
    if not isinstance(basis, dict) or basis.get("format") != "pcbphys.dc.resistor-basis/1":
        raise ValueError("Expected pcbphys.dc.resistor-basis/1")
    if basis.get("basis_sha256") != digest({k: v for k, v in basis.items() if k != "basis_sha256"}):
        raise ValueError("Resistor basis digest mismatch")
    if basis.get("status") != "ok" or basis.get("reasons") != []:
        raise ValueError("A successful resistor basis is required")
    reference = basis["reference_resistance_ohm"]
    virtual = basis["virtual_ports"]
    if set(virtual) != set(reference) or set(reference) != set(spec.resistance_ohm):
        raise ValueError("Specify exactly the resistors used by this basis")
    report = basis["enclosure"]
    net = EnclosedNetwork.from_report(report)
    if report["provenance"]["code_sha256"] != _code_hash():
        raise ValueError("Regenerate the resistor basis with this solver version")
    if set(spec.operating.currents_a) != set(basis["ports"]):
        raise ValueError("Every port needs a current interval")
    protocol = report["protocol"]
    loads = {r["id"]: r for r in protocol["resistors"]}
    obs = {o["id"]: o for o in protocol["observations"]}
    ports = {p["id"]: p for p in protocol["ports"]}
    names = sorted(reference)
    if list(net.ports) != basis["ports"] + [virtual[name] for name in names]:
        raise ValueError("Invalid external or virtual port order")
    indices = []
    for name in names:
        r = loads[name]
        o = ports[virtual[name]]
        bound = reference[name]
        if (
            type(bound) not in (float, int)
            or bound != r["resistance_ohm"]
            or any(o[key] != r[key] for key in ("positive", "negative"))
            or spec.resistance_ohm[name][1] > bound
        ):
            raise ValueError("Invalid branch reference or resistance greater than the basis maximum")
        indices.append(net.columns.index(("port", virtual[name])))
    if len(set(indices)) != len(indices):
        raise ValueError("Repeated virtual branch column")
    requested = []
    for t in spec.operating.targets:
        if t.id in virtual.values() or (t.kind, t.id) not in net.columns:
            raise ValueError(f"Missing target {t.kind}/{t.id} in resistor basis")
        k = net.columns.index((t.kind, t.id))
        kelvin = obs[t.id]["kelvin"] if t.kind == "kelvin_error" else None
        requested.append((k, kelvin))
    return net, names, np.array(indices), requested


def _update(matrix, indices, added):
    """Energy after adding nonnegative conductances across existing terminals.

    Minimize (x - E q)' G (x - E q) + q' q, where E selects the
    branch voltages and includes the square roots of the added conductances.
    Use the minimizing transfer to avoid subtracting two large energies.
    """
    take = added > 0
    if not take.any():
        return matrix
    ix = indices[take]
    root = np.sqrt(added[take])
    a = matrix[ix] * root[:, None]
    small = np.eye(len(ix)) + a[:, ix] * root
    small = (small + small.T) / 2
    eig = np.linalg.eigvalsh(small)
    if eig[0] <= 0 or eig[-1] / eig[0] > 1e10:
        raise ArithmeticError("Ill-conditioned change of resistor values. Narrow the ranges")
    q = np.linalg.solve(small, a)
    transfer = np.eye(len(matrix))
    transfer[ix] -= root[:, None] * q
    out = transfer.T @ matrix @ transfer + q.T @ q
    if not np.isfinite(out).all():
        raise ArithmeticError("Non-finite updated energy matrix")
    return (out + out.T) / 2


def _corner(net, names, idx, requested, reference, values, box):
    # Algebraically 1/R - 1/R_max. The difference form keeps close values.
    added = ((reference - values) / reference) / values
    lo, hi = (_update(m, idx, added) for m in (net.lower_ohm, net.upper_ohm))
    n = len(box)
    # Scale padding by the original energy, before any near-short cancellation.
    pad = np.maximum(np.diag(net.upper_ohm), 0) * (32 * len(net.columns) * np.finfo(float).eps)
    d = (hi - lo) / 2 + np.diag(pad)
    if np.linalg.eigvalsh(d).min() < -max(pad):
        raise ArithmeticError("Resistor update inverted the energy bounds")
    mid = (lo + hi) / 2
    drive = d[:n, :n]
    result = []
    for k, kelvin in requested:
        coeff = np.zeros(len(net.columns))
        coeff[k] = 1
        if kelvin and kelvin["resistor"] in names and kelvin["reference_ohm"] is not None:
            r = names.index(kelvin["resistor"])
            # The base Kelvin column already subtracts Rref / R_max. When
            # reference_ohm is absent it tracks actual R and the ratio is 1.
            coeff[idx[r]] -= kelvin["reference_ohm"] * added[r]
        center = coeff @ mid[:, :n]
        variance = coeff @ d @ coeff
        if variance < 0:
            raise ArithmeticError("Negative virtual-drive energy uncertainty")
        mask = np.array(net.component[:n]) == net.component[k]
        product_matrix = drive * variance * np.outer(mask, mask)
        row, witness = _column_extrema(center, product_matrix, box)
        row["lower_bound_witness_a"] = dict(zip(net.ports[:n], witness.tolist(), strict=True))
        result.append(row)
    return result


def resistor_limits(basis: dict, spec: ResistorSpec | dict) -> dict:
    """Bound the maximum voltage error over simultaneous current and resistor ranges."""
    spec = _spec(spec)
    net, names, idx, requested = _model(basis, spec)
    intervals = [spec.resistance_ohm[k] for k in names]
    options = [(a,) if a == b else (a, b) for a, b in intervals]
    count = 2 ** sum(len(pair) == 2 for pair in options)
    reference = np.array([basis["reference_resistance_ohm"][k] for k in names])
    box = np.array([spec.operating.currents_a[p] for p in basis["ports"]])
    free = sum(a != b for a, b in box)
    ncurrent = 2**free if free <= 12 else 2
    if count * len(requested) * ncurrent > 2_000_000 or count * len(net.columns) ** 3 > 500_000_000:
        raise ValueError("Resistor sweep too large. Select fewer targets or fix some intervals")
    corners = []
    with np.errstate(over="raise", invalid="raise", divide="raise", under="raise"):
        for vector in product(*options):
            values = np.array(vector)
            rows = _corner(net, names, idx, requested, reference, values, box)
            corners.append({"resistance_ohm": dict(zip(names, vector)), "targets": rows})
    results = []
    reasons = []
    for i, target in enumerate(spec.operating.targets):
        rows = [r["targets"][i] for r in corners]
        worst = [r["worst_abs_interval_v"] for r in rows]
        j = max(range(len(rows)), key=lambda z: worst[z][0])
        lower, upper = worst[j][0], max(p[1] for p in worst)
        if not 0 <= lower <= upper or not np.isfinite([lower, upper]).all():
            raise ArithmeticError("Invalid worst voltage interval")
        budget = None
        if target.limit_v is not None:
            if upper <= target.limit_v:
                budget = "within"
            elif lower > target.limit_v:
                budget = "exceeded"
            else:
                budget = "undecided"
                reasons.append(f"{target.kind}/{target.id}: budget_overlap")
        results.append(
            {
                **target.model_dump(),
                "budget": budget,
                "worst_abs_interval_v": [lower, upper],
                "signed_outer_interval_v": [
                    min(r["signed_outer_interval_v"][0] for r in rows),
                    max(r["signed_outer_interval_v"][1] for r in rows),
                ],
                "lower_bound_witness_ohm": corners[j]["resistance_ohm"],
                "lower_bound_witness_a": rows[j]["lower_bound_witness_a"],
                "witness_interval_v": rows[j]["witness_interval_v"],
            }
        )
    out = {
        "format": "pcbphys.dc.resistor-limits/1",
        "status": "abstain" if reasons else "ok",
        "scope": "worst_absolute_voltage_over_independent_positive_lumped_resistances_and_currents",
        "hardware_validation": "not_established",
        "method": "monotone_energy_update_and_resistor_vertices",
        "basis_sha256": basis["basis_sha256"],
        "specification": spec.model_dump(),
        "reasons": reasons,
        "targets": results,
        "corner_count": len(corners),
        "corners": corners,
        "warnings": [
            *basis["enclosure"]["warnings"],
            "Exceedance establishes a violating combination, not failure at every resistance value.",
            "The base mesh screen is evaluated only at the reference resistances. No parasitics are inferred.",
        ],
    }
    out["evaluation_sha256"] = digest(out)
    return out
