"""Reduce a tree of reciprocal single-line two-ports, shunt loads and supplied via pi models."""

from __future__ import annotations

from collections import defaultdict

import numpy as np
from shapely.errors import GEOSException

from ..contract import digest
from ..jlceda.geometry import Exclusion
from ..si.analysis import _series, frequency_metrics
from ..si.network import inspect_network, modal_network
from .route_auto_via import barrel_resistance
from .route_model import build

SCOPE = "conditional_ideal_junction_tree"


def _safe(den):
    if np.any(np.abs(den) < 1e-11):
        raise ArithmeticError("Ill-conditioned junction or open stub")
    return den


def _cascade(a, b):
    l, t, r = a
    u, v, w = b
    den = _safe(1 - r * u)
    return l + t * t * u / den, t * v / den, w + v * v * r / den


def _shunt(y):
    reflection = -y / (2 + y)
    return reflection, 1 + reflection, reflection


def _series_impedance(z):
    reflection = z / (2 + z)
    return reflection, 2 / (2 + z), reflection


def _pi(m, omega, r):
    resistance = (
        barrel_resistance(m["resistance_model"], omega.imag / (2 * np.pi))
        if "resistance_model" in m
        else m["series_ohm"]
    )
    z = (resistance + omega * m["series_nh"] * 1e-9) / r
    side = _shunt(omega * m["total_shunt_pf"] * 0.5e-12 * r)
    return _cascade(_cascade(side, _series_impedance(z)), side)


def _order(links, ports):
    adj = defaultdict(list)
    for key, data in links.items():
        a, b = data["nodes"]
        adj[a].append((b, key))
        adj[b].append((a, key))
    a, b = ports
    parent = {a: (None, None)}
    for_queue = [a]
    for node in for_queue:
        for child, key in adj[node]:
            if child in parent:
                continue
            parent[child] = (node, key)
            for_queue.append(child)
    if len(parent) != len(links) + 1 or b not in parent or len(parent) != len(adj):
        raise ValueError("A single connected tree is required")
    path = [b]
    while path[-1] != a:
        path.append(parent[path[-1]][0])
    path.reverse()
    main = set(path)
    return path, parent, [n for n in reversed(for_queue) if n not in main]


def _evaluate(req, at, links, models, order, f, grid):
    circuit = req.circuit
    r = req.reference_ohm
    omega = 2j * np.pi * f
    path, parent, branches = order

    def section(k):
        l = links[k]
        if l["kind"] == "via":
            return _pi(l["model"], omega, r)
        if l["kind"] == "series_resistor":
            return _series_impedance(l["series_ohm"] / r)
        # Individual lines and pi models are symmetric. Only cascades are oriented.
        lane = {
            "lines": "sweep" if len(f) == req.sweep.points else "mid",
            "coarse": "mesh",
            "small_domain": "extent",
        }[grid]
        row = modal_network(getattr(models[l["run"]], grid), f, r, req.loss, lane=lane)
        return tuple(m[:, 0] for m in row)

    adm = defaultdict(lambda: np.zeros_like(omega))
    for pad, load in circuit.loads.items():
        if load.kind == "shunt":
            conductance = 1 / load.resistance_ohm if load.resistance_ohm else 0.0
            adm[at[pad]] += r * (conductance + omega * 1e-12 * load.capacitance_pf)
    # Fold each subtree once into its parent, retaining complex phase and all multiple reflections.
    for node in branches:
        up, k = parent[node]
        a, t, b = section(k)
        end = (1 - adm[node]) / _safe(1 + adm[node])
        reflection = a + t * t * end / _safe(1 - b * end)
        adm[up] += (1 - reflection) / _safe(1 + reflection)
    total = _shunt(adm[path[0]])
    for node in path[1:]:
        total = _cascade(total, section(parent[node][1]))
        total = _cascade(total, _shunt(adm[node]))
    left, through, right = total
    s = np.stack((left, through, through, right), axis=1).reshape(len(f), 2, 2)
    if not np.isfinite(s).all():
        raise ArithmeticError("Nonfinite two-port")
    return s


def _notch_probes(f, main, half):
    """Probe potential transmission zeroes between samples on the complex S21 locus.

    The chord locates candidates only. Evaluate the actual network at the new
    frequencies before using any extra value to reject an underresolved sweep.
    """
    grid = np.empty(2 * len(f) - 1)
    grid[::2], grid[1::2] = f, (f[:-1] + f[1:]) / 2
    t = np.empty_like(grid, dtype=complex)
    t[::2], t[1::2] = main[:, 1, 0], half[:, 1, 0]
    step = np.diff(t)
    scale = abs(step) ** 2
    u = np.divide(-(t[:-1].conj() * step).real, scale, out=np.zeros_like(scale), where=scale > 1e-30)
    pick = (u > 0) & (u < 1) & (abs(t[:-1] + u * step) < np.min(abs(t[::2])))
    return np.unique((grid[:-1] + np.diff(grid) * u)[pick])


def _solve(s, req, graph, traces, vias):
    if any(w.get("basis") == "grounded_coplanar" for tr in traces for w in tr["windows"]):
        raise Exclusion("coplanar_circuit", "Coplanar windows do not qualify an isolated-line cascade")
    at, links, models = build(s, req, graph, traces, vias)
    c = req.circuit
    order = _order(links, [at[p] for p in c.ports])
    sweep = req.sweep
    f = np.linspace(sweep.start_hz, sweep.stop_hz, sweep.points)
    mid = (f[:-1] + f[1:]) / 2
    main = _evaluate(req, at, links, models, order, f, "lines")
    half = _evaluate(req, at, links, models, order, mid, "lines")
    probes = _notch_probes(f, main, half)
    extra = _evaluate(req, at, links, models, order, probes, "lines") if probes.size else main[:0]
    all_freq = np.concatenate((main, half, extra))
    lossless = (
        req.loss.model == "lossless"
        and not any(l.get("series_ohm") for l in links.values())
        and not any(l["model"]["series_ohm"] for l in links.values() if l["kind"] == "via")
        and not any(l.resistance_ohm for l in c.loads.values())
    )
    q = inspect_network(all_freq[:65536], lossless)
    if len(all_freq) > 65536:
        other_checks = inspect_network(all_freq[65536:], lossless)
        q = {k: max(value, other_checks[k]) if value is not None else None for k, value in q.items()}
    q["midpoint_interpolation_change_abs"] = float(np.max(abs(half - (main[:-1] + main[1:]) / 2)))
    q["min_s21_abs"] = float(np.min(abs(all_freq[:, 1, 0])))
    q["notch_probes"] = len(probes)
    q["min_s21_hz"] = float(np.concatenate((f, mid, probes))[np.argmin(abs(all_freq[:, 1, 0]))])
    metrics = frequency_metrics(main, None)
    q["interleaved_loss_change_db"] = max(
        0.0, frequency_metrics(half, None)["max_insertion_loss_db"] - metrics["max_insertion_loss_db"]
    )
    issues = []
    if q["max_singular_value"] > 1 + 1e-8:
        issues.append("nonpassive")
    if q["reciprocity_max_abs"] > 1e-9:
        issues.append("nonreciprocal")
    if (q["unitarity_max_abs"] or 0) > 1e-8:
        issues.append("nonunitary_lossless")
    if q["midpoint_interpolation_change_abs"] > req.settings.scattering_atol:
        issues.append("frequency_midpoint_change")
    if q["min_s21_abs"] < 1e-15:
        issues.append("transmission_below_numeric_floor")
    q["notch_loss_change_db"] = max(
        0.0,
        frequency_metrics(all_freq, None)["max_insertion_loss_db"] - metrics["max_insertion_loss_db"],
    )
    if q["notch_loss_change_db"] > 0.1:
        issues.append("unresolved_insertion_loss_peak")
    for name, grid in (("mesh", "coarse"), ("extent", "small_domain")):
        other = _evaluate(req, at, links, models, order, f, grid)
        diff = float(np.max(abs(main - other)))
        q[name + "_s_change_abs"] = diff
        peak = abs(
            frequency_metrics(other, None)["max_insertion_loss_db"] - metrics["max_insertion_loss_db"]
        )
        q[name + "_loss_change_db"] = peak
        if diff > req.settings.scattering_atol:
            issues.append(name + "_s_change")
        if peak > 0.1:
            issues.append(name + "_loss_change")
    return {
        "status": "abstain" if issues else "ok",
        "quality": {**q, "passed": not issues, "reasons": issues},
        "port_nodes": [at[p] for p in c.ports],
        "pad_nodes": at,
        "links": links,
        "path": order[0],
        "branches": order[2],
        "metrics": None if issues else metrics,
        "sweep": None if issues else _series(f, None, main),
    }


def solve_circuit(s, req, graph, traces, vias):
    if not req.circuit:
        return None
    try:
        with np.errstate(divide="raise", invalid="raise", over="raise", under="ignore"):
            r = _solve(s, req, graph, traces, vias)
    except (ArithmeticError, ValueError, GEOSException, np.linalg.LinAlgError) as exc:
        reason = getattr(exc, "reason", getattr(exc, "code", "circuit_numerical_failure"))
        r = {
            "status": "abstain",
            "quality": {"passed": False, "reasons": [reason], "detail": str(exc)[:512]},
            "marker": getattr(exc, "marker", None),
            "metrics": None,
            "sweep": None,
        }
    r.update(
        format="pcbphys.route.circuit/1",
        scope=SCOPE,
        board_sha256=s.fingerprint,
        hardware_validation="not_established",
        port_order=req.circuit.ports,
        reference_ohm=req.reference_ohm,
        specification=req.model_dump(),
        assumptions=[
            "One isolated passive tree. Ideal pad centres, bends, width steps and junctions.",
            "Trace lengths extend to junction centres. Explicit pi cards take priority over automatic estimates.",
            "Automatic via pi models, when enabled, are uncalibrated quasi-static estimates up to 1 GHz; see each via provenance.",
            "No stub, distributed coupling, active I/O or radiation. No whole-board SI verdict.",
        ],
        provenance={
            "via_models": {
                link["via_id"]: link["model"].get(
                    "provenance", {"mode": "explicit", "source": link["model"]["source"]}
                )
                for link in r.get("links", {}).values()
                if link["kind"] == "via"
            }
        },
    )
    if series := graph.get("series_resistor"):
        r["provenance"]["series_resistor"] = series
        r["assumptions"].append("Nominal series resistance from the saved component. No package L or C.")
    disturbances = {tr["id"]: tr["disturbances"] for tr in traces if tr.get("disturbances")}
    if disturbances:
        r["provenance"]["disturbances_by_run"] = disturbances
        r["assumptions"].append("Local coupling to the listed corridor-edge features is omitted.")
    r["result_sha256"] = digest(r)
    return r
