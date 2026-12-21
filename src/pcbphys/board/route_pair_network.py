"""Conditional point-to-point differential cascade in [Pnear, Nnear, Pfar, Nfar] order."""

from __future__ import annotations

from collections import defaultdict
from math import isclose

import numpy as np
import shapely as sh

from ..contract import digest
from ..jlceda.geometry import Exclusion
from ..si.analysis import _basic_checks, geometry, prepare
from ..si.network import inspect_network, modal_network, single_ended
from .route_auto_via import estimate
from .route_graph import TOL
from .route_model import _corridor, _pad_nodes, _size_limit
from .route_network import _order, _pi
from .route_windows import line_job

SCOPE = "conditional_differential_pair_cascade"
PORTS = ["P_near", "N_near", "P_far", "N_far"]


def _via_model(s, req, pair, vias):
    """Screen both loops independently before applying the same pi to each leg."""
    p, n = pair["via_ids"]
    a, b = (estimate(s, req, vias[uid]) for uid in (p, n))
    ap, bp = a["provenance"], b["provenance"]
    ar, br = ap["return_via"], bp["return_via"]
    diam_p, diam_n = ap["antipad_diameter_mm_by_layer"], bp["antipad_diameter_mm_by_layer"]
    if max(ar["distance_mm"], br["distance_mm"]) > req.pair.max_return_mm:
        raise Exclusion(
            "distant_return_via", "Bonded return exceeds pair limit", uid=p, at=vias[p]["at_mm"]
        )
    # Identical bores and plating give the same R(f). Allow 1% geometry/model
    # variation for polygonization, then use the mean L and C for a symmetric pair.
    if (
        a["resistance_model"] != b["resistance_model"]
        or s.layout.holes[ar["id"]].land_mm != s.layout.holes[br["id"]].land_mm
        or not isclose(ar["distance_mm"], br["distance_mm"], rel_tol=0.01)
        or any(not isclose(diam_p[k], diam_n[k], rel_tol=0.01) for k in diam_p)
        or any(not isclose(a[k], b[k], rel_tol=0.01) for k in ("series_nh", "total_shunt_pf"))
    ):
        raise Exclusion(
            "asymmetric_via_pair", "Unequal via or bonded return geometry", uid=p, at=vias[p]["at_mm"]
        )
    return {
        "kind": "via_pair",
        "via_ids": [p, n],
        "layers": pair["layers"],
        "model": {
            "series_nh": (a["series_nh"] + b["series_nh"]) / 2,
            "total_shunt_pf": (a["total_shunt_pf"] + b["total_shunt_pf"]) / 2,
            "resistance_model": a["resistance_model"],
            "valid_to_hz": min(a["valid_to_hz"], b["valid_to_hz"]),
        },
        "via_models": {p: a, n: b},
    }


def _leg(s, req, graph, runs, leg, small_mm, launches, pair_ids, windows):
    """Walk one directed path, splitting at the exact boundaries of accepted windows.

    Each event carries all isolated pieces since the previous shared event.
    Both the order and direction must agree on the two independently walked paths.
    """
    ports = req.circuit.ports[leg::2]
    pads = {p["id"]: p for p in graph["pads"]}
    if set(ports) != pads.keys():
        raise Exclusion("missing_port", "Each leg must have exactly its two declared terminal pads")
    at = _pad_nodes(s, graph, pads, small_mm)
    links = {r["id"]: r for r in runs}
    for e in graph["edges"].values():
        if e["kind"] == "via":
            links[e["id"]] = {"nodes": [e["a"], e["b"]], "via": e["object_id"]}
    path, parent, branches = _order(links, [at[p] for p in ports])
    if branches:
        raise Exclusion("unpaired_branch", "Both pad-to-pad paths must be unbranched")

    isolated = []
    for end in path[1:]:
        start, key = parent[end]
        link = links[key]
        if "via" in link:
            yield isolated, (pair_ids[link["via"]], start == link["nodes"][0])
            isolated = []
            continue

        axis = _corridor(s, req, graph, link, small_mm, paired_launches=launches)
        if start != link["nodes"][0]:
            axis = axis.reverse()
        cuts = []
        for w in windows[key]:
            side = w["mate"] if leg else w
            a, b = (axis.project(sh.Point(side[k])) for k in ("start_mm", "end_mm"))
            if abs(abs(b - a) - w["length_mm"]) > TOL:
                raise Exclusion("ambiguous_pairing", "Window falls outside its parent run")
            cuts.append((min(a, b), max(a, b), w["id"], a < b))
        cursor = 0.0
        for lo, hi, uid, forward in sorted(cuts):
            if lo < cursor - TOL:
                raise Exclusion("ambiguous_pairing", "Overlapping coupled windows")
            if lo - cursor > TOL:
                isolated.append({"run": key, "length_mm": lo - cursor})
            yield isolated, (uid, forward)
            isolated = []
            cursor = hi
        if axis.length - cursor > TOL:
            isolated.append({"run": key, "length_mm": axis.length - cursor})
    yield isolated, None


def _plan(s, req, data):
    summary = data["summary"]
    if any(w.get("basis") == "grounded_coplanar" for w in summary["windows"]):
        raise Exclusion("coplanar_circuit", "Coplanar windows do not qualify an isolated-line cascade")
    vias = {v["id"]: v for v in data["transitions"]}
    if vias and req.sweep.stop_hz >= 1e9:
        v = next(iter(vias.values()))
        raise Exclusion(
            "outside_auto_via_band", "Paired via estimates require <1 GHz", uid=v["id"], at=v["at_mm"]
        )
    if vias and not req.circuit.auto_via_model:
        raise Exclusion("via_model_coverage", "Via pairs require automatic via estimation")
    for graph in data["topology"].values():
        if graph["issues"]:
            m = graph["issues"][0]
            raise Exclusion(
                m["reason"], "Unresolved differential path", at=m["at_mm"], uid=m["object_id"]
            )
        if any(
            n["kind"] in ("branch", "tap") or (n["pads"] and len(n["edges"]) > 1)
            for n in graph["nodes"].values()
        ):
            raise Exclusion("unpaired_branch", "Branches and taps are outside the cascade model")

    count = len(data["runs"]) + len(vias) + 2 * len(summary["windows"])
    if count * req.sweep.points > 262144:
        raise Exclusion("circuit_budget", "Reduce the number of sections or frequency points")
    small_mm = _size_limit(s, req)
    launches, pair_ids, shared = {}, {}, {}
    for i, pair in enumerate(summary["via_pairs"]):
        if pair["reasons"]:
            raise Exclusion(
                pair["reasons"][0],
                "Unresolved via pair or return",
                uid=pair["via_ids"][0],
                at=pair["centres_mm"][0],
            )
        block = shared[f"V{i}"] = _via_model(s, req, pair, vias)
        returns = [v["provenance"]["return_via"]["id"] for v in block["via_models"].values()]
        p, n = pair["via_ids"]
        launches[p], launches[n] = (n, returns), (p, returns)
        pair_ids[p] = pair_ids[n] = f"V{i}"

    # Local windows deliberately stop before pads, bends and antipads. The
    # full corridor check in _leg independently screens those uncovered spans.
    for part in data["excluded"]:
        for reason in part["reasons"]:
            if reason not in {"uncoupled", "nearby_copper", "reference_margin", "reference_obstructed"}:
                raise Exclusion(reason, "Rejected pair section", at=part["start_mm"])
    windows = defaultdict(list)
    for w in summary["windows"]:
        windows[w["run"]].append(w)
        windows[w["mate"]["run"]].append(w)
        shared[w["id"]] = {
            "kind": "coupled",
            "window": w["id"],
            "run": w["run"],
            "length_mm": w["length_mm"],
            "gap_mm": w["gap_mm"],
        }
    paths = []
    for leg, net in enumerate(req.nets):
        runs = [r for r in data["runs"] if r["net"] == net]
        paths.append(
            list(_leg(s, req, data["topology"][net], runs, leg, small_mm, launches, pair_ids, windows))
        )

    plan = []
    for (p, event), (n, other) in zip(*paths, strict=True):
        if event != other:
            raise Exclusion("pair_direction", "Port orientation or shared section order disagrees")
        if max(len(p), len(n)) > 128:
            raise Exclusion("circuit_budget", "A single-ended modal cascade supports up to 128 sections")
        if p or n:
            plan.append({"kind": "uncoupled", "legs": [p, n]})
        if event:
            plan.append(shared[event[0]])
    return plan


def _star(a, b):
    """Redheffer product. Solve for the two waves incident on B for all four drives."""
    a11, a12 = a[:, :2, :2], a[:, :2, 2:]
    a21, a22 = a[:, 2:, :2], a[:, 2:, 2:]
    b11, b12 = b[:, :2, :2], b[:, :2, 2:]
    b21, b22 = b[:, 2:, :2], b[:, 2:, 2:]
    feedback = np.eye(2) - a22 @ b11
    if np.any(abs(np.linalg.det(feedback)) < 1e-11):
        raise ArithmeticError("Near-singular four-port cascade")
    forward = np.linalg.solve(feedback, np.concatenate((a21, a22 @ b12), axis=2))
    reverse = b11 @ forward
    reverse[:, :, 2:] += b12
    result = np.concatenate((a12 @ reverse, b21 @ forward), axis=1)
    result[:, :2, :2] += a11
    result[:, 2:, 2:] += b22
    return result


def _models(s, req, runs, plan):
    fields = {}
    for r in runs:
        lid = r["layer"]
        if lid not in fields:
            fields[lid] = s.section(lid, req)
        h = fields[lid].max_height
        if req.clearance_mm < 5 * h:
            raise Exclusion("insufficient_reference_clearance", "Circuit needs 5h clearance", layer=lid)
        if r["length_mm"] < 3 * h:
            raise Exclusion("short_discontinuity_region", "Adjacent junctions closer than 3h", layer=lid)
    by_id = {r["id"]: r for r in runs}

    def section(part):
        run = by_id[part["run"]]
        job = line_job(req, fields[run["layer"]], run["width_mm"], part["length_mm"], part.get("gap_mm"))
        model = prepare(job, geometry(job, "."))
        _, reasons = _basic_checks(model, None)
        if reasons:
            raise Exclusion(reasons[0], "Section failed field or band checks", at=run["start_mm"])
        return model

    for block in plan:
        if block["kind"] == "coupled":
            yield section(block)
        elif block["kind"] == "via_pair":
            yield block["model"]
        else:
            yield [[section(part) for part in leg] for leg in block["legs"]]


def _evaluate(req, plan, models, f, grid="lines", lane="sweep"):
    ref = req.reference_ohm

    def line(parts):
        lines = [getattr(m, grid)[0] for m in parts]
        return single_ended(modal_network(lines, f, ref, req.loss, lane=lane))

    total = None
    for block, model in zip(plan, models, strict=True):
        if block["kind"] == "coupled":
            waves = line([model])
        else:
            # Interleaved P/N indices embed two independent reciprocal two-ports.
            waves = np.zeros((len(f), 4, 4), complex)
            if block["kind"] == "via_pair":
                l, t, r = _pi(model, 2j * np.pi * f, ref)
                via = np.stack((l, t, t, r), axis=1).reshape(-1, 2, 2)
                waves[:, ::2, ::2] = waves[:, 1::2, 1::2] = via
            else:
                for i, leg in enumerate(model):
                    waves[:, i::2, i::2] = line(leg) if leg else [[0, 1], [1, 0]]
        total = waves if total is None else _star(total, waves)
    if not np.isfinite(total).all():
        raise ArithmeticError("Nonfinite pair circuit waves")
    return total


def _mixed(s):
    # Orthogonal power waves at each end, ordered [d1,c1,d2,c2]. Zd=2R, Zc=R/2.
    transform = np.kron(np.eye(2), [[1, -1], [1, 1]]) / np.sqrt(2)
    return transform @ s @ transform.T


def _loss_db(mixed):
    return float(-20 * np.log10(max(1e-15, np.min(abs(mixed[:, 2, 0])))))


def _solve(s, req, data):
    plan = _plan(s, req, data)
    flights = [leg.get("flight_ps") for leg in data["summary"]["lengths"].values()]
    if None in flights:
        raise Exclusion("flight_unavailable", "Missing path delay for sweep spacing check")
    df = (req.sweep.stop_hz - req.sweep.start_hz) / (req.sweep.points - 1)
    if df * max(flights) * 1e-12 > 1 / 16:
        raise Exclusion("coarse_frequency_grid", "Frequency spacing is too coarse for the pair")
    models = list(_models(s, req, data["runs"], plan))
    f = np.linspace(req.sweep.start_hz, req.sweep.stop_hz, req.sweep.points)
    main = _evaluate(req, plan, models, f)
    half = _evaluate(req, plan, models, (f[1:] + f[:-1]) / 2, lane="mid")
    mixed = _mixed(main)
    lossless = req.loss.model == "lossless" and not data["transitions"]
    q = inspect_network(np.concatenate((main, half)), lossless)
    issues = []
    if q["max_singular_value"] > 1 + 1e-8:
        issues.append("nonpassive")
    if q["reciprocity_max_abs"] > 1e-9:
        issues.append("nonreciprocal")
    if (q["unitarity_max_abs"] or 0) > 1e-8:
        issues.append("nonunitary_lossless")
    q["midpoint_interpolation_change_abs"] = float(np.max(abs(half - (main[:-1] + main[1:]) / 2)))
    if q["midpoint_interpolation_change_abs"] > req.settings.scattering_atol:
        issues.append("frequency_midpoint_change")
    loss = _loss_db(mixed)
    q["interleaved_loss_change_db"] = max(0.0, _loss_db(_mixed(half)) - loss)
    if q["interleaved_loss_change_db"] > 0.1:
        issues.append("unresolved_insertion_loss_peak")
    if np.min(abs(mixed[:, 2, 0])) < 1e-15:
        issues.append("transmission_below_numeric_floor")
    for name, grid in (("mesh", "coarse"), ("extent", "small_domain")):
        other = _evaluate(req, plan, models, f, grid, name)
        q[name + "_s_change_abs"] = diff = float(np.max(abs(main - other)))
        q[name + "_loss_change_db"] = peak = abs(_loss_db(_mixed(other)) - loss)
        if diff > req.settings.scattering_atol:
            issues.append(name + "_s_change")
        if peak > 0.1:
            issues.append(name + "_loss_change")
    result = {
        "status": "abstain" if issues else "ok",
        "quality": {**q, "passed": not issues, "reasons": issues},
        "sections": plan,
        "metrics": None,
        "sweep": None,
    }
    if not issues:
        result["metrics"] = {
            "max_sdd21_loss_db": loss,
            "max_sdd11_abs": float(np.max(abs(mixed[:, 0, 0]))),
            "max_scd21_abs": float(np.max(abs(mixed[:, 3, 0]))),
        }
        result["sweep"] = {
            "frequency_hz": f.tolist(),
            "s_real": main.real.tolist(),
            "s_imag": main.imag.tolist(),
            "mixed_mode": {
                label: {"real": values.real.tolist(), "imag": values.imag.tolist()}
                for label, values in (
                    ("sdd11", mixed[:, 0, 0]),
                    ("sdd21", mixed[:, 2, 0]),
                    ("scd21", mixed[:, 3, 0]),
                )
            },
        }
    return result


def solve_pair_circuit(s, req, data):
    try:
        with np.errstate(divide="raise", invalid="raise", over="raise", under="ignore"):
            result = _solve(s, req, data)
    except (ArithmeticError, ValueError, sh.errors.GEOSException, np.linalg.LinAlgError) as exc:
        reason = getattr(exc, "reason", getattr(exc, "code", "circuit_numerical_failure"))
        result = {
            "status": "abstain",
            "quality": {"passed": False, "reasons": [reason], "detail": str(exc)[:512]},
            "marker": getattr(exc, "marker", None),
            "metrics": None,
            "sweep": None,
        }
    result.update(
        format="pcbphys.route.circuit/1",
        scope=SCOPE,
        board_sha256=s.fingerprint,
        hardware_validation="not_established",
        port_order=req.circuit.ports,
        reference_ohm=req.reference_ohm,
        specification=req.model_dump(),
        provenance={
            "source": req.circuit.source,
            "port_roles": PORTS.copy(),
            "differential_reference_ohm": 2 * req.reference_ohm,
            "common_reference_ohm": req.reference_ohm / 2,
            "via_models": {
                uid: card["provenance"]
                for block in result.get("sections", [])
                for uid, card in block.get("via_models", {}).items()
            },
        },
        assumptions=[
            "Ideal pad centres, bends and width steps. Coupling only on screened parallel windows.",
            "Other traces use independent single-ended lines with their actual lengths and stackups.",
            "Paired vias use symmetric quasi-static pi estimates below 1 GHz. Mean L and C within 1% pair agreement. Mutual coupling omitted.",
            "Engineering screen only. No launch fringing, radiation, device or compliance verdict.",
        ],
    )
    result["result_sha256"] = digest(result)
    return result
