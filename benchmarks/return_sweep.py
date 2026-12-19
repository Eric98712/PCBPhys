"""Matched layout changes, copper thickness and force-contact scenarios on C0."""

from __future__ import annotations

import json
from collections import Counter
from itertools import pairwise, product
from pathlib import Path

import numpy as np
import shapely as sh

from pcbphys.contract import decode
from pcbphys.enclosure import enclose
from pcbphys.evaluate import solve
from pcbphys.geometry import prepare
from pcbphys.limits import compare_voltage, enclosed_ranges
from pcbphys.schema import Job, load_job

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/return_coupon"
SOURCE = EX / "return_coupon.json"
RANGE = ROOT / "examples/ranges/return_coupon.range"
BOUNDS = ROOT / "artifacts/bounds"
WIDTHS = (1, 2, 3)
THICKNESS = (30, 35, 40)
CONTACTS = (
    "ideal_pad",
    "uniform_pad",
    "center",
    "top",
    "bottom",
    "rho_0.0001",
    "rho_0.001",
    "rho_0.003",
)


def scenario(original: Job, width: int, thickness: int, contact: str):
    if width not in WIDTHS or thickness not in THICKNESS or contact not in CONTACTS:
        raise ValueError("Unknown C0 scenario")
    j = original.model_dump()
    j["name"] = f"C0, neck {width} mm, top Cu {thickness} um, {contact}"
    j["layers"][0]["thickness_um"] = thickness
    centerline = sh.LineString([(118, 77), (132, 77)])

    def stroke(w):
        return centerline.buffer(w / 2, quad_segs=32)

    # Keep all original copper. Wider strokes contain the original stroke,
    # including its round end caps. Do not touch the source board on disk.
    if width > 1:
        polygon = stroke(width)
        j["copper"].append(
            {
                "layer": "F.Cu",
                "net": "GND",
                "outline_mm": [list(x) for x in polygon.exterior.coords[:-1]],
            }
        )
    for p in j["contacts"]:
        if contact == "uniform_pad":
            p["mode"] = "uniform"
        elif contact.startswith("rho_"):
            p.update(mode="interface", contact_ohm_mm2=float(contact[4:]))
        elif contact != "ideal_pad":
            footprint = sh.Polygon(p["outline_mm"])
            x, y = footprint.centroid.coords[0]
            if p["id"] == "POWER":
                y += {"top": -1, "bottom": 1, "center": 0}[contact]
            target = sh.box(x - 0.5, y - 0.5, x + 0.5, y + 0.5)
            if not footprint.covers(target):
                raise ValueError("Contact moved outside physical pad")
            p["outline_mm"] = [list(v) for v in target.exterior.coords[:-1]]
    return Job.model_validate(j)


def setup():
    board = prepare(load_job(SOURCE), EX)
    expected = sh.LineString([(118, 77), (132, 77)]).buffer(0.5, quad_segs=32)
    if not any(
        part.layer == "F.Cu"
        and part.net == "GND"
        and sh.Polygon(part.outline_mm).symmetric_difference(expected).area < 1e-10
        for part in board.job.copper
    ):
        raise ValueError("C0 center stroke has changed. Review scenario assumptions")
    if [p.id for p in board.job.ports] != ["power", "analog"] or [
        p.id for p in board.job.observations
    ] != ["remote", "local"]:
        raise ValueError("C0 port order changed")
    return board


def extract_intervals(bound, spec):
    limits = enclosed_ranges(bound, spec)
    return {
        "enclosure_sha256": bound["enclosure_sha256"],
        "limits_sha256": limits["evaluation_sha256"],
        "intervals_uv": {
            key: {name: [v * 1e6 for v in pair] for name, pair in row["observation_interval_v"].items()}
            for key, row in bound["cases"].items()
        },
        "worst_abs_uv": {
            x["id"]: [v * 1e6 for v in x["worst_abs_interval_v"]] for x in limits["targets"]
        },
        "budgets": {x["id"]: x["budget"] for x in limits["targets"]},
        "balance": {
            k: bound["checks"][k]
            for k in (
                "max_primal_residual_a",
                "max_integrated_flux_residual_a",
                "hypercircle_mismatch_normalized",
            )
        },
    }


def sample(original, width, thickness, contact, spec):
    analysis = solve(scenario(original, width, thickness, contact))
    r = analysis.report
    bound = enclose(analysis)
    h = np.asarray(r["h_ohm"]) * 1e5  # µV for individual 0.100 A drives
    dh = np.asarray(r["mesh_delta"]["h_ohm"]) * 1e5
    return {
        "neck_mm": width,
        "top_copper_um": thickness,
        "contact": contact,
        "status": r["status"],
        "reasons": r["quality"]["reasons"],
        "power_terminal_uv": r["z_ohm"][0][0] * 1e5,
        "power_remote_uv": float(h[0, 0]),
        "power_local_uv": float(h[1, 0]),
        "analog_remote_uv": float(h[0, 1]),
        "analog_local_uv": float(h[1, 1]),
        "delta_power_remote_uv": float(dh[0, 0]),
        "delta_power_local_uv": float(dh[1, 0]),
        "local_signs_resolved": all(
            c["observation_sign_resolved"]["local"]
            for c in r["cases"]
            if c["id"] in {"power_only", "analog_only"}
        ),
        "input_sha256": r["provenance"]["input_sha256"],
        "geometry_sha256": r["provenance"]["geometry_sha256"],
        "protocol_sha256": r["provenance"]["protocol_sha256"],
        "result_sha256": r["result_sha256"],
        "code_sha256": r["provenance"]["code_sha256"],
        **extract_intervals(bound, spec),
    }, bound


def _magnitude(pair):
    a, b = pair
    return [max(a, -b, 0.0), max(abs(a), abs(b))]


def _resolved_reversal(row):
    def separation(key, smaller, larger):
        values = row["intervals_uv"][key]
        return _magnitude(values[smaller])[1] < _magnitude(values[larger])[0]

    return separation("power_only", "local", "remote") and separation("opposed", "remote", "local")


def summarize(runs):
    table = {(x["neck_mm"], x["top_copper_um"], x["contact"]): x for x in runs}
    if set(table) != set(product(WIDTHS, THICKNESS, CONTACTS)) or len(table) != len(runs):
        raise ValueError("Incomplete or repeated sweep")
    if any(x["status"] != "ok" for x in runs):
        return {
            "status": "abstain",
            "accepted": sum(x["status"] == "ok" for x in runs),
            "total": len(runs),
        }

    def interval(values):
        vals = list(values)
        return [min(vals), max(vals)]

    def group_bounds(rows):
        return {
            key: interval(r[key] for r in rows)
            for key in [
                "power_terminal_uv",
                "power_remote_uv",
                "power_local_uv",
                "analog_local_uv",
                "delta_power_local_uv",
            ]
        }

    matched = []
    for t, c in product(THICKNESS, CONTACTS):
        group = [table[w, t, c] for w in WIDTHS]
        if len({x["protocol_sha256"] for x in group}) != 1:
            raise ValueError("Protocol changed in a matched comparison")
        if len({x["geometry_sha256"] for x in group}) != 3:
            raise ValueError("Duplicate candidate geometry")
        one, two, three = group
        coarse = [r["intervals_uv"]["power_only"] for r in group]
        remote_order = all(r["remote"][0] > s["remote"][1] > 0 for r, s in pairwise(coarse))
        overlap = max(x["local"][0] for x in coarse[::2]) <= min(x["local"][1] for x in coarse[::2])
        reduction = [100 * (1 - coarse[2]["remote"][1 - i] / coarse[0]["remote"][i]) for i in (0, 1)]
        worst_order = all(
            r["worst_abs_uv"]["remote"][0] > s["worst_abs_uv"]["remote"][1] for r, s in pairwise(group)
        )
        resolved = all(
            r["power_remote_uv"] - abs(r["delta_power_remote_uv"])
            > s["power_remote_uv"] + abs(s["delta_power_remote_uv"])
            for r, s in ((one, two), (two, three))
        )
        matched.append(
            {
                "top_copper_um": t,
                "contact": c,
                "fine_and_previous_order_1_2_3": resolved,
                "remote_intervals_ordered": remote_order,
                "worst_remote_intervals_ordered": worst_order,
                "one_three_local_intervals_overlap": overlap,
                "one_three_remote_reduction_interval_pct": reduction,
                "one_to_three_remote_reduction_pct": 100
                * (1 - three["power_remote_uv"] / one["power_remote_uv"]),
                "one_to_three_local_change_uv": three["power_local_uv"] - one["power_local_uv"],
                "sum_last_mesh_changes_local_uv": abs(one["delta_power_local_uv"])
                + abs(three["delta_power_local_uv"]),
            }
        )
    return {
        "status": "ok",
        "accepted": len(runs),
        "total": len(runs),
        "nominal_contact_sweep": group_bounds([table[1, 35, c] for c in CONTACTS]),
        "bounds_over_scenarios": {
            str(w): group_bounds([r for r in runs if r["neck_mm"] == w]) for w in WIDTHS
        },
        "matched_remote_order_count": sum(r["fine_and_previous_order_1_2_3"] for r in matched),
        "enclosures": {
            "remote_order_count": sum(r["remote_intervals_ordered"] for r in matched),
            "worst_remote_order_count": sum(r["worst_remote_intervals_ordered"] for r in matched),
            "local_overlap_count": sum(r["one_three_local_intervals_overlap"] for r in matched),
            "reduction_outer_interval_pct": interval(
                v for r in matched for v in r["one_three_remote_reduction_interval_pct"]
            ),
            "local_sign_flip_count": sum(
                r["intervals_uv"]["power_only"]["local"][1]
                < 0
                < r["intervals_uv"]["analog_only"]["local"][0]
                for r in runs
            ),
            "balanced_unresolved_local_sign_count": sum(
                _magnitude(r["intervals_uv"]["balanced"]["local"])[0] == 0 for r in runs
            ),
            "opposed_ranking_reversal_count": sum(_resolved_reversal(r) for r in runs),
            "budget_counts": {
                str(w): {
                    k: dict(Counter(r["budgets"][k] for r in runs if r["neck_mm"] == w))
                    for k in ("remote", "local")
                }
                for w in WIDTHS
            },
            "mismatched_thickness_remote_uv": {
                "neck_2mm_cu_40um": table[2, 40, "ideal_pad"]["intervals_uv"]["power_only"]["remote"],
                "neck_3mm_cu_30um": table[3, 30, "ideal_pad"]["intervals_uv"]["power_only"]["remote"],
            },
            "maxima": {k: max(x["balance"][k] for x in runs) for k in runs[0]["balance"]},
        },
        "matched_remote_reduction_pct": interval(
            r["one_to_three_remote_reduction_pct"] for r in matched
        ),
        "local_change_below_mesh_change_count": sum(
            abs(r["one_to_three_local_change_uv"]) <= r["sum_last_mesh_changes_local_uv"]
            for r in matched
        ),
        "local_sign_flip_count": sum(
            r["power_local_uv"] < 0 < r["analog_local_uv"] and r["local_signs_resolved"] for r in runs
        ),
        "mismatched_thickness_example_uv": {
            "neck_2mm_cu_40um": table[2, 40, "ideal_pad"]["power_remote_uv"],
            "neck_3mm_cu_30um": table[3, 30, "ideal_pad"]["power_remote_uv"],
        },
        "matched": matched,
    }


def resolve_ambiguous(board, records, spec):
    """Spend one more uniform refinement only on ambiguous budget decisions."""
    refinements = []
    for r in records:
        if "undecided" not in r["budgets"].values():
            continue
        job = scenario(board.job, r["neck_mm"], r["top_copper_um"], r["contact"])
        a = solve(job)
        if a.report["result_sha256"] != r["result_sha256"]:
            raise ArithmeticError("Reconstruction changed a scenario")
        fine = enclose(a, extra_levels=1)
        new = extract_intervals(fine, spec)
        for name, old in r["worst_abs_uv"].items():
            lo, hi = new["worst_abs_uv"][name]
            if lo < old[0] - 1e-6 or hi > old[1] + 1e-6:
                raise ArithmeticError("Current-box estimates failed to tighten on C0")
        refinements.append(
            {
                "coarse_enclosure_sha256": r["enclosure_sha256"],
                "contact": r["contact"],
                "neck_mm": r["neck_mm"],
                "top_copper_um": r["top_copper_um"],
                "original_worst_abs_uv": r["worst_abs_uv"],
                "original_budgets": r["budgets"],
                "refined_worst_abs_uv": new["worst_abs_uv"],
                "refined_budgets": new["budgets"],
                "enclosure": fine,
            }
        )
        print("Extra refinement", r["contact"], new["worst_abs_uv"], new["budgets"], flush=True)
    return refinements


def run():
    board = setup()
    spec = decode(RANGE.read_bytes())
    records = []
    enclosures = []
    nominal = {}
    for width, thickness in product(WIDTHS, THICKNESS):
        rows, bounds = zip(*(sample(board.job, width, thickness, c, spec) for c in CONTACTS))
        records.extend(rows)
        enclosures.extend(bounds)
        if thickness == 35:
            nominal[width] = bounds[CONTACTS.index("ideal_pad")]
        print(
            f"{width} mm top {thickness} um {sum(r['status'] == 'ok' for r in rows)}/8 accepted, "
            f"remote {rows[0]['power_remote_uv']:.3f} uV, local {rows[0]['power_local_uv']:.4f} uV",
            flush=True,
        )
    BOUNDS.mkdir(parents=True, exist_ok=True)
    refinements = resolve_ambiguous(board, records, spec)
    snapshots = {
        "c0_scenarios": enclosures,
        "c0_refinements": refinements,
        **{f"c0_width_{k}": v for k, v in nominal.items()},
    }
    for margin in (1, 5):
        snapshots[f"compare_{margin}uv"] = compare_voltage(
            nominal[1], nominal[3], spec, margin_v=margin * 1e-6
        )
    for label, data in snapshots.items():
        (BOUNDS / f"{label}.json").write_text(
            json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
        )
    return {
        "scope": "C0, individual and joint drives. Deterministic sheet and contact scenarios. No measurements or coverage guarantee.",
        "range": spec,
        "refinements": [{k: v for k, v in row.items() if k != "enclosure"} for row in refinements],
        "source": board.hashes,
        "summary": summarize(records),
        "runs": records,
    }


if __name__ == "__main__":
    data = run()
    out = ROOT / "artifacts/return_sweep.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    summary = data["summary"]
    if (
        summary["status"] != "ok"
        or summary["matched_remote_order_count"] != 24
        or summary["local_sign_flip_count"] != 72
        or summary["local_change_below_mesh_change_count"] != 24
    ):
        raise SystemExit("C0 scenario results require review")
