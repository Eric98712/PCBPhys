"""Build a standalone Chinese evidence explorer from the saved C0 sweep."""

from __future__ import annotations

import json
from pathlib import Path

import shapely as sh
from benchmarks.return_sweep import WIDTHS, scenario, setup

from pcbphys.contract import digest
from pcbphys.geometry import prepare

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts"


def _polygon_path(geom):
    def path(ring):
        return "M" + "L".join(f"{x:.6f},{y:.6f}" for x, y in ring.coords[:-1]) + "Z"

    return "".join(
        path(poly.exterior) + "".join(path(r) for r in poly.interiors) for poly in sh.get_parts(geom)
    )


def load(name):
    return json.loads((OUT / (name + ".json")).read_bytes())


def payload():
    board = setup()
    results = load("return_sweep")
    source = load("return_coupon")
    if results["summary"]["status"] != "ok" or board.hashes != results["source"]:
        raise ValueError("Update the C0 reports before building this viewer")
    geometry = {}
    for width in WIDTHS:
        variant = prepare(scenario(board.job, width, 35, "ideal_pad"))
        geometry[width] = _polygon_path(variant.sheets["F.Cu"].copper["GND"])
    pads = {}
    for terminal in board.job.contacts + board.job.probes:
        rect = sh.Polygon(terminal.outline_mm)
        pads[terminal.id] = [*rect.centroid.coords[0], rect.bounds[2] - rect.bounds[0]]
    rows = []
    for item in results["runs"]:
        if item["code_sha256"] != source["provenance"]["code_sha256"] or item["status"] != "ok":
            raise ValueError("Mixed C0 versions or unresolved solve")
        rows.append(
            [
                item[x]
                for x in (
                    "neck_mm",
                    "top_copper_um",
                    "contact",
                    "power_terminal_uv",
                    "power_remote_uv",
                    "power_local_uv",
                    "analog_remote_uv",
                    "analog_local_uv",
                    "delta_power_remote_uv",
                    "delta_power_local_uv",
                    "intervals_uv",
                    "worst_abs_uv",
                    "budgets",
                )
            ]
        )
    windings = load("windings")["summary"]
    cases = load("shell")
    analogue = load("analog")["runs"][-1]
    uptake = load("throughput")["tasks"]["shared_return"]
    time = load("throughput")["return_coupon"]
    high = load("bounds/adaptive_summary")
    adaptive = time["adaptive"]
    bridge = load("bounds/resistor_check")
    shunt = bridge["device_only_control"]
    independent = json.loads((ROOT / "benchmarks/external/c0_solid.json").read_bytes())
    quadratic = json.loads((ROOT / "benchmarks/external/c0_quadratic.json").read_bytes())["levels"][-1]
    nominal = load("bounds/return_coupon_adaptive")["cases"]
    return {
        "report": source["result_sha256"],
        "sweep": digest(results),
        "rows": rows,
        "adaptive": high["runs"],
        "matched": high["paired"],
        "accuracy_time": [
            adaptive["additional_enclosure"]["median_ms"],
            adaptive["interval_batch"]["median_ms"],
            time["interval_batch"]["all_observation_widths_within_tolerance"],
            adaptive["interval_batch"]["all_observation_widths_within_tolerance"],
        ],
        "refinements": results["refinements"],
        "range": results["range"],
        "solid": independent["levels"][-1]["solid"]["observations_uv"],
        "solid_nodes": independent["levels"][-1]["mesh"]["volume_nodes"],
        "solid_high": quadratic["solid"]["observations_uv"],
        "sheet_high": {
            k: [sum(case["observation_interval_v"][s]) * 5e5 for s in ("remote", "local")]
            for k, case in nominal.items()
        },
        "high_dofs": quadratic["mesh"]["volume_dofs"],
        "bridge": [
            [
                r["resistance_ohm"]["RA"] * 1e3,
                r["resistance_ohm"]["RB"] * 1e3,
                r["analytic_voltage_v"][0] * 1e6,
            ]
            for r in bridge["bridge_fresh_solves"]
            if r["corner_intervals_v"]
        ],
        "main_sheet": independent["sheet_report"]["observations_uv"],
        "device": [shunt["outside_count"], len(shunt["readings"])],
        "interval_time": [
            time[k]["median_ms"] for k in ("extraction", "additional_enclosure", "interval_batch")
        ],
        "geometry": {str(k): v for k, v in geometry.items()},
        "pads": pads,
        "codes": source["provenance"]["code_sha256"],
        "coil": [
            windings[key] for key in ("fem_mape_pct", "baseline_mape_pct", "alternate_copper_mape_pct")
        ],
        "vias": [
            [r[key] * 1e6 for key in ("thin_ohm", "solid_ohm")] + [r["fem"][-1]["model_ohm"] * 1e6]
            for r in sorted(cases, key=lambda t: t["orientation"], reverse=True)
            if r["height_mm"] == 0.165 and r["aperture_deg"] == 90
        ],
        "tiny": analogue["cases"]["minus_5nV"]["pads_fem_nv"],
        "timings": [
            uptake["full_extraction"]["median_ms"],
            uptake["batch"][-1]["median_ms"],
            uptake["batch"][-1]["accepted_rows"],
        ],
    }


def build():
    template = Path(__file__).with_name("overview.template.html").read_text(encoding="utf-8")
    data = json.dumps(payload(), allow_nan=False, separators=(",", ":")).replace("<", r"\u003c")
    page = template.replace("__DATA__", data)
    (OUT / "index.html").write_text(page, encoding="utf-8")


if __name__ == "__main__":
    build()
