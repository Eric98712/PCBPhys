"""Replay one archived public Bx coil half-board with KiCad and PCBPhys.

Pass a directory containing the three original files documented in
docs/assembly-evidence.md. Never modifies the source files or downloads them.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import re
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
import shapely as sh

from pcbphys.evaluate import solve
from pcbphys.geometry import prepare

REF = "3a7d5fead86a9eb3120f1b81cd4e45369cc902d0"
SOURCE = f"https://github.com/opm-martinos/opm_coils/tree/{REF}/hardware/Bx_coil/first"
PCB = "coil_template_first.kicad_pcb"
DRILL = "coil_template_first-PTH.drl"
STACK = "coil_template_first-job.gbrjob"
FILES = {
    PCB: "884126b96bf9df25484c5aa1bbc3e37f9bc9ef800deac561f26c3c98e1d4ca83",
    DRILL: "c7058867e5908287302c7d490e2892663d078234cf337270ca6812c6c77d3470",
    STACK: "b5dc07068787d8a7e3fa705792788d21a17e63f052e45a70a2eee349a1e5fe19",
}
V11 = b"a7a330a4-1d2d-42c4-93c9-59498d9cd3ba"
V15 = b"e3e07e46-e5c1-4466-953d-998abbdd2f93"
EDGES_MM = (10, 7, 6, 5)


def _check_files(folder: Path) -> dict[str, bytes]:
    data = {}
    for name, expected in FILES.items():
        content = (folder / name).read_bytes()
        if hashlib.sha256(content).hexdigest() != expected:
            raise ValueError(f"Unexpected source revision or line endings in {name}")
        data[name] = content
    return data


def _drills(text: str) -> Counter:
    """The pinned files use a single 2 mm tool, absolute metric decimal XY hits."""
    if (
        "METRIC" not in text
        or "G90" not in text
        or re.findall(r"^T\d+C.*$", text, re.MULTILINE) != ["T1C2.000"]
    ):
        raise ValueError("Unexpected Excellon units, coordinates, or tools")
    return Counter(re.findall(r"^X-?[\d.]+Y-?[\d.]+$", text, re.MULTILINE))


def _kicad(cli: str, source: Path, pth_file: bytes) -> dict:
    drc = source.with_suffix(".drc.json")
    subprocess.run(
        [cli, "pcb", "drc", "--format", "json", "--severity-all", "-o", str(drc), str(source)],
        check=True,
        timeout=120,
    )
    report = json.loads(drc.read_bytes())
    subprocess.run(
        [
            cli,
            "pcb",
            "export",
            "drill",
            "--format",
            "excellon",
            "--excellon-units",
            "mm",
            "--excellon-zeros-format",
            "decimal",
            "--drill-origin",
            "absolute",
            "-o",
            str(source.parent),
            str(source),
        ],
        check=True,
        timeout=120,
    )
    actual = _drills(source.with_suffix(".drl").read_text(encoding="utf-8"))
    archive = _drills(pth_file.decode("utf-8"))
    if actual != archive or len(archive) != 15 or archive.total() != 16:
        raise ValueError("Drill export differs from the archived 16 hits on 15 locations")
    return {
        "kicad_version": report["kicad_version"],
        "drc_scope": "isolated PCB file, no project or external footprint library",
        "drc_counts": dict(Counter(v["severity"] for v in report["violations"])),
        "violations": [
            {
                "type": v["type"],
                "severity": v["severity"],
                "items": [
                    {"uuid": item["uuid"], "xy_mm": [item["pos"]["x"], item["pos"]["y"]]}
                    for item in v["items"]
                ],
            }
            for v in report["violations"]
        ],
        "unconnected_items": len(report["unconnected_items"]),
        "archived_and_exported_drill_hits_equal": True,
        "drill_diameter_mm": 2,
        "drill_commands": archive.total(),
        "unique_positions": len(archive),
        "repeated_excellon_xy": {k: n for k, n in archive.items() if n > 1},
    }


def _one_barrel(content: bytes) -> bytes:
    """Explicit counterfactual only. Keep V11, omit the co-located V15 record."""
    lines = content.splitlines(keepends=True)
    via = [line for line in lines if line.lstrip().startswith(b"(via ")]
    if (
        len(via) != 16
        or V11 not in via[10]
        or V15 not in via[14]
        or via[10].replace(V11, V15) != via[14]
    ):
        raise ValueError("The two via records do not match exactly apart from their IDs")
    lines.remove(via[14])
    return b"".join(lines)


def _measure_cleanup(board) -> dict:
    # Reuse the resolved explicit geometry. Without a KiCad input the solver
    # bypasses only the post-overlay removal of nearly coincident vertices.
    original = prepare(board.job)
    result = {}
    for layer, sheet in board.sheets.items():
        (net,) = sheet.copper
        p, q = original.sheets[layer].copper[net], sheet.copper[net]
        before, after = sh.get_coordinates(p), sh.get_coordinates(q)
        kept = set(map(tuple, after))
        removed = sh.points([v for v in before if tuple(v) not in kept])
        nearest = sh.STRtree(sh.points(after)).query_nearest(removed, return_distance=True)[1]
        result[layer] = {
            "deleted_vertices": len(before) - len(after),
            "max_removed_to_kept_vertex_mm": float(np.max(nearest, initial=0)),
            "max_removed_to_new_boundary_mm": float(np.max(sh.distance(removed, q.boundary), initial=0)),
            "symmetric_difference_mm2": p.symmetric_difference(q).area,
            "geos_equals": p.equals(q),
            "both_valid": p.is_valid and q.is_valid,
            "before_after_islands": [len(g.geoms) for g in (p, q)],
            "before_after_holes": [sum(len(x.interiors) for x in g.geoms) for g in (p, q)],
            "before_after_min_gap_mm": [
                min(i.distance(j) for i, j in itertools.combinations(g.geoms, 2)) for g in (p, q)
            ],
        }
    return result


def _task(path: str, step: float) -> dict:
    return {
        "format": "pcbphys.dc/1",
        "name": "Bx first half-board diagnostic",
        "layers": [
            {"id": "F.Cu", "z_mm": 0, "thickness_um": 70},
            {"id": "B.Cu", "z_mm": 1.53, "thickness_um": 70},
        ],
        "temperature_c": 20,
        "material": {"rho20_ohm_m": 1.724e-8},
        "kicad": {"path": path, "plating_um": 25},
        "contacts": [
            {"id": "positive", "pad": "J2.1", "mode": "ideal"},
            {"id": "negative", "pad": "J1.1", "mode": "ideal"},
        ],
        "ports": [{"id": "drive", "positive": "positive", "negative": "negative"}],
        "cases": [{"id": "diagnostic", "currents_a": {"drive": 1}}],
        "settings": {"max_edge_mm": step, "levels": 2, "max_nodes": 350000},
    }


def run(folder: Path, cli: str) -> dict:
    data = _check_files(folder)
    records = re.findall(rb"\(segment \(start (\S+) (\S+)\) \(end (\S+) (\S+)\) \(width 5\)", data[PCB])
    length_m = (
        math.fsum(math.hypot(float(x1) - float(x0), float(y1) - float(y0)) for x0, y0, x1, y1 in records)
        / 1000
    )
    stack = json.loads(data[STACK])["MaterialStackup"]
    result = {
        "scope": "One Bx half-board. No matched half-board measurement or hardware error estimate.",
        "source": SOURCE,
        "source_sha256": FILES,
        "archived_stack_copper_um": {
            r["Name"]: 1000 * r["Thickness"] for r in stack if r["Type"] == "Copper"
        },
        "segments_5mm": len(records),
        "length_m": length_m,
        "assumptions": "Paper 70 um copper, 1.53 mm center spacing, assumed 25 um plating, 20 C, ideal pad contacts",
    }
    with tempfile.TemporaryDirectory(prefix="pcbphys-bx-") as scratch:
        root = Path(scratch)
        source = root / PCB
        source.write_bytes(data[PCB])
        result["kicad"] = _kicad(cli, source, data[DRILL])
        try:
            solve(_task(PCB, EDGES_MM[0]), base_dir=root)
        except ValueError as exc:
            if "Overlapping via barrels" not in str(exc):
                raise
            result["as_supplied"] = {"status": "invalid", "detail": str(exc)}
        else:
            raise ArithmeticError("Overlapping barrels should have been rejected")

        copy = root / "one_barrel.kicad_pcb"
        copy.write_bytes(_one_barrel(data[PCB]))
        result["variant"] = {
            "assumption": "One physical barrel per unique XY position",
            "kept": V11.decode(),
            "removed": V15.decode(),
            "sha256": hashlib.sha256(copy.read_bytes()).hexdigest(),
        }
        runs = []
        for edge in EDGES_MM:
            analysis = solve(_task(copy.name, edge), base_dir=root)
            if not runs:
                result["overlay_diagnostics"] = _measure_cleanup(analysis.board)
                result["warnings"] = analysis.report["warnings"]
            report = analysis.report
            quality = report["quality"]
            levels = quality["levels"]
            resistance = report["z_ohm"][0][0]
            coarse = resistance - report["mesh_delta"]["z_ohm"][0][0]
            runs.append(
                {
                    "status": report["status"],
                    "reasons": quality["reasons"],
                    "max_edges_mm": [level["max_edge_mm"] for level in levels],
                    "nodes": [level["mesh_nodes"] for level in levels],
                    "checks": [level["checks"] for level in levels],
                    "resistance_ohm": [coarse, resistance],
                    "change_pct_of_fine": 100 * (resistance - coarse) / resistance,
                    "layer_loss_w_per_a2": levels[-1]["changes"]["layer_loss_w_per_a2"],
                    "layer_loss_w": report["cases"][0]["layer_loss_w"],
                    "flux_indicator": quality["flux_indicator"]["max"],
                    "provenance": report["provenance"],
                    "result_sha256": report["result_sha256"],
                }
            )
            print(f"{edge:g} -> {edge / 2:g} mm, {report['status']}, {resistance:.8f} Ohm", flush=True)
            del analysis
        result["diagnostic_runs"] = runs
        result["accepted_runs"] = sum(r["status"] == "ok" for r in runs)
        result["total_runs"] = len(runs)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    parser.add_argument("--cli", default="kicad-cli")
    parser.add_argument("-o", "--output", type=Path, default=Path("artifacts/coil_replay.json"))
    args = parser.parse_args()
    if args.output.resolve() in {(args.source_dir / name).resolve() for name in FILES}:
        parser.error("Output would replace an input file")
    result = run(args.source_dir, args.cli)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
