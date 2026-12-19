"""Synthetic 4-layer passive coupling coupons with native refill and DRC."""

from __future__ import annotations

import argparse
import json
import runpy
import subprocess
import tempfile
from pathlib import Path

import sexpdata

EX = Path(__file__).resolve().parents[2]
ml = runpy.run_path(str(EX / "multilayer/boards/generate.py"))
uid, contact = ml["uid"], ml["contact"]
CASES = ("partial-4", "partial-4-wide", "partial-4-slot", "stepped-4")


def drawing(case, fill=""):
    if case not in CASES:
        raise ValueError(case)
    header = ml["header"](case, 4, ["AGG", "VIC", "GND"], ["In1.Cu"])
    header = header.replace("(start 94 69) (end 156 84)", "(start 79 69) (end 171 84)")
    hole = (
        "(polygon (pts (xy 124 73) (xy 124 79) (xy 126 79) (xy 126 73)))"
        if case.endswith("slot")
        else ""
    )
    parts = [
        f"""(zone (net 3) (net_name "GND") (layer "In1.Cu") {uid("plane-partial")}
    (hatch edge 0.5) (connect_pads yes (clearance 0.2))
    (min_thickness 0.15) (filled_areas_thickness no)
    (fill yes (thermal_gap 0.3) (thermal_bridge_width 0.3))
    (polygon (pts (xy 80 70) (xy 170 70) (xy 170 83) (xy 80 83))) {hole}
    {fill})""",
        contact("PG", 84, 81, 3, "GND"),
        f'(via (at 82 81) (size 0.6) (drill 0.3) (layers "F.Cu" "B.Cu") (net 3) {uid("link")})',
        f'(segment (start 82 81) (end 84 81) (width 0.4) (layer "B.Cu") (net 3) {uid("return")})',
    ]
    tall = case == "stepped-4"
    y = 76.99 if case.endswith("wide") else (76.68 if tall else 76.59)
    # VIC is 80 mm long. Deliberately reverse and split records on both nets.
    agg = (
        [(105, 116, 0.4), (116, 129, 0.2), (129, 145, 0.4)]
        if tall
        else [(119, 125, 0.4), (125, 131, 0.4)]
    )
    vic = [(85, 98, 0.4), (98, 122, 0.24), (122, 152, 0.24), (152, 165, 0.4)]
    if tall:
        vic = [(85, 98, 0.4), (98, 122, 0.24), (122, 138, 0.32), (138, 152, 0.24), (152, 165, 0.4)]
    for i, (net, y0, runs) in enumerate([("AGG", 76, agg), ("VIC", y, vic)], 1):
        parts.extend(
            [contact(f"P{i}A", runs[0][0], y0, i, net), contact(f"P{i}B", runs[-1][1], y0, i, net)]
        )
        for j, (a, b, w) in enumerate(reversed(runs)):
            if j % 2:
                a, b = b, a
            parts.append(
                f'(segment (start {a} {y0}) (end {b} {y0}) (width {w}) (layer "F.Cu") (net {i}) {uid(f"{net}-record-{j}")})'
            )
    return header + "\n  ".join(parts) + "\n)\n"


def generate(folder, cli):
    folder.mkdir(parents=True, exist_ok=False)
    lib = folder / "SIPorts.pretty"
    lib.mkdir()
    (lib / "End_0.4.kicad_mod").write_text(contact() + "\n", encoding="utf8", newline="\n")
    (folder / "fp-lib-table").write_bytes((EX / "si/boards/fp-lib-table").read_bytes())
    with tempfile.TemporaryDirectory() as tmp:
        report = Path(tmp) / "refill.json"
        cmd = [str(cli), "pcb", "drc", "--severity-all", "--format", "json", "-o", str(report)]
        for case in CASES:
            src = folder / (case + ".kicad_pcb")
            src.write_text(drawing(case), encoding="utf8", newline="\n")
            subprocess.run([*cmd, "--refill-zones", "--save-board", str(src)], check=True)
            root = sexpdata.loads(src.read_text(encoding="utf8"), nil=None, true=None)
            (z,) = (s for s in root if isinstance(s, list) and str(s[0]) == "zone")
            (poly,) = (p for p in z if isinstance(p, list) and str(p[0]) == "filled_polygon")
            fill = sexpdata.dumps(poly).replace(" (xy ", "\n      (xy ")
            src.write_text(drawing(case, fill), encoding="utf8", newline="\n")
            subprocess.run([*cmd, str(src)], check=True)
            checks = json.loads(report.read_bytes())
            if checks["violations"] or checks["unconnected_items"]:
                raise ValueError((case, checks["violations"][:3], checks["unconnected_items"][:3]))
            print(case, checks["kicad_version"], "clean", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--kicad-cli", type=Path, required=True)
    args = parser.parse_args()
    generate(args.out.resolve(), args.kicad_cli.resolve(strict=True))
