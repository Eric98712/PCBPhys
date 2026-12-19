"""Build new KiCad fixtures in an empty directory, with native fills and DRC."""

from __future__ import annotations

import argparse
import json
import runpy
import subprocess
import tempfile
from pathlib import Path

import sexpdata

si = runpy.run_path(str(Path(__file__).resolve().parents[2] / "si/boards/generate.py"))
uid = si["uid"]
contact = si["contact"]
CASES = {"via-far": [3], "via-near": [1], "via-double": [1, -1], "via-skew": [1, -2]}


def drawing(case, fills=()):
    if case == "slot-short":
        return (
            si["drawing"]("split", fills[0] if fills else "")
            .replace("SI / split", "Loop / slot-short")
            .replace("SI    /    SPLIT", "LOOP    /    SHORT SLOT")
            .replace(
                "(xy 124 73) (xy 124 79) (xy 126 79) (xy 126 73)",
                "(xy 124 74.5) (xy 124 77.5) (xy 126 77.5) (xy 126 74.5)",
            )
        )
    header = si["drawing"]("step").split("  (footprint", 1)[0]
    header = (
        header.replace("0.27)", "1.54)")
        .replace("SI / step", "Loop / " + case)
        .replace("SI    /    STEP", "LOOP    /    " + case.upper())
        .replace(
            '(31 "B.Cu" signal)', '(1 "In1.Cu" power)\n    (2 "In2.Cu" power)\n    (31 "B.Cu" signal)'
        )
        .replace(
            '(layer "dielectric 1" (type "core") (thickness 0.2) (material "FR4") (epsilon_r 4.2))',
            """(layer "dielectric 1" (type "prepreg") (thickness 0.2) (material "FR4") (epsilon_r 4.2))
      (layer "In1.Cu" (type "copper") (thickness 0.035))
      (layer "dielectric 2" (type "core") (thickness 1) (material "FR4") (epsilon_r 4.2))
      (layer "In2.Cu" (type "copper") (thickness 0.035))
      (layer "dielectric 3" (type "prepreg") (thickness 0.2) (material "FR4") (epsilon_r 4.2))""",
        )
    )
    # Put the second port on B.Cu using the matching mirrored library contact.
    parts = [
        contact("PA", 110, 76, 1, "SIG"),
        contact("PB", 140, 76, 1, "GND").replace('"GND"', '"SIG"'),
    ]
    for face, x in [("F", 110), ("B", 140)]:
        parts.append(
            f'(segment (start {x} 76) (end 125 76) (width 0.4) (layer "{face}.Cu") (net 1) {uid(face + "-arm")})'
        )
    for i, dy in enumerate([0, *CASES[case]]):
        parts.append(
            f'(via (at 125 {76 + dy}) (size 0.6) (drill 0.3) (layers "F.Cu" "B.Cu") (net {1 if i == 0 else 2}) {uid("barrel-" + str(i))})'
        )
    g_y = 76 + CASES[case][0]
    parts.append(contact("PG", 126.5, g_y, 2, "GND"))
    parts.append(
        f'(segment (start 126.5 {g_y}) (end 125 {g_y}) (width 0.4) (layer "B.Cu") (net 2) {uid("ground-arm")})'
    )
    for i, layer in enumerate(["In1.Cu", "In2.Cu"]):
        parts.append(f"""(zone (net 2) (net_name "GND") (layer "{layer}") {uid(layer)}
    (hatch edge 0.5) (connect_pads yes (clearance 0.2))
    (min_thickness 0.15) (filled_areas_thickness no)
    (fill yes (thermal_gap 0.3) (thermal_bridge_width 0.3))
    (polygon (pts (xy 95 70) (xy 155 70) (xy 155 83) (xy 95 83)))
    {fills[i] if fills else ""})""")
    return header + "\n  ".join(parts) + "\n)\n"


def generate(folder: Path, cli: Path):
    folder.mkdir(parents=True, exist_ok=False)
    lib = folder / "SIPorts.pretty"
    lib.mkdir()
    (lib / "End_0.4.kicad_mod").write_text(contact() + "\n", encoding="utf-8", newline="\n")
    (folder / "fp-lib-table").write_bytes(
        (Path(__file__).resolve().parents[2] / "si/boards/fp-lib-table").read_bytes()
    )
    with tempfile.TemporaryDirectory(prefix="pcbphys-loop-") as tmp:
        report = Path(tmp) / "check.json"
        cmd = [str(cli), "pcb", "drc", "--severity-all", "--format", "json", "-o", str(report)]
        for case in [*CASES, "slot-short"]:
            board = folder / (case + ".kicad_pcb")
            board.write_text(drawing(case), encoding="utf-8", newline="\n")
            subprocess.run([*cmd, "--refill-zones", "--save-board", str(board)], check=True)
            root = sexpdata.loads(board.read_text(encoding="utf-8"), nil=None, true=None)
            fills = {}
            for z in (a for a in root if isinstance(a, list) and str(a[0]) == "zone"):
                (fill,) = (f for f in z if isinstance(f, list) and str(f[0]) == "filled_polygon")
                (name,) = (f[1] for f in fill if isinstance(f, list) and str(f[0]) == "layer")
                fills[name] = sexpdata.dumps(fill).replace(" (xy ", "\n      (xy ")
            board.write_text(
                drawing(case, [fills[k] for k in sorted(fills)]), encoding="utf-8", newline="\n"
            )
            subprocess.run([*cmd, str(board)], check=True)
            checks = json.loads(report.read_bytes())
            if checks["violations"] or checks["unconnected_items"]:
                raise RuntimeError(f"{case}: {checks}")
            print(f"{case}: KiCad {checks['kicad_version']} native DRC OK")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kicad-cli", type=Path, required=True)
    parser.add_argument("new_directory", type=Path)
    args = parser.parse_args()
    generate(args.new_directory.resolve(), args.kicad_cli.resolve(strict=True))
