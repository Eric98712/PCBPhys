"""Create straight SI fixtures in a new directory with KiCad's actual zone fills.

Keeps the editable board in KiCad 8 syntax while using KiCad 10 to refill a
temporary copy. Nothing is routed, refilled or saved in an existing project.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from pathlib import Path
from uuid import NAMESPACE_URL, uuid5

import sexpdata


def uid(label):
    return f'(uuid "{uuid5(NAMESPACE_URL, "pcbphys/si-fixtures/" + label)}")'


def contact(ref="REF**", x=0, y=0, net_id=0, net=""):
    face = "B" if net == "GND" else "F"
    align = " (justify mirror)" if face == "B" else ""
    if net_id:
        head = f'(footprint "SIPorts:End_0.4" (layer "{face}.Cu") {uid(ref)} (at {x} {y})'
        link = f'(net {net_id} "{net}")'
    else:
        head = '(footprint "End_0.4" (version 20240108) (generator "pcbphys") (layer "F.Cu")'
        link = ""
    return f'''{head}
    (property "Reference" "{ref}" (at 0 0 0) (layer "{face}.SilkS") (hide yes)
      {uid(ref + "-ref")} (effects (font (size 0.9 0.9) (thickness 0.14)){align}))
    (property "Value" "End_0.4" (at 0 0 0) (layer "{face}.Fab") (hide yes)
      {uid(ref + "-value")} (effects (font (size 0.8 0.8) (thickness 0.12)){align}))
    (attr exclude_from_pos_files exclude_from_bom)
    (fp_rect (start -0.3 -0.3) (end 0.3 0.3)
      (stroke (width 0.05) (type solid)) (fill none) (layer "{face}.CrtYd") {uid(ref + "-court")})
    (pad "1" smd circle (at 0 0) (size 0.4 0.4) (layers "{face}.Cu" "{face}.Mask")
      {link} {uid(ref + "-pad")}))'''


def drawing(case, fill=""):
    header = f"""(kicad_pcb (version 20240108) (generator "pcbphys")
  (general (thickness 0.27))
  (paper "A4")
  (title_block (title "PCBPhys SI / {case}")
    (comment 1 "Synthetic extraction test. Ideal port planes. Not for fabrication."))
  (layers
    (0 "F.Cu" signal)
    (31 "B.Cu" signal)
    (34 "B.Paste" user "B.Paste")
    (35 "F.Paste" user "F.Paste")
    (36 "B.SilkS" user "B.Silkscreen")
    (37 "F.SilkS" user "F.Silkscreen")
    (38 "B.Mask" user)
    (39 "F.Mask" user)
    (44 "Edge.Cuts" user)
    (46 "B.CrtYd" user "B.Courtyard")
    (47 "F.CrtYd" user "F.Courtyard")
    (48 "B.Fab" user)
    (49 "F.Fab" user))
  (setup
    (stackup
      (layer "F.Cu" (type "copper") (thickness 0.035))
      (layer "dielectric 1" (type "core") (thickness 0.2) (material "FR4") (epsilon_r 4.2))
      (layer "B.Cu" (type "copper") (thickness 0.035)))
    (pad_to_mask_clearance 0))
  (net 0 "")"""
    signals = ["AGG", "VIC"] if case in ("pair", "wide") else ["SIG"]
    nets = [*signals, "GND"]
    parts = [f'(net {n} "{name}")' for n, name in enumerate(nets, 1)]
    parts.append(f"""(gr_rect (start 94 69) (end 156 84)
    (stroke (width 0.05) (type default)) (fill none) (layer "Edge.Cuts") {uid("outline")})""")
    parts.append(f"""(gr_text "PCBPhys SI    /    {case.upper()}    /    EVAL ONLY" (at 125 71.5)
    (layer "F.SilkS") {uid("title")} (effects (font (size 1 1) (thickness 0.15))))""")
    runs = (
        [(100, 150, 0.4)]
        if case in ("pair", "wide", "control")
        else [(100, 115, 0.4), (115, 135, 0.2), (135, 150, 0.4)]
    )
    for i, net in enumerate(signals, 1):
        y = 76 + (1.2 if case == "wide" else 0.7) * (i - 1)
        parts.extend([contact(f"P{i}A", 100, y, i, net), contact(f"P{i}B", 150, y, i, net)])
        for a, b, w in runs:
            parts.append(
                f'(segment (start {a} {y:g}) (end {b} {y:g}) (width {w}) (layer "F.Cu") '
                f"(net {i}) {uid(f'track-{net}-{a}')})"
            )
    parts.append(contact("PG", 97, 81, len(nets), "GND"))
    slot = ""
    if case == "split":
        slot = "\n    (polygon (pts (xy 124 73) (xy 124 79) (xy 126 79) (xy 126 73)))"
    parts.append(f"""(zone (net {len(nets)}) (net_name "GND") (layer "B.Cu") {uid("plane")}
    (hatch edge 0.5) (connect_pads yes (clearance 0.2))
    (min_thickness 0.15) (filled_areas_thickness no)
    (fill yes (thermal_gap 0.3) (thermal_bridge_width 0.3))
    (polygon (pts (xy 95 70) (xy 155 70) (xy 155 83) (xy 95 83))){slot}
    {fill})""")
    return header + "\n  " + "\n  ".join(parts) + "\n)\n"


def generate(folder: Path, cli: Path):
    folder.mkdir(parents=True, exist_ok=False)
    lib = folder / "SIPorts.pretty"
    lib.mkdir()
    (lib / "End_0.4.kicad_mod").write_text(contact() + "\n", encoding="utf8", newline="\n")
    table = """(fp_lib_table
  (version 7)
  (lib (name "SIPorts")(type "KiCad")(uri "${KIPRJMOD}/SIPorts.pretty")(options "")(descr "SI ports"))
)
"""
    (folder / "fp-lib-table").write_text(table, encoding="utf8", newline="\n")
    with tempfile.TemporaryDirectory(prefix="pcbphys-si-drc-") as scratch:
        report = Path(scratch) / "check.drc-report"
        drc = [str(cli), "pcb", "drc", "--severity-all", "--format", "json", "-o", str(report)]
        for case in ("step", "pair", "split", "control", "wide"):
            path = folder / f"{case}.kicad_pcb"
            # This scratch board is newly generated and not an open KiCad project.
            path.write_text(drawing(case), encoding="utf8", newline="\n")
            subprocess.run([*drc, "--refill-zones", "--save-board", str(path)], check=True)
            native = sexpdata.loads(path.read_text(encoding="utf8"), nil=None, true=None)
            (zone,) = (v for v in native if isinstance(v, list) and str(v[0]) == "zone")
            (saved,) = (v for v in zone if isinstance(v, list) and str(v[0]) == "filled_polygon")
            fill = sexpdata.dumps(saved).replace(" (xy ", "\n      (xy ")
            path.write_text(drawing(case, fill), encoding="utf8", newline="\n")
            subprocess.run([*drc, str(path)], check=True)
            result = json.loads(report.read_bytes())
            if result["violations"] or result["unconnected_items"]:
                raise RuntimeError(f"{case}: {result}")
            print(f"{case}: KiCad {result['kicad_version']} native DRC OK")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kicad-cli", type=Path, required=True)
    parser.add_argument("new_directory", type=Path)
    args = parser.parse_args()
    generate(args.new_directory.resolve(), args.kicad_cli.resolve(strict=True))
