"""Regenerate the KiCad 8-format shared-return draft and its two local pad definitions.

Only the explicitly selected directory is written. Review hand edits before
regenerating into an existing directory. All locations and lengths are mm.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from uuid import NAMESPACE_URL, uuid5

NAMES = ("GND",)
WIDTHS = {"force": 3.0, "sense": 1.5}
LIB = "ReturnPads"
FORMAT = 20240108


def uid(label):
    return f'(uuid "{uuid5(NAMESPACE_URL, "pcbphys/shared-return-draft/" + label)}")'


def footprint(kind, ref="REF**", x=0, y=0, net_id=0):
    side = WIDTHS[kind]
    extent = side / 2 + 0.25
    name = f"Contact_{side:.1f}mm"
    if net_id:
        key = f"{LIB}:{name}"
        prefix = f'(footprint "{key}" (layer "F.Cu") {uid(ref)} (at {x} {y})'
        net = f'(net {net_id} "{NAMES[net_id - 1]}")'
    else:
        prefix = f'(footprint "{name}" (version {FORMAT}) (generator "pcbphys") (layer "F.Cu")'
        net = ""
    tag = f"{name}-{ref}"
    return f'''{prefix}
    (property "Reference" "{ref}" (at 0 {extent + 0.9} 0) (layer "F.SilkS")
      {uid(tag + "-ref")}
      (effects (font (size 0.9 0.9) (thickness 0.14))))
    (property "Value" "{name}" (at 0 0 0) (layer "F.Fab") (hide yes)
      {uid(tag + "-value")}
      (effects (font (size 0.8 0.8) (thickness 0.12))))
    (attr exclude_from_pos_files exclude_from_bom)
    (fp_rect (start {-extent} {-extent}) (end {extent} {extent})
      (stroke (width 0.05) (type solid)) (fill none) (layer "F.CrtYd") {uid(tag + "-court")})
    (pad "1" smd rect (at 0 0) (size {side} {side}) (layers "F.Cu" "F.Mask")
      {net} {uid(tag + "-pad")}))'''


def segment(net_id, x1, y1, x2, y2, width, face="F"):
    tag = f"{face}-{net_id}-{x1}-{y1}-{x2}-{y2}"
    return (
        f"(segment (start {x1} {y1}) (end {x2} {y2}) (width {width}) "
        f'(layer "{face}.Cu") (net {net_id}) {uid(tag)})'
    )


def label(value, x, y, height=1):
    tag = f"text-{x}-{y}"
    return (
        f'(gr_text "{value}" (at {x} {y}) (layer "F.SilkS") {uid(tag)} '
        f"(effects (font (size {height} {height}) (thickness 0.16))))"
    )


def board():
    head = f"""(kicad_pcb (version {FORMAT}) (generator "pcbphys")
  (general (thickness 1.6))
  (paper "A4")
  (title_block
    (title "Shared-return DC coupon")
    (rev "C0")
    (comment 1 "Engineering draft. Not released for fabrication."))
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
  (setup (pad_to_mask_clearance 0))
  (net 0 "")"""
    items = [f'(net {k} "{net}")' for k, net in enumerate(NAMES, 1)]
    items.append(f"""(gr_rect (start 100 60) (end 156 94)
    (stroke (width 0.05) (type default)) (fill none) (layer "Edge.Cuts") {uid("outline")})""")
    items.append(label("SHARED RETURN    /    DC    /    C0", 128, 62.5, 1.15))
    for y in (64.5, 89.5):
        items.append(
            f"(gr_line (start 102 {y}) (end 154 {y}) (stroke (width 0.15) "
            f'(type solid)) (layer "F.SilkS") {uid(f"border-{y}")})'
        )
    for n, (role, x, y) in enumerate(
        [
            ("STAR", 105, 77),
            ("POWER", 151, 70),
            ("ANALOG", 151, 84),
            ("REMOTE", 114, 68),
            ("ADC", 141, 86),
            ("LOCAL", 141, 68),
        ],
        1,
    ):
        kind = "force" if n <= 3 else "sense"
        items.append(footprint(kind, f"TP{n}", x, y, 1))
        polarity = {1: "F-", 2: "F+", 3: "F+", 4: "S-", 5: "S+", 6: "S-"}[n]
        items.append(label(f"{role} {polarity}", x, y - (2.85 if n <= 3 else 1.85), 0.85))
    items.extend(
        [
            # Two 6 mm buses share the narrower section. Rounded end caps extend
            # into the neck. Its effective length differs from the segment length.
            segment(1, 105, 77, 118, 77, 6),
            segment(1, 118, 77, 132, 77, 1),
            segment(1, 132, 77, 145, 77, 6),
            # Mirror-image force arms. Both ports terminate at STAR.
            segment(1, 145, 70, 145, 84, 4),
            segment(1, 145, 70, 151, 70, 3),
            segment(1, 145, 84, 151, 84, 3),
            # No current is imposed on these three high-impedance pickoffs.
            segment(1, 114, 77, 114, 68, 0.4),
            segment(1, 141, 77, 141, 86, 0.4),
            segment(1, 141, 77, 141, 68, 0.4),
            label("F+ TO STAR      /      ADC - REF", 128, 91.5, 1.0),
        ]
    )
    return head + "\n  " + "\n  ".join(items) + "\n)\n"


def generate(root: Path):
    folder = root / (LIB + ".pretty")
    folder.mkdir(parents=True, exist_ok=True)
    for kind, side in WIDTHS.items():
        (folder / f"Contact_{side:.1f}mm.kicad_mod").write_text(
            footprint(kind) + "\n", encoding="utf-8", newline="\n"
        )
    (root / "fp-lib-table").write_text(
        '(fp_lib_table\n  (version 7)\n  (lib (name "ReturnPads")(type "KiCad")'
        '(uri "${KIPRJMOD}/ReturnPads.pretty")(options "")(descr "Shared-return contact pads"))\n)\n',
        encoding="utf-8",
        newline="\n",
    )
    (root / "return_coupon.kicad_pcb").write_text(board(), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    generate(parser.parse_args().directory)
