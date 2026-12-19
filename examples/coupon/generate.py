"""Regenerate the KiCad 8-format four-wire draft and its two local pad definitions.

Only the explicitly selected directory is written. Review hand edits before
regenerating into an existing directory. All locations and lengths are mm.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from uuid import NAMESPACE_URL, uuid5

NAMES = ("CAL", "A", "B")
WIDTHS = {"force": 3.0, "sense": 1.5}
LIB = "CouponPads"
FORMAT = 20240108


def uid(label):
    return f'(uuid "{uuid5(NAMESPACE_URL, "pcbphys/four-wire-draft/" + label)}")'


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
    (title "Four-wire DC coupon")
    (rev "D0")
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
    items.append(f"""(gr_rect (start 100 60) (end 160 104)
    (stroke (width 0.05) (type default)) (fill none) (layer "Edge.Cuts") {uid("outline")})""")
    items.append(label("4-WIRE     /     DC     /     D0", 130, 62, 1.1))
    for k, y in enumerate((70, 84, 98), 1):
        first = (k - 1) * 4 + 1
        items.extend(
            [
                footprint("force", f"TP{first}", 104, y, k),
                footprint("sense", f"TP{first + 1}", 114, y - 4, k),
                footprint("sense", f"TP{first + 2}", 146, y - 4, k),
                footprint("force", f"TP{first + 3}", 156, y, k),
                label("F+", 104, y - 2.8),
                label("F-", 156, y - 2.8),
                label("S+", 114, y - 5.9),
                label("S-", 146, y - 5.9),
                label(("CAL   2.0 mm", "A   0.5 mm", "B   2 x VIA")[k - 1], 130, y - 4, 1.1),
                segment(k, 104, y, 114, y, 2),
                segment(k, 146, y, 156, y, 2),
                segment(k, 114, y, 114, y - 4, 0.4),
                segment(k, 146, y, 146, y - 4, 0.4),
            ]
        )
        if k == 1:
            items.append(segment(k, 114, y, 146, y, 2))
        else:
            items.extend([segment(k, 114, y, 125, y, 2), segment(k, 135, y, 146, y, 2)])
            if k == 2:
                items.append(segment(k, 125, y, 135, y, 0.5))
            else:
                items.append(segment(k, 125, y, 135, y, 2, "B"))
                for x in (125, 135):
                    items.append(
                        f"(via (at {x} {y}) (size 1.6) (drill 0.5) "
                        f'(layers "F.Cu" "B.Cu") (net {k}) {uid(f"via-{x}")})'
                    )
    for y in (74.5, 88.5):
        items.append(
            f"(gr_line (start 102 {y}) (end 158 {y}) (stroke (width 0.15) "
            f'(type solid)) (layer "F.SilkS") {uid(f"divider-{y}")})'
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
        '(fp_lib_table\n  (version 7)\n  (lib (name "CouponPads")(type "KiCad")'
        '(uri "${KIPRJMOD}/CouponPads.pretty")(options "")(descr "Four-wire contact pads"))\n)\n',
        encoding="utf-8",
        newline="\n",
    )
    (root / "four_wire.kicad_pcb").write_text(board(), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    generate(parser.parse_args().directory)
