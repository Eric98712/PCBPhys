"""Create new multilayer coupons in an empty directory. Refill only these generated files."""

from __future__ import annotations

import argparse
import json
import runpy
import subprocess
import tempfile
from pathlib import Path

import sexpdata

EX = Path(__file__).resolve().parents[2]
si = runpy.run_path(str(EX / "si/boards/generate.py"))
uid = si["uid"]
contact = si["contact"]
CASES = [
    "supply-4",
    "supply-6",
    "surface-4",
    "surface-4-gap",
    "surface-6",
    "buried-4",
    "buried-6",
    "buried-6-wide",
    "buried-6-gap",
    "buried-6-mixed",
    "barrel-6-near",
    "barrel-6-far",
    "barrel-6-double",
    "hop-6",
    "hop-6-mixed",
]
STACK = {
    4: [(0.2, 4.2), (0.2, 4.2), (1.06, 4.2)],
    6: [(0.16, 4.1), (0.18, 3.7), (0.30, 4.4), (0.59, 4.2), (0.16, 4.1)],
}


def header(case, n, nets, planes):
    layers = ["F.Cu", *(f"In{i}.Cu" for i in range(1, n - 1)), "B.Cu"]
    header = si["drawing"]("step").split("  (net 1 ", 1)[0]
    upper, lower = header.split('(layer "dielectric 1"', 1)
    lower = lower[lower.index('(layer "B.Cu"') :]
    stack = []
    for i, (h, er) in enumerate(STACK[n], 1):
        kind = "prepreg" if i % 2 else "core"
        stack.append(
            f'(layer "dielectric {i}" (type "{kind}") (thickness {h}) (material "FR4") (epsilon_r {er}))'
        )
        if i < n - 1:
            stack.append(f'(layer "{layers[i]}" (type "copper") (thickness 0.035))')
    header = upper + "\n      ".join(stack) + "\n      " + lower
    copper = [
        f'({i} "{l}" {"power" if l in planes else "signal"})' for i, l in enumerate(layers[1:-1], 1)
    ]
    text = header.replace("0.27)", "1.6)").replace("SI / step", "Multilayer / " + case)
    text = text.replace('(31 "B.Cu" signal)', "\n    ".join(copper + ['(31 "B.Cu" signal)']))
    return (
        text
        + "\n  ".join(
            [
                *(f'(net {i} "{net}")' for i, net in enumerate(nets, 1)),
                f'(gr_rect (start 94 69) (end 156 84) (stroke (width 0.05) (type default)) (fill none) (layer "Edge.Cuts") {uid("outline")})',
                f'(gr_text "PCBPhys ML   /   {case.upper()}   /   EVAL ONLY" (at 125 71.5) (layer "F.SilkS") {uid("title")} (effects (font (size 0.85 0.85) (thickness 0.13))))',
            ]
        )
        + "\n  "
    )


def drawing(case, fills=None):
    kind, digits, *flags = case.split("-")
    n = int(digits)
    nets = (
        ["BUS"]
        if kind == "supply"
        else ["SIG", "GND"]
        if kind in ("barrel", "hop")
        else ["AGG", "VIC", "GND"]
    )
    if "mixed" in flags:
        nets.append("VDD")
    parts = []
    planes = {}

    def add(s):
        parts.append(s)

    def zone(layer, net, *, gap=False, supply=False):
        planes[layer] = net
        hole = "(polygon (pts (xy 124 73) (xy 124 79) (xy 126 79) (xy 126 73)))" if gap else ""
        pts = (
            "(xy 122 73) (xy 128 73) (xy 128 79) (xy 122 79)"
            if supply
            else "(xy 95 70) (xy 155 70) (xy 155 83) (xy 95 83)"
        )
        add(f"""(zone (net {nets.index(net) + 1}) (net_name "{net}") (layer "{layer}") {uid(layer)}
    (hatch edge 0.5) (connect_pads yes (clearance 0.2))
    (min_thickness 0.15) (filled_areas_thickness no)
    (fill yes (thermal_gap 0.3) (thermal_bridge_width 0.3))
    (polygon (pts {pts})) {hole}
    {fills[layer] if fills else ""})""")

    def via(x, y, net):
        add(
            f'(via (at {x} {y}) (size 0.6) (drill 0.3) (layers "F.Cu" "B.Cu") (net {nets.index(net) + 1}) {uid("hole" + str(len(parts)))})'
        )

    def trace(x1, x2, y, layer, net, w=0.4):
        add(
            f'(segment (start {x1} {y}) (end {x2} {y}) (width {w}) (layer "{layer}") (net {nets.index(net) + 1}) {uid("track" + str(len(parts)))})'
        )

    def pad(ref, x, y, net, bottom=False):
        add(
            contact(ref, x, y, nets.index(net) + 1, "GND" if bottom else net).replace(
                '"GND"', f'"{net}"'
            )
        )

    if kind == "supply":
        pad("PIN", 119, 76, "BUS")
        pad("POUT", 131, 76, "BUS", True)
        trace(119, 124, 76, "F.Cu", "BUS", 1.2)
        trace(126, 131, 76, "B.Cu", "BUS", 1.2)
        via(124, 76, "BUS")
        via(126, 76, "BUS")
        for i in range(1, n - 1):
            zone(f"In{i}.Cu", "BUS", supply=True)
    elif kind == "hop":
        pad("PA", 108, 76, "SIG", True)
        pad("PB", 142, 76, "SIG", True)
        for x in (110, 125, 140):
            via(x, 76, "SIG")
            via(x, 77, "GND")
        for a, b, layer in [
            (108, 110, "B.Cu"),
            (110, 125, "In1.Cu"),
            (125, 140, "In3.Cu"),
            (140, 142, "B.Cu"),
        ]:
            trace(a, b, 76, layer, "SIG", 0.24)
        pad("PG", 126.5, 77, "GND", True)
        trace(125, 126.5, 77, "B.Cu", "GND")
        for ref in ("F.Cu", "In2.Cu", "In4.Cu"):
            zone(ref, "VDD" if ref == "In4.Cu" and "mixed" in flags else "GND")
        if "mixed" in flags:
            pad("PP", 126.5, 79, "VDD", True)
            via(125, 79, "VDD")
            trace(125, 126.5, 79, "B.Cu", "VDD")
    elif kind == "barrel":
        pad("PA", 110, 76, "SIG")
        pad("PB", 140, 76, "SIG", True)
        trace(110, 125, 76, "F.Cu", "SIG")
        trace(125, 140, 76, "B.Cu", "SIG")
        via(125, 76, "SIG")
        y = 79 if "far" in flags else 77
        via(125, y, "GND")
        if "double" in flags:
            via(125, 75, "GND")
        pad("PG", 126.5, y, "GND", True)
        trace(125, 126.5, y, "B.Cu", "GND")
        for i in range(1, n - 1):
            zone(f"In{i}.Cu", "GND")
    else:
        is_inner = kind == "buried"
        signal = ("In1.Cu" if n == 4 else "In2.Cu") if is_inner else ("F.Cu" if n == 4 else "B.Cu")
        refs = (
            (["F.Cu", "In2.Cu"] if n == 4 else ["In1.Cu", "In3.Cu"])
            if is_inner
            else (["In1.Cu", "In2.Cu"] if n == 4 else ["In1.Cu", "In4.Cu"])
        )
        for i, net in enumerate(nets[:2]):
            y = 76 + i * (1.4 if "wide" in flags else 1.0)
            if is_inner:
                for j, x in enumerate((97, 153)):
                    px = x + (-1.5 if not j else 1.5)
                    pad(f"P{i}{j}", px, y, net, True)
                    trace(px, x, y, "B.Cu", net)
                    via(x, y, net)
                trace(97, 153, y, signal, net, 0.24)
            else:
                pad(f"P{i}A", 100, y, net, signal == "B.Cu")
                pad(f"P{i}B", 150, y, net, signal == "B.Cu")
                trace(100, 150, y, signal, net)
        for j, ref in enumerate(refs):
            net = "VDD" if "mixed" in flags and j else "GND"
            zone(ref, net, gap="gap" in flags and j == 0)
        for j, net in enumerate(nets[2:]):
            y = 81 - 1.5 * j
            pad(f"PG{j}", 98, y, net, True)
            trace(96, 98, y, "B.Cu", net)
            via(96, y, net)
        if "mixed" not in flags:
            via(154, 81, "GND")
    return header(case, n, nets, planes) + "\n  ".join(parts) + "\n)\n"


def generate(folder, cli, cases=CASES):
    folder.mkdir(parents=True, exist_ok=False)
    lib = folder / "SIPorts.pretty"
    lib.mkdir()
    (lib / "End_0.4.kicad_mod").write_text(contact() + "\n", encoding="utf8", newline="\n")
    (folder / "fp-lib-table").write_bytes((EX / "si/boards/fp-lib-table").read_bytes())
    with tempfile.TemporaryDirectory() as scratch:
        report = Path(scratch) / "check.json"
        cmd = [str(cli), "pcb", "drc", "--severity-all", "--format", "json", "-o", str(report)]
        for case in cases:
            board = folder / (case + ".kicad_pcb")
            board.write_text(drawing(case), encoding="utf8", newline="\n")
            subprocess.run([*cmd, "--refill-zones", "--save-board", str(board)], check=True)
            root = sexpdata.loads(board.read_text(encoding="utf8"), nil=None, true=None)
            fills = {}
            for zone in (a for a in root if isinstance(a, list) and str(a[0]) == "zone"):
                (fill,) = (f for f in zone if isinstance(f, list) and str(f[0]) == "filled_polygon")
                (name,) = (f[1] for f in fill if isinstance(f, list) and str(f[0]) == "layer")
                fills[name] = sexpdata.dumps(fill).replace(" (xy ", "\n      (xy ")
            board.write_text(drawing(case, fills), encoding="utf8", newline="\n")
            subprocess.run([*cmd, str(board)], check=True)
            checks = json.loads(report.read_bytes())
            if checks["violations"] or checks["unconnected_items"]:
                raise ValueError((case, checks["violations"][:3], checks["unconnected_items"][:3]))
            print(case, checks["kicad_version"], "clean", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--kicad-cli", type=Path, required=True)
    p.add_argument("--case", choices=CASES, action="append")
    args = p.parse_args()
    generate(args.out.resolve(), args.kicad_cli.resolve(strict=True), args.case or CASES)
