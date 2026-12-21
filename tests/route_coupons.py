"""Small saved KiCad boards for route tests, written only under pytest's tmp_path."""

from itertools import pairwise


def coupon(tmp_path, layers, tracks, *, vias=(), slot=False):
    names = ["GND", *dict.fromkeys(net for net, _, _ in tracks)]
    copper = ["F.Cu", *(f"In{i}.Cu" for i in range(1, layers - 1)), "B.Cu"]
    table, stack = [], []
    for i, layer in enumerate(copper):
        table.append(f'({31 if i == layers - 1 else i} "{layer}" signal)')
        if i:
            h = (1.14 if layers == 4 else 0.75) if i == layers // 2 else 0.16
            stack.append(f'(layer "dielectric {i}" (type "prepreg") (thickness {h}) (epsilon_r 4.1))')
        stack.append(f'(layer "{layer}" (type "copper") (thickness 0.035))')
    rows = [
        "(kicad_pcb (version 20240108) (general (thickness 1.6))",
        f'(layers {" ".join(table)} (44 "Edge.Cuts" user))',
        f"(setup (stackup {' '.join(stack)}))",
        '(gr_rect (start 0 0) (end 70 40) (layer "Edge.Cuts"))',
        '(net 0 "")',
        *(f'(net {i} "{net}")' for i, net in enumerate(names, 1)),
    ]
    for net, layer, points in tracks:
        for (x, y), (u, v) in pairwise(points):
            rows.append(
                f"(segment (start {x} {y}) (end {u} {v}) (width 0.24) "
                f'(layer "{layer}") (net {names.index(net) + 1}))'
            )
    for net, x, y in vias:
        rows.append(
            f'(via (at {x} {y}) (size 0.5) (drill 0.25) (layers "F.Cu" "B.Cu") '
            f"(net {names.index(net) + 1}))"
        )

    def rect(x, y, u, v):
        return f"(pts (xy {x} {y}) (xy {u} {y}) (xy {u} {v}) (xy {x} {v}))"

    for layer in copper:
        if any(lid == layer for _, lid, _ in tracks):
            continue
        # Common antipad around both signal vias. Optional full-depth slot on In1.
        fills = [rect(1, 1, 69, 39)]
        if any(net != "GND" for net, _, _ in vias):
            fills = [
                rect(1, 1, 39.6, 39),
                rect(39.6, 1, 40.4, 15.6),
                rect(39.6, 17.2, 40.4, 39),
                rect(40.4, 1, 69, 39),
            ]
        if slot and layer == "In1.Cu":
            fills[:1] = [rect(1, 1, 10, 39), rect(12, 1, 39.6 if len(fills) > 1 else 69, 39)]
        rows.append(f'(zone (net 1) (net_name "GND") (layer "{layer}") (polygon {rect(1, 1, 69, 39)})')
        rows.extend(f'(filled_polygon (layer "{layer}") {p})' for p in fills)
        rows.append(")")
    path = tmp_path / f"review-{layers}.kicad_pcb"
    path.write_text("\n".join(rows + [")"]), encoding="utf8")
    return {
        "format": "pcbphys.board/1",
        "name": "Local route screens",
        "project": str(path),
        "source": "Synthetic saved KiCad stackup and fills",
        "analyses": {
            "path": {
                "kind": "route",
                "reference_net": "GND",
                "clearance_mm": 0.9,
                "reference_ohm": 50,
                "loss": {"model": "lossless"},
                "sweep": {"stop_hz": 900e6, "points": 51},
            }
        },
    }
