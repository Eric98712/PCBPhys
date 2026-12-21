"""Evidence-based net triage. Never assign stimulus, connectivity or a physical verdict."""

from __future__ import annotations

import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field

from shapely import LineString, STRtree

from .. import kicad as k
from ..jlceda.reader import COPPER, keyed, mm
from . import components

# Match tokens, not embedded strings such as BACKGROUND or CLOCKWISE.
_ROLES = {
    "return": r"(?:[ADPS]?GND\d*|GND[A-D]|VSS\d*|GROUND|地)",
    "supply": (
        r"(?:[AD]?V(?:DDA?|CCA?|BAT|BUS|IN|OUT|CORE)(?:\d+(?:V\d+)?)?"
        r"|PWR|[+-]?\d+(?:\.\d+)?V\d*|电源)"
    ),
    "sense": r"(?:V?SENSE\d*|I?SEN\d*|FB\d*|VSNS|CSNS|ISENSE|VREF|ADC\d*|AIN\d*|KELVIN|采样|反馈)",
    "switch_node": r"(?:SW\d*|LX\d*|PHASE\d*|BOOT\d*|GATE\d*)",
    "clock": r"(?:[A-Z0-9]*CLK\d*|CLOCK|M?SCK\d*|XTAL\d*|时钟)",
    "digital": (
        r"(?:USB\d*|PCIE\d*|DDR\d*|MIPI|DQS?\d*|SDIO\d*|HDMI|ETH\d*|RX\d*|TX\d*|MISO|MOSI|DATA\d*)"
    ),
}
_NAME = {role: re.compile(pattern) for role, pattern in _ROLES.items()}
_PAIR = re.compile(r".*(?:[._/-]|TX|RX|CLK)([PN])|.+([+-])|.*D([PMN])")
_MAX_NEIGHBORS = 100_000


@dataclass
class Net:
    counts: Counter = field(default_factory=Counter)
    layers: set = field(default_factory=set)
    trace_layers: set = field(default_factory=set)
    fill_layers: set = field(default_factory=set)
    declared_positive: bool | None = None
    ids: list = field(default_factory=list)
    length: float = 0.0
    widths: set = field(default_factory=set)
    neighbors: dict = field(default_factory=dict)
    pairs: dict = field(default_factory=dict)


def _jlc(board, nets, add, ignored):
    declarations = defaultdict(list)
    for key, row in board.rows("NET"):
        name = keyed("NET", key)
        if not isinstance(name, str) or not name:
            continue
        nets[name]
        group = row.get("differentialName")
        if isinstance(group, str) and group:
            declarations[group].append((name, row.get("isPositiveNet")))
    for members in declarations.values():
        if len(members) == 2 and {p for _, p in members if type(p) in (bool, int)} == {0, 1}:
            a, b = members[0][0], members[1][0]
            nets[a].pairs[b] = nets[b].pairs[a] = "declared_pair"
            for name, positive in members:
                nets[name].declared_positive = bool(positive)
    try:
        placement = board.placement
        pads = placement.pads.items()
    except ValueError:
        # Discovery is a partial inventory, even when precise extraction has to abstain.
        placement = None
        pads = board.rows("PAD")
        ignored["unresolved_placement"] += 1
    for kind in ("LINE", "PAD", "FILL", "VIA", "ARC", "POUR"):
        for uid, row in pads if kind == "PAD" else board.rows(kind):
            lid = row.get("layerId")
            if kind == "VIA":
                add(row.get("netName"), uid, kind, [], row)
            elif type(lid) is int and lid in COPPER | {12}:
                add(row.get("netName"), uid, kind, [lid], row)
    return placement


def _kicad(root, nets, add, ignored):
    table = k._Nets(root)
    for name in table.names:
        nets[name]
    layers = k._layer_names(root)
    for key, kind in (
        ("segment", "LINE"),
        ("via", "VIA"),
        ("zone", "FILL"),
        ("arc", "ARC"),
        ("pad", "PAD"),
    ):
        items = (
            k._children(root, key)
            if key != "pad"
            else [pad for fp in k._children(root, "footprint") for pad in k._children(fp, "pad")]
        )
        for row in items:
            if not k._children(row, "net") or k._field(row, "net")[0] in ("", 0):
                ignored["unassigned"] += 1
                continue
            if key == "zone" and not k._children(row, "filled_polygon"):
                kind_for_row = "POUR"
            else:
                kind_for_row = kind
            uid = next((str(k._one(row, t)) for t in ("uuid", "tstamp") if k._children(row, t)), None)
            add(table.resolve(row), uid, kind_for_row, k._copper_layers(row, layers), row)
    return table


def _pair_names(nets):
    for name in nets:
        match = _PAIR.fullmatch(name.upper())
        if match is None:
            continue
        suffix, sign, usb = match.groups()
        complement = {"P": "N", "N": "P", "+": "-", "-": "+", "M": "P"}[suffix or sign or usb]
        if usb == "P":
            complement = "M"
        other = name[:-1] + (complement.lower() if name[-1].islower() else complement)
        if other in nets:
            nets[name].pairs.setdefault(other, "paired_name")
            nets[other].pairs.setdefault(name, "paired_name")


def _parallel(a, b):
    """Extent of b on a's directed axis and its signed normal distance, in mm."""
    (x, y), (u, t) = a.coords
    dx, dy = (u - x) / a.length, (t - y) / a.length
    along, offsets = zip(
        *[((xx - x) * dx + (yy - y) * dy, (yy - y) * dx - (xx - x) * dy) for xx, yy in b.coords],
        strict=True,
    )
    if abs(offsets[0] - offsets[1]) <= 1e-7:
        return min(along), max(along), offsets[0]


def parallel_spans(layout, run, excluded_nets, max_gap, mates=None):
    """Query the saved layer's STRtree. Retain every overlap, including reversed records."""
    axis = LineString([run["start_mm"], run["end_mm"]])
    radius = run["width_mm"] / 2
    found, seen = [], set()

    def candidates():
        for f in layout.nearby(run["layer"], axis, radius + max_gap):
            if f.kind != "LINE" or not f.net or f.net in excluded_nets:
                continue
            if mates is None:
                yield f, None, f.support
                continue
            # A single CAD line may have been split into several runs at a tap.
            for other in mates.get(f.uid, ()):
                if other["id"] not in seen:
                    seen.add(other["id"])
                    yield f, other, LineString([other["start_mm"], other["end_mm"]])

    for f, other, line in candidates():
        projection = _parallel(axis, line)
        if projection is None:
            continue
        lo, hi, shift = projection
        gap = abs(shift) - radius - f.radius
        lo, hi = max(lo, 0.0), min(hi, axis.length)
        if hi - lo <= 1e-7 or gap > max_gap + 1e-9:
            continue
        found.append(
            {
                "net": f.net,
                "width_mm": 2 * f.radius,
                "gap_mm": round(gap, 10),
                "lo": lo,
                "hi": hi,
                "shift": shift,
                "line_ids": other["line_ids"] if other else [f.uid],
                "run": other["id"] if other else None,
            }
        )

    # A KiCad record boundary alone should not introduce another pair of ports.
    def key(p):
        return p["net"], p["width_mm"], round(p["shift"], 9)

    merged = []
    for p in sorted(found, key=lambda v: (key(v), v["lo"], v["line_ids"])):
        if not mates and merged and key(p) == key(merged[-1]) and abs(merged[-1]["hi"] - p["lo"]) < 1e-7:
            merged[-1]["hi"] = p["hi"]
            merged[-1]["line_ids"].extend(p["line_ids"])
        else:
            merged.append(p)
    return merged


def _neighbors(nets, lines):
    """Find parallel pairs with >=10 widths overlap and <=3 widths edge clearance."""
    shapes = [s[0] for s in lines]
    tree = STRtree(shapes)
    sampled = 0
    for i, (a, name, layer, w, uid) in enumerate(lines):
        # Compare with the smaller width as the reference. Then both widths are <= w
        # on the iteration with the larger line, and centre distance is <= 4*w.
        for j in tree.query(a, predicate="dwithin", distance=4 * w):
            b, other, lid, v, bid = lines[j]
            if name == other or lid != layer or w < v or (w == v and i <= j):
                continue
            sampled += 1
            if sampled > _MAX_NEIGHBORS:
                return True
            projection = _parallel(a, b)
            if projection is None:
                continue
            lo, hi, shift = projection
            overlap = min(a.length, hi) - max(0, lo)
            gap = abs(shift) - (w + v) / 2
            if overlap < 10 * w - 1e-9 or not 0 <= gap <= 3 * v + 1e-9:
                continue
            for first, second in ((name, other), (other, name)):
                if overlap > nets[first].neighbors.get(second, {}).get("overlap_mm", 0):
                    nets[first].neighbors[second] = {
                        "overlap_mm": round(overlap, 9),
                        "gap_mm": round(gap, 9),
                        "layer": layer,
                        "object_ids": [uid, bid],
                    }
    return False


def discover(board, *, kicad=False):
    nets, ignored = defaultdict(Net), Counter()
    lines = []

    def add(name, uid, kind, layers, row):
        if not isinstance(name, str) or not name.strip():
            ignored["unassigned"] += 1
            return
        item = nets[name]
        item.layers.update(layers)
        if kind == "ARC":
            item.trace_layers.update(layers)
        elif kind == "FILL":
            item.fill_layers.update(layers)
        item.counts[kind] += 1
        if uid and len(item.ids) < 12:
            item.ids.append(uid)
        if kind != "LINE":
            return
        try:
            if kicad:
                start, end = k._xy(row, "start"), k._xy(row, "end")
                width = k._number(k._one(row, "width"))
            else:
                start = (mm(row.get("startX")), mm(row.get("startY")))
                end = (mm(row.get("endX")), mm(row.get("endY")))
                width = mm(row.get("width"))
            if width <= 0 or math.dist(start, end) <= 1e-9 or len(layers) != 1:
                raise ValueError("Degenerate trace")
        except ValueError:
            ignored["invalid_line"] += 1
            return
        item.length += math.dist(start, end)
        item.trace_layers.update(layers)
        item.widths.add(width)
        lines.append((LineString((start, end)), name, layers[0], width, uid))

    table = _kicad(board, nets, add, ignored) if kicad else None
    placement = None if kicad else _jlc(board, nets, add, ignored)
    _pair_names(nets)
    truncated = _neighbors(nets, lines)
    candidates = []
    unclassified = []
    for name, net in sorted(nets.items()):
        tokens = re.split(r"[/_\s:()]+|(?<=\w)-(?=\w)", name.upper())
        roles = [r for r, pattern in _NAME.items() if any(pattern.fullmatch(t) for t in tokens)]
        evidence = []
        if roles:
            evidence.append("name_token")
        if net.pairs:
            roles.append("differential_candidate")
            evidence.extend(sorted(set(net.pairs.values())))
        if net.neighbors:
            roles.append("coupling_candidate")
            evidence.append("parallel_proximity")
        if len(net.widths) > 1:
            evidence.append("multiple_widths")
        if net.counts["VIA"]:
            evidence.append("layer_transition_candidate")
        if net.counts["FILL"]:
            evidence.append("saved_fill")
        if not evidence:
            unclassified.append(name)
            continue
        # Relative attention only. No probability or simulated severity is inferred.
        points = sum(
            {
                "declared_pair": 4,
                "paired_name": 2,
                "parallel_proximity": 3,
                "name_token": 3,
                "multiple_widths": 2,
                "layer_transition_candidate": 1,
                "saved_fill": 1,
            }[s]
            for s in evidence
        )
        candidates.append(
            {
                "net": name,
                "roles": roles or ["review_geometry"],
                "evidence": evidence,
                "priority_points": points,
                "layers": sorted(net.layers),
                "trace_layers": sorted(net.trace_layers),
                "fill_layers": sorted(net.fill_layers),
                "declared_positive": net.declared_positive,
                "object_ids_sample": net.ids,
                "object_counts": dict(net.counts),
                "straight_length_mm": round(net.length, 9),
                "widths_mm": sorted(net.widths),
                "pair_candidates": net.pairs,
                "parallel_neighbors": net.neighbors,
            }
        )
    candidates.sort(key=lambda c: (-c["priority_points"], -c["straight_length_mm"], c["net"]))
    return candidates, {
        **components.inventory(board, candidates, table=table, placement=placement),
        "mode": "heuristic_review_only",
        "nets_seen": len(nets),
        "unclassified": unclassified,
        "skipped_records": dict(ignored),
        "parallel_search_truncated": truncated,
        "parallel_rule": "Same layer. Parallel overlap >= 10*max(width), edge gap <= 3*min(width).",
        "scope": "Saved net records and straight copper. No inferred currents, edge rates or connectivity.",
    }
