"""Normalize saved copper, without carrying geometry or results between board snapshots."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from functools import cached_property
from types import SimpleNamespace

import shapely as sh

from ..jlceda.geometry import Exclusion, stack
from ..jlceda.layout import Layout
from ..si.multilayer import _build_stack


def _easy_stack(board, unit):
    saved = stack(board, unit)
    layers, gaps = [], []
    z = 0.0
    for row in saved.layers:
        if not row["copper"]:
            continue
        thick = row["thickness_mm"]
        if layers:
            pair = saved.gap(layers[-1]["id"], 1)
            if pair is None or pair[0]["id"] != row["id"]:
                raise Exclusion("unsupported_stack", "Expected adjacent copper and one dielectric")
            gap = pair[1]
            gaps.append(
                {
                    "above": layers[-1]["id"],
                    "below": row["id"],
                    "height_mm": gap["thickness_mm"],
                    "plies": [
                        {
                            "height_mm": gap["thickness_mm"],
                            "er": gap["er"],
                            "tan_delta": gap["tan_delta"],
                        }
                    ],
                }
            )
            z += layers[-1]["thickness_um"] / 2000 + gap["thickness_mm"] + thick / 2
        layers.append({"id": row["id"], "z_mm": round(z, 12), "thickness_um": round(thick * 1000, 10)})
    return {"layers": layers, "gaps": gaps, "warnings": []}


@dataclass
class Routing:
    layout: Layout
    stack: dict
    fingerprint: str
    is_kicad: bool
    inset_cache: dict = field(default_factory=dict)
    fill_cache: dict = field(default_factory=dict)

    @cached_property
    def reference_exclusions(self):
        """Regions where a saved reference may not be used for a local model.

        Project the whole keepout or the hull of ALL tie members on all layers.
        Never infer continuity through a jumper, or remove the original copper.
        """
        result = defaultdict(list)
        if not self.is_kicad:
            return result
        keepouts = {}
        for uid, _, polygon, _ in self.layout.keepouts:
            keepouts[uid] = polygon if uid not in keepouts else keepouts[uid].union(polygon)
        ties = {}
        for group in self.layout.ties:
            hull = sh.union_all([self.layout.pads[k].geom for k in group["members"]]).convex_hull
            for uid in group["members"]:
                ties[uid] = hull if uid not in ties else ties[uid].union(hull)
        for net, problems in self.layout.problems.items():
            for reason, uid, layer, xy in problems:
                if reason == "keepout_conflict":
                    shape = keepouts.get(uid)
                elif reason == "unsupported_net_tie":
                    shape = ties.get(uid)
                else:
                    shape = None
                if shape is None or shape.is_empty:
                    result[net] = None
                    break
                result[net].append(
                    (
                        {
                            "kind": "route_reference",
                            "reason": reason,
                            "object_id": uid,
                            "layer": layer,
                            "at_mm": xy,
                            "net": net,
                        },
                        shape,
                    )
                )
        return result

    def local_reference(self, net):
        return self.reference_exclusions.get(net) or ()

    def require_route(self, signals, req):
        if not self.is_kicad:
            return
        self.layout.require(set(signals))
        if req.circuit or req.barrels or not self.local_reference(req.reference_net):
            self.layout.require({req.reference_net})

    @cached_property
    def order(self):
        return [v["id"] for v in self.stack["layers"]]

    @cached_property
    def planes(self):
        grouped = defaultdict(list)
        for level, items in self.layout.layers.items():
            for f in items:
                if f.kind == "FILL":
                    grouped[level, f.net].append(f.geom)
        return {key: sh.union_all(values) for key, values in grouped.items()}

    @cached_property
    def by_net(self):
        items = defaultdict(list)
        for level, fs in self.layout.layers.items():
            for f in fs:
                items[f.net].append((level, f))
        return items

    def adjacent(self, level):
        i = self.order.index(level)
        return [self.order[j] for j in (i - 1, i + 1) if 0 <= j < len(self.order)]

    def section(self, level, req):
        idx = self.order.index(level)
        side = req.side_er_by_layer.get(str(level))
        data = _build_stack(
            SimpleNamespace(kicad=SimpleNamespace(side_er=side), loss=req.loss), self.stack, idx
        )
        return data.model_copy(update={"source": "Saved PCB stack, ordered adjacent dielectric plies"})

    def returns(self, net, regions):
        """Require one actual land inside every *same* connected region, not merely matching labels."""
        if not regions:
            return []
        found = []
        for v in self.layout.holes.values():
            if v.net != net or v.uid in self.layout.pads:
                continue
            p = sh.Point(v.xy)
            radius = v.land_mm / 2
            if any(shape.distance(p) <= radius for _, shape in self.local_reference(net)):
                continue
            if all(g.contains(p) and g.boundary.distance(p) > radius for g in regions) and not any(
                f.net != net for layer in self.order for f in self.layout.nearby(layer, p, radius)
            ):
                found.append(v)
        return found


def snapshot(board, job, sha):
    if job.kicad:
        return board.routing
    else:
        physical = _easy_stack(board, job.thickness_unit)
        layout = board.layout
    return Routing(layout, physical, sha, job.kicad)
