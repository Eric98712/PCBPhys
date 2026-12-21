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
