"""Resolve embedded EasyEDA Pro footprints on the same immutable PCB snapshot."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass

from ..contract import decode
from .geometry import Exclusion
from .reader import DRAWING_LAYERS, Board, layer_no, mm, number


@dataclass(frozen=True)
class Placement:
    pads: dict[str, dict]
    origins: dict[str, dict]
    ambiguous: dict[str, list[str]]

    def resolve(self, key):
        if key in self.ambiguous:
            raise Exclusion(
                "ambiguous_pad",
                f"{key} has multiple physical pads. Choose one of {', '.join(self.ambiguous[key])}",
                uid=key,
            )
        pad = self.pads.get(key)
        if pad is None or not isinstance(pad.get("netName"), str) or not pad["netName"].strip():
            raise Exclusion(
                "missing_pad", f"Expected a connected board PAD or Designator.Pin: {key}", uid=key
            )
        return pad

    def inventory(self):
        """Inspect placement without claiming the shape can be meshed."""
        return {
            "pads": {
                uid: {
                    "at_mm": [mm(p.get("centerX")), mm(p.get("centerY"))],
                    "layer": layer_no(p.get("layerId")),
                    "net": p.get("netName"),
                    "has_hole": p.get("hole") is not None,
                    **self.origins.get(uid, {}),
                }
                for uid, p in self.pads.items()
            },
            "ambiguous_pad_ids": self.ambiguous,
        }


def _attrs(board):
    attrs = defaultdict(dict)
    for uid, attr in board.rows("ATTR"):
        cid, name = attr.get("parentId"), attr.get("key")
        if layer_no(attr.get("layerId")) not in DRAWING_LAYERS or attr.get("partitionId"):
            raise Exclusion("unsupported_object", "Attribute may draw on copper or a cutout", uid=uid)
        if name not in ("Designator", "Footprint"):
            continue
        value = attr.get("value")
        if (
            not isinstance(cid, str)
            or cid not in board.atoms.get("COMPONENT", {})
            or not isinstance(value, str)
            or value.strip() != value
            or not value
            or name in attrs[cid]
        ):
            raise Exclusion("ambiguous_component", "Missing or repeated placement attribute", uid=uid)
        attrs[cid][name] = value
    return attrs


def _assignments(board):
    nets = {}
    for uid, item in board.rows("PAD_NET"):
        try:
            key = decode(uid)
        except ValueError as exc:
            raise Exclusion("invalid_pad_net", "Malformed PAD_NET key", uid=uid) from exc
        if (
            not isinstance(key, list)
            or len(key) != 4
            or key[0] != "PAD_NET"
            or not all(isinstance(s, str) and s for s in key[1:])
            or item.get("partitionId")
            or item.get("attrsMap")
            or not isinstance(item.get("padNet"), str)
        ):
            raise Exclusion(
                "invalid_pad_net", "Expected component, pin number and physical pad ID", uid=uid
            )
        address = tuple(key[1:])
        if address in nets:
            raise Exclusion("invalid_pad_net", "Duplicate physical pad assignment", uid=uid)
        nets[address] = item["padNet"]
    return nets


def _library_pads(library, uid):
    if not library or not library.get("PAD"):
        raise Exclusion("missing_footprint", "Missing embedded FOOTPRINT with physical pads", uid=uid)
    for kind, rows in library.items():
        if kind in ("META", "CANVAS", "LAYER", "ACTIVE_LAYER", "PAD"):
            continue
        for key, item in rows.items():
            if (
                kind not in ("ATTR", "LINE", "ARC", "STRING", "FILL", "POLY", "IMAGE")
                or layer_no(item.get("layerId")) not in DRAWING_LAYERS
                or item.get("partitionId")
                or item.get("polyType") in ("BOARD_OUTLINE", "BOARD_CUTOUT")
            ):
                raise Exclusion(
                    "unsupported_footprint_geometry",
                    f"Embedded {kind} {key} can alter copper, holes or outline",
                    uid=uid,
                )
    return library["PAD"]


def place(board: Board) -> Placement:
    """Expand top-mounted orthogonal placements. The library's (0, 0) is the pick point."""
    attrs, nets = _attrs(board), _assignments(board)
    pads = dict(board.rows("PAD"))
    origins, ambiguous, refs = {}, defaultdict(list), set()
    checked = {}
    for cid, c in board.rows("COMPONENT"):
        fields = attrs.get(cid, {})
        ref, fid = fields.get("Designator"), fields.get("Footprint")
        if not ref or not fid or ref in refs:
            raise Exclusion("ambiguous_component", "Need a unique Designator and Footprint", uid=cid)
        refs.add(ref)
        xy = [number(c.get(k)) for k in ("x", "y")]
        angle = number(c.get("angle"), "component rotation") % 360
        if (
            layer_no(c.get("layerId")) != 1
            or angle % 90
            or c.get("pinSwap")
            or c.get("mirror")
            or c.get("isMirror")
            or c.get("flipped")
            or c.get("mirrorX")
            or c.get("mirrorY")
            or c.get("partitionId")
            or c.get("footprintPrimitives", True) is not True
        ):
            raise Exclusion(
                "unsupported_placement",
                "Require an unmirrored top component, orthogonal rotation and no pin swap",
                at=list(map(mm, xy)),
                layer=c.get("layerId"),
                uid=cid,
            )
        if fid not in checked:
            checked[fid] = _library_pads(board.footprints.get(fid), cid)
        local = checked[fid]
        counts = Counter(str(p.get("num")) for p in local.values())
        cos, sin = ((1, 0), (0, 1), (-1, 0), (0, -1))[int(angle // 90)]
        for pid, p in local.items():
            num = p.get("num")
            if (
                type(num) not in (int, str)
                or not str(num).strip()
                or str(num).strip() != str(num)
                or p.get("netName")
            ):
                raise Exclusion(
                    "invalid_pad_net", "Require numbered local pads without a fixed net", uid=cid
                )
            num = str(num)
            base = f"{ref}.{num}"
            name = f"{base}#{pid}" if counts[num] > 1 else base
            if name in pads or name in ambiguous or (name != base and base in pads):
                raise Exclusion("ambiguous_pad", f"Physical pad name collision: {name}", uid=cid)
            if name != base:
                ambiguous[base].append(name)
            a, b = (number(p.get(k)) for k in ("centerX", "centerY"))
            pads[name] = dict(
                p,
                centerX=xy[0] + cos * a - sin * b,
                centerY=xy[1] + sin * a + cos * b,
                padAngle=(angle + number(p.get("padAngle"), "pad rotation")) % 360,
                netName=nets.pop((cid, num, pid), ""),
            )
            origins[name] = {
                "component_id": cid,
                "footprint_id": fid,
                "pad_object_id": pid,
                "designator": ref,
                "pin": num,
            }
    if nets:
        cid, num, pid = next(iter(nets))
        raise Exclusion("unmatched_pad_net", f"No embedded pad {num} / {pid} in {cid}", uid=cid)
    return Placement(pads, origins, dict(ambiguous))
