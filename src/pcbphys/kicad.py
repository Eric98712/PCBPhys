"""Read supported conductors on an ordered KiCad copper stack without modifying it."""

from __future__ import annotations

from math import isfinite
from pathlib import Path

import sexpdata
from shapely import Polygon, box, prepare
from shapely.errors import GEOSException

from . import _kicad_shapes as shapes

_LAYERS = ["F.Cu", "B.Cu"]


def _children(node: list, key: str) -> list[list]:
    return [x for x in node[1:] if isinstance(x, list) and x and str(x[0]) == key]


def _field(node: list, key: str, *, optional=False) -> list:
    fields = _children(node, key)
    if not fields and optional:
        return []
    if len(fields) != 1 or len(fields[0]) < 2:
        raise ValueError(f"Expected one nonempty ({key} ...) in KiCad {node[0]}")
    return fields[0][1:]


def _one(node: list, key: str):
    values = _field(node, key)
    if len(values) != 1:
        raise ValueError(f"Expected a single KiCad {key} in {node[0]}")
    return values[0]


def _number(value) -> float:
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError(f"Expected a finite KiCad number, got {value!r}")
    return float(value)


def _xy(node: list, key: str) -> tuple[float, float]:
    x, y = _field(node, key)
    return _number(x), _number(y)


def _at(node: list) -> tuple[float, float, float]:
    if str(node[0]) == "footprint" and _children(node, "transform"):
        fields = _field(node, "transform")
        if _children(node, "at") or any(
            not isinstance(f, list) or not f or str(f[0]) not in {"translate", "rotate", "scale"}
            for f in fields
        ):
            raise ValueError("Conflicting or unknown footprint transform")
        transform = ["transform", *fields]
        if _children(transform, "scale") and _xy(transform, "scale") != (1, 1):
            raise ValueError("Unsupported non-unit footprint scale")
        angle = _number(_one(transform, "rotate")) if _children(transform, "rotate") else 0.0
        return (*_xy(transform, "translate"), angle)
    values = _field(node, "at")
    if len(values) == 2:
        values.append(0)
    x, y, angle = values
    return _number(x), _number(y), _number(angle)


def _points(node: list) -> list[tuple[float, float]]:
    points = _field(node, "pts")
    if len(points) < 3 or any(
        not isinstance(p, list) or len(p) != 3 or str(p[0]) != "xy" for p in points
    ):
        raise ValueError("Expected KiCad polygon with at least three xy points, no arcs")
    return [(_number(x), _number(y)) for _, x, y in points]


def _layers(node: list, copper=None) -> list[str]:
    names = []
    if _children(node, "layer"):
        names.append(str(_one(node, "layer")))
    if _children(node, "layers"):
        if names:
            raise ValueError(f"Conflicting layer and layers fields in KiCad {node[0]}")
        for item in _field(node, "layers"):
            name = str(item)
            if name == "*.Cu":
                names.extend(copper if copper is not None else _LAYERS)
            else:
                names.extend(_LAYERS if name == "F&B.Cu" else [name])
    return names


def _copper_layers(node: list, copper=None) -> list[str]:
    allowed = _LAYERS if copper is None else copper
    layers = [layer for layer in _layers(node, allowed) if layer.endswith(".Cu")]
    if not layers or len(set(layers)) != len(layers) or not set(layers) <= set(allowed):
        raise ValueError(f"Invalid copper layers {layers} on KiCad {node[0]}")
    return layers


def _layer_names(board: list) -> list[str]:
    actual = []
    ids = set()
    for row in _field(board, "layers"):
        if not isinstance(row, list) or len(row) < 3 or type(row[0]) is not int or row[0] in ids:
            raise ValueError("Malformed KiCad layers table")
        ids.add(row[0])
        if str(row[1]).endswith(".Cu") or str(row[2]) in {"signal", "power", "mixed", "jumper"}:
            actual.append(str(row[1]))
    count = len(actual)
    expected = ["F.Cu", *(f"In{i}.Cu" for i in range(1, count - 1)), "B.Cu"]
    if not 2 <= count <= 32 or count % 2 or actual != expected:
        raise ValueError(f"Expected 2–32 ordered KiCad copper layers, got {actual}")
    return actual


def _check_layers(board: list, layers: list[str]):
    actual = _layer_names(board)
    if layers != actual:
        raise ValueError(f"KiCad copper order mismatch: expected {layers}, got {actual}")
    for setup in _children(board, "setup"):
        for stackup in _children(setup, "stackup"):
            copper = [
                str(row[1])
                for row in _children(stackup, "layer")
                if str(row[1]).endswith(".Cu") or str(_one(row, "type")) == "copper"
            ]
            if copper != actual:
                raise ValueError("KiCad stackup and layers table disagree on copper layers")


def _net_atom(value):
    # KiCad 5 writes simple names unquoted. Never stringify lists, IDs or booleans.
    return value.value() if isinstance(value, sexpdata.Symbol) else value


class _Nets:
    def __init__(self, board: list):
        self.ids: dict[int, str] = {}
        self.names: set[str] = set()
        for entry in _children(board, "net"):
            if len(entry) == 3:
                _, code, raw = entry
                name = _net_atom(raw)
                if type(code) is not int or code < 0 or code in self.ids or (code == 0) != (name == ""):
                    raise ValueError(f"Invalid or duplicate KiCad net ID {code!r}")
                self.ids[code] = name
            elif len(entry) == 2:
                name = _net_atom(entry[1])
            else:
                raise ValueError("Malformed KiCad net declaration")
            if type(name) is not str or (name and not name.strip()) or name in self.names:
                raise ValueError(f"Invalid or duplicate KiCad net name {name!r}")
            self.names.add(name)
        self.names.discard("")

    def resolve(self, node: list) -> str:
        value, *extra = _field(node, "net")
        value = _net_atom(value)
        if type(value) is int:
            name = self.ids.get(value)
        elif type(value) is str and not extra:
            name = value
        else:
            raise ValueError(f"Invalid KiCad net on {node[0]}")
        if not name or not name.strip() or (self.names and name not in self.names):
            raise ValueError(f"Unassigned or unknown KiCad net {value!r} on {node[0]}")
        for inline in (extra, _field(node, "net_name", optional=True)):
            if inline and [_net_atom(v) for v in inline] != [name]:
                raise ValueError(f"KiCad net name mismatch on {node[0]} for {name!r}")
        return name


def _reject_nonstandard_land(item: list):
    if str(item[0]) == "pad" and any(str(x) != "locked" for x in item[4:] if not isinstance(x, list)):
        raise ValueError("Unsupported KiCad pad flag")
    for key in (
        "padstack",
        "primitives",
        "chamfer",
        "rect_delta",
        "offset",
        "backdrill",
        "secondary_drill",
        "tertiary_drill",
        "front_post_machining",
        "back_post_machining",
        "front_drill",
        "back_drill",
    ):
        if _children(item, key):
            raise ValueError(f"Unsupported KiCad {key} on {item[0]}")
    if _children(item, "remove_unused_layers") and str(_one(item, "remove_unused_layers")) != "no":
        raise ValueError("KiCad remove_unused_layers may change physical copper")


def _reference(fp: list) -> str:
    refs = {str(prop[2]) for prop in _children(fp, "property") if str(prop[1]) == "Reference"}
    refs.update(str(text[2]) for text in _children(fp, "fp_text") if str(text[1]) == "reference")
    if len(refs) != 1 or not next(iter(refs)).strip():
        raise ValueError("KiCad footprint must have one unambiguous reference")
    return refs.pop()


class _Board:
    def __init__(self, board: list, plating_um: float, *, layers=None):
        self.layers = list(_LAYERS if layers is None else layers)
        self.nets = _Nets(board)
        self.plating_um = plating_um
        self.copper: list[dict] = []
        self.pads: dict[str, dict] = {}
        self.vias: list[dict] = []
        self.land_radius: dict[str, float] = {}
        self.warnings: list[str] = []
        self.edges: list = []
        self.references: set[str] = set()

    def through(self, item: list, ident: str, center, diameter: float):
        _reject_nonstandard_land(item)
        if _children(item, "type") and str(_one(item, "type")) != "through":
            raise ValueError("Only through KiCad vias are supported")
        layers = _copper_layers(item, self.layers)
        if str(item[0]) == "via":
            if set(layers) != set(_LAYERS):
                raise ValueError(f"KiCad through hole {ident} must span both outer layers")
        elif set(layers) != set(self.layers):
            raise ValueError(f"KiCad through pad {ident} must have lands on every copper layer")
        net = self.nets.resolve(item)
        drill = _number(_one(item, "drill"))
        if drill <= 0 or diameter <= drill + 2 * self.plating_um / 1000:
            raise ValueError(f"Invalid drill, plating or annular ring for KiCad {ident}")
        land = shapes.pad_shape("circle", (diameter, diameter), center, 0)
        self.land_radius[ident] = diameter / 2
        self.copper.extend(shapes.copper(layer, net, land) for layer in self.layers)
        self.vias.append(
            {
                "id": ident,
                "net": net,
                "at_mm": list(center),
                "drill_mm": drill,
                "plating_um": self.plating_um,
                "layers": _LAYERS.copy(),
            }
        )

    def footprint(self, fp: list):
        if _children(fp, "net_tie_pad_groups"):
            raise ValueError("KiCad net ties are unsupported")
        for child in fp[1:]:
            if isinstance(child, list) and child and str(child[0]) != "pad":
                self.graphic(child, in_footprint=True)
        if not _children(fp, "pad"):
            return
        ref = _reference(fp)
        if ref in self.references:
            raise ValueError(f"Duplicate KiCad footprint reference {ref!r}")
        self.references.add(ref)
        origin = _at(fp)
        numbers = set()
        for pad in _children(fp, "pad"):
            number, kind, shape = map(str, pad[1:4])
            label = f"{ref}.{number}"
            if not number.strip() or number in numbers or label in self.pads:
                raise ValueError(f"Duplicate or empty KiCad pad identifier {label!r}")
            numbers.add(number)
            at = _at(pad)
            center = shapes.pad_position(origin, at)
            size = _xy(pad, "size")
            if kind == "thru_hole" and shape == "circle" and size[0] == size[1]:
                self.through(pad, f"PTH:{label}", center, size[0])
                continue
            if kind != "smd" or _children(pad, "drill"):
                raise ValueError(f"Unsupported KiCad {kind} {shape} pad {label}")
            _reject_nonstandard_land(pad)
            (layer,) = _copper_layers(pad)
            if not {f"{layer[0]}.Mask", "*.Mask", "F&B.Mask"}.intersection(_layers(pad)):
                self.warnings.append(f"{label}: no matching mask layer. Verify physical contact access.")
            ratio = _number(_one(pad, "roundrect_rratio")) if shape == "roundrect" else None
            land = shapes.pad_shape(shape, size, center, at[2], ratio)
            entry = shapes.copper(layer, self.nets.resolve(pad), land)
            self.copper.append(entry)
            self.pads[label] = entry

    def zone(self, zone: list):
        if _children(zone, "keepout"):
            if _children(zone, "filled_polygon"):
                raise ValueError("Conflicting KiCad zone keepout and filled copper")
            return
        if not _layers(zone):
            raise ValueError("KiCad zone without a layer")
        if not any(x.endswith(".Cu") for x in _layers(zone)):
            return
        layers = set(_copper_layers(zone, self.layers))
        net = self.nets.resolve(zone)
        if (
            _children(zone, "filled_areas_thickness")
            and str(_one(zone, "filled_areas_thickness")) != "no"
        ):
            raise ValueError("KiCad legacy zone fill with boundary thickness is unsupported")
        fill = _field(zone, "fill", optional=True)
        if fill and str(fill[0]) != "yes":
            raise ValueError("KiCad copper zone is not filled")
        seen = set()
        for saved in _children(zone, "filled_polygon"):
            (layer,) = _copper_layers(saved, self.layers)
            if layer not in layers:
                raise ValueError("KiCad filled_polygon layer conflicts with zone")
            seen.add(layer)
            self.copper.append(shapes.copper(layer, net, shapes.filled_polygon(_points(saved))))
        if seen != layers:
            raise ValueError("Missing KiCad filled_polygon. Refill all zones (B) and save the board")
        message = "KiCad uses saved filled_polygon data. Refill zones (B) and save before import."
        if message not in self.warnings:
            self.warnings.append(message)

    def graphic(self, node: list, *, in_footprint=False):
        tag = str(node[0])
        names = _layers(node)
        if any(x.endswith(".Cu") for x in names):
            raise ValueError(f"Unsupported KiCad copper graphic or object {tag}")
        if "Edge.Cuts" not in names:
            return
        if in_footprint:
            raise ValueError(f"Unsupported footprint Edge.Cuts object {tag}")
        if tag == "gr_line":
            self.edges.append([_xy(node, "start"), _xy(node, "end")])
        elif tag == "gr_rect" and not _children(node, "radius"):
            self.edges.append(list(box(*_xy(node, "start"), *_xy(node, "end")).exterior.coords))
        elif tag == "gr_poly":
            points = _points(node)
            self.edges.append(points if points[0] == points[-1] else points + points[:1])
        else:
            raise ValueError(f"Unsupported KiCad Edge.Cuts object {tag}")

    def convert(self, board: list) -> dict:
        via_count = 0
        for item in board[1:]:
            if not isinstance(item, list) or not item:
                raise ValueError("Malformed KiCad board item")
            tag = str(item[0])
            if tag == "footprint":
                self.footprint(item)
            elif tag == "segment":
                (layer,) = _copper_layers(item, self.layers)
                line = shapes.track(_xy(item, "start"), _xy(item, "end"), _number(_one(item, "width")))
                self.copper.append(shapes.copper(layer, self.nets.resolve(item), line))
            elif tag == "via":
                if any(str(x) not in {"through", "locked"} for x in item[1:] if not isinstance(x, list)):
                    raise ValueError("Only through KiCad vias are supported")
                via_count += 1
                self.through(item, f"V{via_count}", _xy(item, "at"), _number(_one(item, "size")))
            elif tag == "zone":
                self.zone(item)
            elif tag in {"arc", "module", "track"}:
                raise ValueError(f"Unsupported KiCad {tag}")
            else:
                self.graphic(item)
        if not self.copper:
            raise ValueError("No supported copper found in KiCad board")
        if self.edges:
            outline = shapes.board_outline(self.edges)
            prepare(outline)
            for item in self.copper:
                if not outline.covers(Polygon(item["outline_mm"], item["holes_mm"])):
                    raise ValueError(f"KiCad copper on {item['net']!r} extends beyond Edge.Cuts")
        else:
            self.warnings.append("No KiCad Edge.Cuts. Copper extent could not be checked.")
        return {"copper": self.copper, "vias": self.vias, "pads": self.pads, "warnings": self.warnings}


def read_kicad(path: Path, *, layers: list[str] | None = None, plating_um: float) -> dict:
    """Return copper, surface pad locations and plated holes. See docs/kicad.md."""
    text = Path(path).read_text(encoding="utf-8-sig")
    try:
        from .core import current

        core = current()
        if core is None:
            (board,) = sexpdata.parse(text, nil=None, true=None)
        else:
            (board,) = core.geometry.parse(text.encode("utf-8"))
    except (
        sexpdata.ExpectClosingBracket,
        sexpdata.ExpectNothing,
        sexpdata.ExpectSExp,
        AttributeError,
        IndexError,
        RecursionError,
        ValueError,
    ) as exc:
        raise ValueError(f"Invalid KiCad S-expression in {path}") from exc
    if not isinstance(board, list) or not board or str(board[0]) != "kicad_pcb":
        raise ValueError("Expected a KiCad (kicad_pcb ...) board")
    try:
        derive = layers is None
        if derive:
            layers = _layer_names(board)
        _check_layers(board, layers)
        thickness = _number(plating_um)
        if thickness <= 0:
            raise ValueError("plating_um must be positive")
        result = _Board(board, thickness, layers=layers).convert(board)
        if derive:
            from .stackup import parse_stackup

            result["stackup"] = parse_stackup(board)
            result["warnings"].extend(result["stackup"]["warnings"])
        return result
    except (IndexError, TypeError, OverflowError, GEOSException) as exc:
        raise ValueError(f"Malformed KiCad geometry in {path}: {exc}") from exc
