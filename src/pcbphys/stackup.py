"""Physical KiCad stack in F-to-B order. Dimensions in mm, DC z at copper centrelines."""

from __future__ import annotations

from hashlib import sha256
from math import fsum
from pathlib import Path

import sexpdata

from . import kicad as k
from .contract import digest
from .core import current


class StackError(ValueError):
    def __init__(self, code, detail):
        self.code = code
        super().__init__(detail)


def parse_root(content: bytes) -> list:
    try:
        core = current()
        if core is None:
            (root,) = sexpdata.parse(content.decode("utf-8-sig"), nil=None, true=None)
        else:
            (root,) = core.geometry.parse(content)
    except (
        sexpdata.ExpectClosingBracket,
        sexpdata.ExpectNothing,
        sexpdata.ExpectSExp,
        AttributeError,
        IndexError,
        RecursionError,
        ValueError,
    ) as exc:
        raise ValueError("Invalid KiCad S-expression") from exc
    if not isinstance(root, list) or not root or str(root[0]) != "kicad_pcb":
        raise ValueError("Expected a KiCad (kicad_pcb ...) board")
    return root


def _thickness(row):
    if not k._children(row, "thickness"):
        raise StackError("missing_stackup", f"Missing KiCad thickness on {row[1]}")
    values = k._field(row, "thickness")
    if len(values) != 1 and not (len(values) == 2 and str(values[1]) == "locked"):
        raise ValueError("Unrecognized thickness annotation")
    t = k._number(values[0])
    if not 1e-7 <= t <= 100:
        raise ValueError(f"Invalid KiCad thickness {t} mm")
    return t


def _plies(row, kind):
    # In the KiCad text format 'addsublayer' separates runs of repeated attributes.
    groups = [[row[0], row[1]]]
    for v in row[2:]:
        if str(v) == "addsublayer":
            groups.append([row[0], row[1]])
        elif isinstance(v, list) and v and str(v[0]) == "addsublayer":
            if v[1:]:
                raise StackError("ambiguous_stackup", "Unsupported nested dielectric sublayer")
            groups.append([row[0], row[1]])
        else:
            groups[-1].append(v)
    for part in groups:
        er = k._number(k._one(part, "epsilon_r")) if k._children(part, "epsilon_r") else None
        if er is not None and not 1 <= er <= 1000:
            raise ValueError("Invalid KiCad dielectric constant")
        material = str(k._one(part, "material")) if k._children(part, "material") else None
        ply = {"height_mm": _thickness(part), "er": er, "material": material, "type": kind}
        if k._children(part, "loss_tangent"):
            ply["tan_delta"] = k._number(k._one(part, "loss_tangent"))
        yield ply


def parse_stackup(root: list, *, conditional_route=False) -> dict:
    names = k._layer_names(root)
    entries = [x for s in k._children(root, "setup") for x in k._children(s, "stackup")]
    if len(entries) != 1:
        raise StackError("missing_stackup", "Need exactly one saved KiCad stackup")
    layers, gaps, pending, coatings = [], [], [], []
    warnings = []
    offset = None
    for row in k._children(entries[0], "layer"):
        kind, name = str(k._one(row, "type")), str(row[1])
        if (kind == "copper") != name.endswith(".Cu"):
            raise StackError("ambiguous_stackup", "Copper type and layer name conflict")
        if kind in ("prepreg", "core"):
            if not layers or len(layers) == len(names):
                raise StackError("ambiguous_stackup", "Dielectric outside the conductor stack")
            pending.extend(_plies(row, kind))
            continue
        if kind != "copper":
            if 0 < len(layers) < len(names) or name not in {
                "F.Mask",
                "F.Paste",
                "F.SilkS",
                "F.Silkscreen",
                "B.Mask",
                "B.Paste",
                "B.SilkS",
                "B.Silkscreen",
            }:
                raise StackError("ambiguous_stackup", f"Unrecognized material {name} within stack")
            if name.endswith(".Mask") and k._children(row, "thickness"):
                coatings.append(_thickness(row))
            continue
        if len(layers) >= len(names) or names[len(layers)] != name:
            raise StackError("ambiguous_stackup", "KiCad stackup and copper table order disagree")
        thick = _thickness(row)
        if layers:
            if not pending:
                raise StackError(
                    "missing_stackup", "Missing dielectric between consecutive copper layers"
                )
            height = fsum(p["height_mm"] for p in pending)
            gaps.append(
                {"above": layers[-1]["id"], "below": name, "height_mm": height, "plies": pending}
            )
            offset += height
            pending = []
        else:
            offset = -thick / 2
        layers.append(
            {"id": name, "z_mm": round(offset + thick / 2, 12), "thickness_um": round(thick * 1e3, 10)}
        )
        offset += thick
    if len(layers) != len(names):
        raise StackError("ambiguous_stackup", "Missing copper in the physical stack")
    total = round(offset + layers[0]["thickness_um"] / 2000, 12)
    if coatings:
        warnings.append("Coatings do not enter copper centre spacing or the field model.")
    general = k._children(root, "general")
    if len(general) > 1:
        raise ValueError("Duplicate general block")
    nominal = None
    condition = {}
    if general and k._children(general[0], "thickness"):
        nominal = k._number(k._one(general[0], "thickness"))
        coated = round(total + fsum(coatings), 12)
        closest = min((total, coated), key=lambda t: abs(nominal - t))
        delta = round(nominal - closest, 12)
        mismatch = abs(delta) > 0.00100000001
        if nominal <= 0 or (mismatch and not conditional_route):
            raise StackError(
                "stackup_thickness", "General thickness differs from saved copper and dielectrics"
            )
        if mismatch:
            condition = {
                "basis": "conditional_nominal_stackup",
                "signoff_eligible": False,
                "thickness_check": {
                    "nominal_mm": nominal,
                    "bare_mm": total,
                    "with_mask_mm": coated,
                    "mask_in_closest_total": closest != total,
                    "mask_in_field": False,
                    "residual_mm": delta,
                    "residual_um": round(delta * 1000, 9),
                    "rescaled": False,
                },
            }
            warnings.append(
                f"Nominal thickness residual {delta:g} mm. Unscaled saved stack for screening only."
            )
    if any(p["er"] is None for g in gaps for p in g["plies"]):
        warnings.append("Missing dielectric permittivity. Do not infer it from a material name.")
    return {
        "layers": layers,
        "gaps": gaps,
        "copper_count": len(layers),
        "face_to_face_mm": total,
        "nominal_mm": nominal,
        **condition,
        "warnings": warnings,
    }


def inspect_board(path: Path | str) -> dict:
    """Read the stack only. This does not validate routing or solve a circuit."""
    raw = Path(path).read_bytes()
    body = {
        "format": "pcbphys.stackup/1",
        "status": "ok",
        "board_sha256": sha256(raw).hexdigest(),
        "hardware_validation": "not_established",
        **parse_stackup(parse_root(raw)),
    }
    return {**body, "result_sha256": digest(body)}
