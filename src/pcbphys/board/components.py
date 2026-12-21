"""Passive candidates from saved attributes and physical pads, without electrical stimuli."""

from __future__ import annotations

import math
import re
from collections import Counter, defaultdict

from .. import kicad as k
from ..jlceda.reader import mm
from .kicad_lands import net_of

# Illustrative chip MLCC ESR (milli-ohm), ESL (nH), at the component pins.
# The 0402 reference is consistent with the example.mlcc.100n device card.
_PACKAGE_RL = {"0402": (8, 0.28), "0603": (12, 0.5), "0805": (16, 0.8), "1206": (20, 1.0)}
_UNCERTAINTY = (
    "Illustrative MLCC package estimate only. ESR/ESL vary with part and frequency, "
    "capacitance with bias and temperature. Verify datasheet and add mounting/contact R and L."
)
_NUMBER = r"(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+)"
_PASSIVE = re.compile(r"(?:[CR][0-9_?-].*|(?:RN|RA|CA)[0-9]+)", re.IGNORECASE)
_LABEL = re.compile(r"([CR])_([^_]+)_([0-9]{4})", re.IGNORECASE)
_TOLERANCE = re.compile(rf"(?:\s*±\s*|\s+)({_NUMBER})\s*%$")
_VOLTAGE = re.compile(rf"\s*/\s*({_NUMBER})\s*[vV]$")


def _nominal(value, kind):
    """Strip only complete engineering annotations, preserving SI prefix case."""
    text = value.strip()
    label = _LABEL.fullmatch(text)
    if label:
        if label[1].upper() != kind:
            return ""
        text = label[2]
    tolerance = _TOLERANCE.search(text)
    if tolerance and 0 < float(tolerance[1]) < 100:
        text = text[: tolerance.start()]
    voltage = _VOLTAGE.search(text) if kind == "C" else None
    if voltage and 0 < float(voltage[1]) < math.inf:
        text = text[: voltage.start()]
    return text


def parse_capacitance_nf(value: str) -> float | None:
    """An explicit SI unit or a three-digit capacitor marking in pF."""
    text = _nominal(value, "C").replace("μ", "u").replace("µ", "u")
    if re.fullmatch(r"[1-9][0-9]{2}", text):
        exponent = int(text[2])
        # EIA multipliers 8 and 9 stand for 0.01 and 0.1.
        if exponent >= 8:
            exponent -= 10
        return int(text[:2]) * 10.0 ** (exponent - 3)
    embedded = re.fullmatch(r"([0-9]*)([pPnNuUm])([0-9]+)[fF]?", text)
    if embedded:
        number, unit = f"{embedded[1]}.{embedded[3]}", embedded[2]
    else:
        match = re.fullmatch(rf"({_NUMBER})\s*([pPnNuUm])[fF]?", text)
        if not match:
            return None
        number, unit = match.groups()
    nf = float(number) * {"p": 0.001, "n": 1, "u": 1000, "m": 1e6}[unit.lower()]
    return nf if 1e-6 <= nf <= 1e10 else None  # PDN Shunt range


def parse_resistance_ohm(value: str) -> float | None:
    """Preserve the distinction between milli and mega, including RKM decimal notation."""
    text = _nominal(value, "R")
    scale = {"": 1, "R": 1, "r": 1, "m": 0.001, "k": 1000, "K": 1000, "M": 1e6}
    embedded = re.fullmatch(r"([0-9]+)([RrkKMm])([0-9]+)", text)
    if embedded:
        number, unit = f"{embedded[1]}.{embedded[3]}", embedded[2]
    else:
        match = re.fullmatch(rf"({_NUMBER})\s*([mkKM]?)(?:[RrΩΩ]|[Oo]hms?)?", text)
        if not match:
            return None
        number, unit = match.groups()
    ohms = float(number) * scale[unit]
    return ohms if math.isfinite(ohms) else None


def parse_package(footprint: str) -> str | None:
    """Match an imperial size token, never a substring of a part ID or a metric code."""
    sizes = set(
        re.findall(
            r"(?<![A-Z0-9])[CR]?(0402|0603|0805|1206)(?![A-Z0-9]|[\s_-]*METRIC)",
            footprint.upper(),
        )
    )
    return sizes.pop() if len(sizes) == 1 else None


def _unique(values):
    texts = {v.strip() for v in values if isinstance(v, str) and v.strip()}
    return texts.pop() if len(texts) == 1 else ""


def _kicad_parts(root, table):
    for fp in k._children(root, "footprint"):
        try:
            ref = k._reference(fp)
        except (ValueError, IndexError):
            continue
        if not _PASSIVE.fullmatch(ref):
            continue
        value = _unique(
            str(row[2])
            for tag in ("property", "fp_text")
            for row in k._children(fp, tag)
            if len(row) >= 3 and str(row[1]).lower() == "value"
        )
        footprint = str(fp[1]) if len(fp) > 1 and not isinstance(fp[1], list) else ""
        pads, reasons = [], []
        if any(str(flag) == "dnp" for attr in k._children(fp, "attr") for flag in attr[1:]):
            reasons.append("do_not_populate")
        try:
            origin = k._at(fp)
            for pad in k._children(fp, "pad"):
                pin = str(pad[1])
                if str(pad[2]) not in ("smd", "connect", "thru_hole") or not pin.strip():
                    reasons.append("invalid_terminal")
                pads.append(
                    {
                        "pad_id": f"{ref}.{pin}",
                        "net": net_of(table, pad),
                        "at_mm": list(k.shapes.pad_position(origin, k._at(pad))),
                    }
                )
        except (ValueError, IndexError, OverflowError):
            reasons.append("unresolved_placement")
        yield ref, value, footprint, pads, reasons


def _jlc_parts(board, placement):
    attrs = defaultdict(lambda: defaultdict(list))
    for _, row in board.rows("ATTR"):
        cid, key = row.get("parentId"), row.get("key")
        if isinstance(cid, str) and isinstance(key, str):
            attrs[cid][key].append(row.get("value"))
    grouped = defaultdict(list)
    if placement is not None:
        for uid, origin in placement.origins.items():
            grouped[origin["component_id"]].append((uid, placement.pads[uid]))
    for cid, item in board.rows("COMPONENT"):
        fields = attrs[cid]
        if isinstance(item.get("attrs"), dict):
            for key, val in item["attrs"].items():
                fields[key].append(val)
        ref = _unique(fields["Designator"])
        if not _PASSIVE.fullmatch(ref):
            continue
        fid = _unique(fields["Footprint"])
        meta = board.footprints.get(fid, {}).get("META", {}).get("META", {})
        title = _unique([meta.get("title")])
        package = _unique(fields["Package"])
        footprint = " ".join(filter(None, (title, package))) or fid
        value = _unique(
            fields["Value"] or fields["Capacitance" if ref.upper().startswith("C") else "Resistance"]
        )
        pads, reasons = [], []
        if placement is None:
            reasons.append("unresolved_placement")
        else:
            try:
                for uid, pad in grouped[cid]:
                    pads.append(
                        {
                            "pad_id": uid,
                            "net": pad["netName"],
                            "at_mm": [mm(pad["centerX"]), mm(pad["centerY"])],
                        }
                    )
            except ValueError:
                reasons.append("unresolved_placement")
        yield ref, value, footprint, pads, reasons


def _classify(row, roles, shunts):
    ref, pads = row["reference"], row["pads"]
    a, b = (pad["net"] for pad in pads)
    ra, rb = roles.get(a, set()), roles.get(b, set())
    row["at_mm"] = [(x + y) / 2 for x, y in zip(pads[0]["at_mm"], pads[1]["at_mm"], strict=True)]
    if "r_ohm" in row:
        resistance = row["r_ohm"]
        row["role"] = "resistor"
        if 0 < resistance <= 0.1:
            row["role"] = "current_sense_candidate"
        elif (
            1 <= resistance <= 220
            and (ra | rb) & {"clock", "digital", "differential_candidate"}
            and not (ra | rb) & {"supply", "return"}
        ):
            row["role"] = "series_termination_candidate"
        return
    row["role"] = "capacitor"
    rails = {"supply", "return"}
    if ra & rails == {"return"}:
        a, b, ra, rb = b, a, rb, ra
    if ra & rails != {"supply"} or rb & rails != {"return"}:
        return
    esr, esl = _PACKAGE_RL[row["package"]]
    source = "estimated_package_default"
    row.update(
        role="decoupling_candidate",
        power_net=a,
        return_net=b,
        parasitics={"esr_mohm": esr, "esl_nh": esl, "source": source, "uncertainty": _UNCERTAINTY},
    )
    # A proposed port ID only. Port area and mounting corrections require user data.
    shunts.append(
        {
            "id": ref,
            "port": ref,
            "kind": "decap",
            "c_nf": row["c_nf"],
            "r_mohm": esr,
            "l_nh": esl,
            "source": source,
        }
    )


def inventory(board, candidates, *, table=None, placement=None):
    """Only unambiguous, two-terminal, assigned parts may contribute numerical candidates."""
    parts = list(_kicad_parts(board, table) if table is not None else _jlc_parts(board, placement))
    counts = Counter(part[0] for part in parts)
    roles = {c["net"]: set(c["roles"]) for c in candidates}
    components, shunts = [], []
    for ref, value, footprint, pads, reasons in sorted(parts, key=lambda p: p[0]):
        package = parse_package(footprint)
        cap = ref.upper().startswith("C")
        nominal = parse_capacitance_nf(value) if cap else parse_resistance_ohm(value)
        if counts[ref] != 1 or len(ref) > 256 or "?" in ref or ref != ref.strip():
            reasons.append("ambiguous_reference")
        if not package:
            reasons.append("unknown_package")
        label = _LABEL.fullmatch(value.strip())
        if label and package and label[3] != package:
            reasons.append("conflicting_package")
        if nominal is None:
            reasons.append("invalid_value")
        if "unresolved_placement" not in reasons:
            if len(pads) != 2 or len({p["pad_id"] for p in pads}) != 2:
                reasons.append("expected_two_terminals")
            elif any(not p["net"].strip() for p in pads):
                reasons.append("unassigned_net")
            elif pads[0]["net"] == pads[1]["net"]:
                reasons.append("same_net")
        row = {
            "reference": ref,
            "value": value,
            "footprint": footprint,
            "package": package,
            "pads": pads,
            "status": "unresolved" if reasons else "resolved",
            "reasons": list(dict.fromkeys(reasons)),
        }
        if not reasons:
            row["c_nf" if cap else "r_ohm"] = nominal
            _classify(row, roles, shunts)
        components.append(row)
    return {"components": components, "shunts": shunts}
