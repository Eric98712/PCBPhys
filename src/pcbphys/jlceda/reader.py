"""Read an EasyEDA Pro folder index and one PCB document without starting the editor."""

from __future__ import annotations

import hashlib
import json
import math
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from functools import cached_property
from pathlib import Path

from ..contract import decode, digest
from ..core import current

MIL_MM = 0.0254
COPPER = {1, 2, *range(15, 47)}
# Silk, masks, assembly, documentation, component/3D and drill drawings. 47 is HOLE.
DRAWING_LAYERS = {*range(3, 11), 13, 14, *range(48, 58)}


def number(v, name: str = "coordinate") -> float:
    if type(v) not in (int, float) or abs(v) > 1e10 or not math.isfinite(v):
        raise ValueError(f"Expected a finite PCB {name}")
    return float(v)


def mm(value):
    return round(number(value) * MIL_MM, 11)


def layer_no(value):
    if type(value) is not int or value <= 0:
        raise ValueError("Expected an integer layerId")
    return value


def line_net(row):
    net = row.get("netName")
    if not isinstance(net, str):
        raise ValueError("Invalid LINE netName")  # noqa: TRY004 - malformed external data
    return net


def keyed(kind, id_):
    key = decode(id_)
    if not isinstance(key, list) or len(key) != 2 or key[0] != kind:
        raise ValueError(f"Malformed {kind} record key")
    return key[1]


def _parts(row):
    # A JSON string can itself contain '||'. Only a delimiter after the
    # complete header object starts the payload.
    _, end = json.JSONDecoder().raw_decode(row)
    if not row.startswith("||", end):
        raise ValueError("Missing double-bar record delimiter")
    head = decode(row[:end])
    payload = row[end + 2 :]
    if payload.endswith("|"):
        payload = payload[:-1]
    elif payload:
        raise ValueError("Truncated record")
    data = decode(payload) if payload else ""
    if not isinstance(head, dict) or (not isinstance(data, dict) and data != ""):
        raise ValueError("Expected JSON record header and an object or tombstone")
    return head, data


def records(raw: bytes, uuid: str | None = None):
    """Public board-only view. Embedded documents never leak into PCB atoms."""
    return _documents(raw, uuid)[:3]


def _documents(raw: bytes, uuid: str | None):
    """Reduce each (document type, UUID) independently, including embedded pad libraries."""
    core = current()
    docs = {}
    doc = None
    client = None
    winners = {}
    for line, row in enumerate(raw.decode("utf-8-sig").split("\n"), 1):
        if not row.strip():
            continue
        try:
            head, item = _parts(row.strip()) if core is None else core.geometry.atom(row.strip(), _parts)
            kind = head["type"]
            if kind in ("DOCHEAD", "DOCTYPE"):
                doc = None
                if not isinstance(item, dict) or not isinstance(item.get("docType"), str):
                    raise ValueError("Missing document type")
                if item["docType"] in ("PCB", "FOOTPRINT"):
                    uid, client = item["uuid"], item["client"]
                    if not isinstance(uid, str) or not uid or not isinstance(client, str) or not client:
                        raise ValueError("Missing document or client ID")
                    doc = (item["docType"], uid)
                    if doc[0] == "PCB":
                        docs[uid] = item
                continue
            if kind == "DELETE_DOC":
                raise ValueError("Deleted document marker. Use a clean, current project snapshot")
            if doc is None:
                if not docs and line == 1:
                    raise ValueError("Missing document header")
                continue
            identity = head["id"]
            ticket = head["ticket"]
            if not isinstance(kind, str) or not isinstance(identity, str) or not identity:
                raise ValueError("Missing record type or identifier")
            if type(ticket) is not int or ticket < 0:
                raise ValueError("Invalid change ticket")
            key = (doc, kind, identity)
            old = winners.get(key)
            if old is None or (-ticket, client) < old[:2]:
                winners[key] = (-ticket, client, item)
            elif old[:2] == (-ticket, client) and digest(old[2]) != digest(item):
                raise ValueError(f"Conflicting {kind} atoms with the same ticket and client")
        except (KeyError, ValueError, TypeError) as exc:
            raise ValueError(f"Invalid .epcb2 line {line}: {exc}") from exc
    if uuid is None:
        if len(docs) != 1:
            raise ValueError("Select a file containing exactly one PCB document")
        uuid = next(iter(docs))
    if uuid not in docs:
        raise ValueError("Project PCB UUID does not match the saved file")
    atoms = defaultdict(dict)
    footprints = defaultdict(lambda: defaultdict(dict))
    deleted = 0
    for ((doc_type, doc_id), kind, key), (_, _, item) in winners.items():
        if doc_type == "FOOTPRINT":
            if item != "":
                footprints[doc_id][kind][key] = item
        elif doc_id == uuid:
            if item == "":
                deleted += 1
            else:
                atoms[kind][key] = item
    if "META" not in atoms["META"]:
        raise ValueError("Missing PCB metadata")
    return uuid, dict(atoms), deleted, {k: dict(v) for k, v in footprints.items()}


@dataclass(frozen=True)
class Board:
    path: Path
    project: Path | None
    atoms: dict
    uuid: str
    deleted: int
    board_sha256: str
    project_sha256: str | None
    footprints: dict = field(default_factory=dict, repr=False)

    @cached_property
    def placement(self):
        from .assembly import place

        return place(self)

    @cached_property
    def layout(self):
        from .layout import extract

        return extract(self)

    def rows(self, kind):
        return self.atoms.get(kind, {}).items()

    def stack(self):
        layers = {}
        for key, row in self.rows("LAYER"):
            layer = layer_no(keyed("LAYER", key))
            if layer in layers or layer_no(row.get("layerId", layer)) != layer:
                raise ValueError("Conflicting layer table")
            layers[layer] = row
        physical = []
        seen = set()
        for key, row in self.rows("LAYER_PHYS"):
            layer = layer_no(keyed("LAYER_PHYS", key))
            if layer in seen:
                raise ValueError("Duplicate physical layer")
            seen.add(layer)
            physical.append(
                {
                    "id": layer,
                    "name": layers.get(layer, {}).get("layerName"),
                    "order": number(row.get("zIndex"), "zIndex"),
                    "raw_thickness": number(row.get("thickness"), "thickness"),
                    "er": row.get("permittivity"),
                    "tan_delta": row.get("lossTangent"),
                    "copper": layer in COPPER,
                    "enabled": layers.get(layer, {}).get("use"),
                }
            )
        physical.sort(key=lambda row: row["order"])
        return physical

    def summary(self):
        counts = Counter()
        lengths = Counter()
        for _, row in self.rows("LINE"):
            if layer_no(row.get("layerId")) not in COPPER:
                continue
            net = line_net(row)
            counts[net] += 1
            lengths[net] += math.dist(
                (mm(row.get("startX")), mm(row.get("startY"))),
                (mm(row.get("endX")), mm(row.get("endY"))),
            )
        result = {
            "format": "pcbphys.jlceda.board/1",
            "pcb": self.path.stem,
            "uuid": self.uuid,
            "board_sha256": self.board_sha256,
            "project_sha256": self.project_sha256,
            "active_records": dict(sorted((k, len(v)) for k, v in self.atoms.items() if v)),
            "tombstones": self.deleted,
            "y_axis": "up",
            "coordinate_unit": "mil",
            "mm_per_mil": MIL_MM,
            "physical_layers": self.stack(),
            "trace_segments": [
                {
                    "id": uid,
                    "net": line_net(row),
                    "layer": row["layerId"],
                    "start_mm": [mm(row["startX"]), mm(row["startY"])],
                    "end_mm": [mm(row["endX"]), mm(row["endY"])],
                    "width_mm": mm(row["width"]),
                }
                for uid, row in self.rows("LINE")
                if row["layerId"] in COPPER
            ],
            "straight_copper": {
                k: {"count": counts[k], "length_mm": round(lengths[k], 10)} for k in sorted(counts)
            },
        }
        try:
            result["placement"] = self.placement.inventory()
        except ValueError as exc:
            result["placement"] = {"status": "unresolved", "detail": str(exc)[:1024]}
        return result

    def unchanged(self):
        for path, old in ((self.path, self.board_sha256), (self.project, self.project_sha256)):
            if path is not None and hashlib.sha256(path.read_bytes()).hexdigest() != old:
                raise ValueError(
                    "The source changed while it was being evaluated. Retry from a stable snapshot"
                )

    def validate(self, executable: str):
        """Use the installed native format checker, not an editor session or an arbitrary job command."""
        proc = subprocess.run(
            [executable, "format", "validate", "--file", self.path.as_posix(), "--max-problems", "5"],
            capture_output=True,
            timeout=90,
            check=False,
        )
        self.unchanged()
        try:
            reply = decode(proc.stdout.decode("utf-8-sig").strip())
        except (ValueError, UnicodeError) as exc:
            raise ValueError("The native format checker did not return JSON") from exc
        if not isinstance(reply, dict) or reply.get("ok") is not True or proc.returncode:
            raise ValueError("The native format checker could not run")
        value = reply.get("value") or {}
        if not isinstance(value, dict) or value.get("ok") is not True:
            issues = value.get("problems", []) if isinstance(value, dict) else []
            raise ValueError(f"Native format validation failed: {issues[:2]}")
        return {"ok": True, "summary": value.get("summary", {})}


def read_board(path: str | Path, pcb: str | None = None) -> Board:
    """Accept a folder-project index or a standalone .epcb2 document."""
    path = Path(path).resolve(strict=True)
    project, project_hash, expected = None, None, None
    if path.suffix.lower() == ".eprj3":
        project = path
        raw = path.read_bytes()
        index = decode(raw.decode("utf-8-sig"))
        project_hash = hashlib.sha256(raw).hexdigest()
        if not isinstance(index, dict) or index.get("format") != "folder":
            raise ValueError("Expected an EasyEDA Pro folder project")
        profile = index.get("profile")
        pcbs = profile.get("pcbs") if isinstance(profile, dict) else None
        if not isinstance(pcbs, dict) or not pcbs:
            raise ValueError("No indexed PCBs in this .eprj3 project")
        choices = [
            (uid, v)
            for uid, v in pcbs.items()
            if isinstance(v, dict) and (pcb is None or pcb == v.get("title"))
        ]
        if len(choices) != 1:
            raise ValueError("Select one indexed PCB title explicitly")
        expected, info = choices[0]
        title = info.get("title")
        if not isinstance(title, str) or not title.strip() or any(c in title for c in "/\\:\0"):
            raise ValueError("Expected a safe PCB title")
        if not expected or expected != info.get("uuid"):
            raise ValueError("Inconsistent PCB UUID in the project index")
        board_dir = project.parent / "pcb"
        path = (board_dir / f"{title}.epcb2").resolve(strict=True)
        if path.parent != board_dir or path.suffix.lower() != ".epcb2":
            raise ValueError("Board source must live in the project's pcb directory")
    elif path.suffix.lower() != ".epcb2" or (pcb is not None and pcb != path.stem):
        raise ValueError("Select an .eprj3 project and PCB title or a matching .epcb2")
    data = path.read_bytes()
    actual, atoms, deleted, footprints = _documents(data, expected)
    if project and info.get("board") and atoms["META"]["META"].get("board") != info["board"]:
        raise ValueError("META.board differs from the project board assignment")
    if project and info.get("board"):
        boards = profile.get("boards")
        if (
            not isinstance(info["board"], str)
            or not isinstance(boards, dict)
            or info["board"] not in boards
        ):
            raise ValueError("Missing parent board in the project index")
    return Board(
        path, project, atoms, actual, deleted, hashlib.sha256(data).hexdigest(), project_hash, footprints
    )
