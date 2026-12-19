"""Parallel-line event sweep, retaining the real ends of both routes."""

from __future__ import annotations

from itertools import pairwise
from math import hypot
from pathlib import Path

from ..core import current
from ..si.board import TOL, UnsupportedBoard
from ..si.multilayer import extract_window
from .schema import Pair, Separate, check_pieces


def _same(a, b):
    if isinstance(a, Pair) and isinstance(b, Pair):
        return a.widths_mm == b.widths_mm and a.gap_mm == b.gap_mm
    if isinstance(a, Separate) and isinstance(b, Separate):
        return all(
            bool(x) == bool(y) and (not x or wa == wb)
            for x, y, wa, wb in zip(a.lengths, b.lengths, a.widths_mm, b.widths_mm, strict=True)
        )
    return False


def _merge(a, b):
    if isinstance(a, Pair):
        return Pair(
            kind="pair",
            length_mm=round(a.length_mm + b.length_mm, 10),
            widths_mm=a.widths_mm,
            gap_mm=a.gap_mm,
        )
    return Separate(
        kind="separate",
        lengths_mm=[round(x + y, 10) for x, y in zip(a.lengths, b.lengths, strict=True)],
        widths_mm=a.widths_mm,
    )


def _split(rows, direction, inset):
    """Sweep ordered centreline projections. A zero-length channel is an identity."""
    a0, a1 = (row[0]["a"] for row in rows)
    b0, b1 = (row[-1]["b"] for row in rows)
    if min(b0, b1) <= max(a0, a1) + TOL:
        raise UnsupportedBoard(
            "no_parallel_overlap", "No common interval. End fringing cannot be inferred"
        )
    if inset and (abs(a0 - a1) > TOL or abs(b0 - b1) > TOL):
        raise UnsupportedBoard("staggered_inset", "Cropping staggered ports would hide adjacent copper")
    ux, uy = direction

    def xy(z, h):
        return [round(z * ux - h * uy, 10), round(z * uy + h * ux, 10)]

    # Adjacent round end caps can meet across a width step even when both
    # nominal edge gaps are positive. Check actual disc-swept trace distances.
    if sum(map(len, rows)) > 2048:
        raise UnsupportedBoard("too_many_track_records", "Reduce the selected straight route")
    for p in rows[0]:
        for q in rows[1]:
            r = (p["w"] + q["w"]) / 2
            if abs(p["h"] - q["h"]) > r + TOL:
                continue
            dx = max(0, p["a"] - q["b"], q["a"] - p["b"])
            if hypot(dx, p["h"] - q["h"]) <= r + TOL:
                raise UnsupportedBoard(
                    "touching_traces",
                    "Round copper envelopes touch or overlap",
                    xy(max(p["a"], q["a"]), q["h"]),
                )

    cuts = sorted({r[k] for row in rows for r in row for k in ("a", "b")})
    cursors = [0, 0]
    sections, markers = [], []
    for a, b in pairwise(cuts):
        if b - a <= TOL:
            continue
        active = {}
        for i, row in enumerate(rows):
            while cursors[i] < len(row) and row[cursors[i]]["b"] <= a + TOL:
                cursors[i] += 1
            if cursors[i] < len(row):
                t = row[cursors[i]]
                if t["a"] <= a + TOL and t["b"] >= b - TOL:
                    active[i] = t
        if not active:
            raise UnsupportedBoard("noncontiguous_path", "No conductor in a projected interval")
        length = round(b - a, 10)
        origins = [
            {"line": i + 1, "start_mm": xy(a, t["h"]), "end_mm": xy(b, t["h"]), "uuid": t["uuid"]}
            for i, t in active.items()
        ]
        if length < 1e-5:
            raise UnsupportedBoard(
                "unresolved_boundary", "Unresolved width or endpoint boundary", origins[0]["start_mm"]
            )
        if len(active) == 2:
            widths = [active[i]["w"] for i in range(2)]
            gap = round(abs(active[0]["h"] - active[1]["h"]) - sum(widths) / 2, 10)
            if gap < 1e-5:
                raise UnsupportedBoard("unresolved_gap", "Edge gap too small", origins[0]["start_mm"])
            current = Pair(kind="pair", length_mm=length, widths_mm=widths, gap_mm=gap)
        else:
            i, t = next(iter(active.items()))
            current = Separate(
                kind="separate",
                lengths_mm=[length if i == j else 0.0 for j in range(2)],
                widths_mm=[t["w"]] * 2,
            )
        if sections and _same(current, sections[-1]):
            sections[-1] = _merge(sections[-1], current)
            markers[-1].extend(origins)
        else:
            sections.append(current)
            markers.append(origins)
    return sections, markers


def resolve(task, folder: Path):
    if task.kicad is None:
        return task.stackup, task.sections, {"type": "explicit", "slices": [[] for _ in task.sections]}
    if (core := current()) is not None:
        return core.geometry.window(
            "coupling", task, folder / task.kicad.path, lambda: _board_geometry(task, folder)
        )
    return _board_geometry(task, folder)


def _board_geometry(task, folder):

    def slicer(rows, direction):
        try:
            return _split(rows, direction, task.kicad.port_inset_mm)
        except ValueError as exc:
            if isinstance(exc, UnsupportedBoard):
                raise
            raise UnsupportedBoard("unsupported_cross_section", str(exc)) from exc

    field, parts, info = extract_window(task, folder / task.kicad.path, slicer)
    try:
        check_pieces(parts, field)
    except ValueError as exc:
        err = UnsupportedBoard("unsupported_cross_section", str(exc))
        err.geometry, err.board_sha256 = info, info["board_sha256"]
        raise err from exc
    return field, parts, info
