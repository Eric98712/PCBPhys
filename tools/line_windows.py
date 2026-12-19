"""Find and evaluate isolated straight windows on complex KiCad 10 boards.

Use the deterministic saved AND freshly filled native geometry on a copy.
Conservative clipping is local and intentionally will not clear an entire net.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

import numpy as np
import shapely as sh

from pcbphys.contract import digest
from pcbphys.si import solve
from pcbphys.si.analysis import si_code_hash
from pcbphys.si.board import UnsupportedBoard
from pcbphys.si.multilayer import _build_stack
from pcbphys.si.schema import SiTask
from pcbphys.stackup import inspect_board, parse_root, parse_stackup

NATIVE = Path(__file__).with_name("kicad_window_capture.py")
SCALE = 1_000_000
TOL = 0.00001  # 10 nm, away from the end caps, for polygon rounding
BASE = {
    "format": "pcbphys.si/1",
    "loss": {"model": "lossless"},
    "reference_ohm": 50.0,
    "sweep": {"stop_hz": 1e9, "points": 101},
}


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def _stack_only(path):
    """Index the three required top-level blocks without re-parsing thousands of pads.

    KiCad must still load the entire file. Use the normal reader for unfamiliar
    tokenization. Never accept a truncated or duplicated physical stack here.
    """
    raw = path.read_bytes()
    root = re.match(rb"(?:\xef\xbb\xbf)?\s*\(\s*kicad_pcb(?=\s|\()", raw)
    if root is None:
        return inspect_board(path)
    structural = re.compile(rb'"(?:[^"\\]++|\\.)*+"|[();"\\]')
    wanted = re.compile(rb"\(\s*(?:layers|general|setup)(?=\s|\(|\))")
    key = re.compile(rb"\(\s*[a-zA-Z_][a-zA-Z_0-9]*(?=\s|\(|\))")
    blocks = []
    level = 1
    take = False
    end = None
    for token in structural.finditer(raw, root.end()):
        kind = raw[token.start()]
        if kind == 40:
            if level == 1:
                start = token.start()
                if not key.match(raw, start):
                    return inspect_board(path)
                take = bool(wanted.match(raw, start))
            level += 1
        elif kind == 41:
            level -= 1
            if level == 1 and take:
                blocks.append(raw[start : token.end()])
            if level == 0:
                end = token.end()
                break
        elif kind != 34 or token.end() - token.start() < 2:
            return inspect_board(path)
    if end is None or raw[end:].strip():
        return inspect_board(path)
    body = {
        "format": "pcbphys.stackup/1",
        "status": "ok",
        "board_sha256": sha256(raw).hexdigest(),
        "hardware_validation": "not_established",
        **parse_stackup(parse_root(b"(kicad_pcb\n" + b"\n".join(blocks) + b"\n)")),
    }
    return {**body, "result_sha256": digest(body)}


def capture(board, python, reference):
    """Only temporary copies are loaded by KiCad, including the local project rules."""
    board = Path(board).resolve(strict=True)
    python = Path(python).resolve(strict=True)
    if board.suffix.lower() != ".kicad_pcb":
        raise ValueError("Select a .kicad_pcb file")
    if not reference.strip():
        raise ValueError("Specify the reference net")
    project = board.with_suffix(".kicad_pro")
    rules = board.with_suffix(".kicad_dru")
    with tempfile.TemporaryDirectory(prefix="pcbphys geometry ") as folder:
        work = Path(folder)
        files = {}
        for f in (board, project, rules):
            if f == board or f.is_file():
                shutil.copyfile(f, work / f.name)
                files[f.suffix] = file_hash(work / f.name)
        stack = _stack_only(work / board.name)
        if stack["copper_count"] not in (2, 4, 6):
            raise ValueError("Native window search is limited to 2, 4 and 6 copper layers")
        dst = work / "extracted.json"
        result = subprocess.run(
            [
                str(python),
                "-I",
                "-X",
                "utf8",
                str(NATIVE.resolve()),
                str(work / board.name),
                reference,
                str(dst),
            ],
            cwd=work,
            capture_output=True,
            encoding="utf8",
            errors="replace",
            timeout=360,
            check=False,
        )
        if result.returncode or not dst.is_file():
            raise ValueError("Native KiCad read failed. " + result.stderr[-800:])
        raw = json.loads(dst.read_bytes())
        if raw["reference"] != reference or any(
            file_hash(board.with_suffix(ext)) != fingerprint for ext, fingerprint in files.items()
        ):
            raise ValueError("Input changed during native read")
    return raw, stack, files


def _polygons(rows):
    polygons = []
    for rings in rows:
        xy = [np.asarray(r, float) / SCALE for r in rings]
        poly = sh.Polygon(xy[0], xy[1:])
        if poly.is_empty or not poly.is_valid:
            raise ValueError("Unresolved KiCad polygon: " + sh.is_valid_reason(poly))
        polygons.append(poly)
    return polygons


def _union(rows):
    polygons = _polygons(rows)
    value = sh.MultiPolygon(polygons)
    if not value.is_valid:
        value = sh.union_all(polygons)
    if not value.is_valid:
        raise ValueError("Failed to resolve native copper")
    return value


def _span(geom, d):
    pts = sh.get_coordinates(geom)
    z = pts @ d
    return float(z.min()), float(z.max())


def _ranges(shape, d):
    """Separate projections of disconnected obstructions. No sampling along a trace."""
    if shape.is_empty:
        return []
    if hasattr(shape, "geoms"):
        return [interval for part in shape.geoms for interval in _ranges(part, d)]
    return [_span(shape, d)]


def _free(interval, forbidden):
    lo, hi = interval
    for a, b in sorted(forbidden):
        if b < lo or a > hi:
            continue
        if a > lo:
            yield lo, a
        lo = max(lo, b)
    if lo < hi:
        yield lo, hi


@dataclass
class Track:
    uid: str
    net: str
    layer: str
    width: float
    line: sh.LineString
    direction: np.ndarray
    endpoints: np.ndarray

    def span(self, d):
        a, b = self.endpoints @ d
        return (float(a), float(b)) if a <= b else (float(b), float(a))

    @classmethod
    def parse(cls, t):
        a, b = np.array([t["a"], t["b"]], float) / SCALE
        d = b - a
        if d[0] < 0 or (d[0] == 0 and d[1] < 0):
            d = -d
        if not np.linalg.norm(d) > 0 or t["width"] <= 0:
            raise ValueError("Invalid nonpositive track geometry")
        return cls(
            t["uuid"],
            t["net"],
            t["layer"],
            t["width"] / SCALE,
            sh.LineString([a, b]),
            d / np.linalg.norm(d),
            np.asarray([a, b]),
        )


def _links(planes, returns, margin):
    for v in returns:
        x, y = np.array(v["xy"]) / SCALE
        p = sh.Point(x, y)
        if all(
            plane.contains(p) and plane.boundary.distance(p) > v["radius"] / SCALE + margin
            for plane in planes
        ):
            yield v["uuid"]


class WindowIndex:
    def __init__(self, raw, stack):
        self.stack = stack
        self.layers = raw["layers"]
        self.reference = raw["reference"]
        self.raw = raw
        if (
            raw["format"] != "pcbphys.native-window/1"
            or raw["board_sha256"] != stack["board_sha256"]
            or self.layers != [r["id"] for r in stack["layers"]]
            or not self.reference.strip()
            or not 0 <= raw["arc_error_nm"] <= 100_000
            or (
                stack["nominal_mm"] is not None
                and abs(raw["thickness_nm"] / SCALE - stack["nominal_mm"]) > 0.0010000001
            )
        ):
            raise ValueError("Native stack, board identity or nominal thickness mismatch")
        self.margin = max(0.005, raw["arc_error_nm"] / SCALE) * 2 + 0.001
        self.outline = _union(raw["outline"])
        if self.outline.is_empty:
            raise ValueError("No native board boundary")
        self.tracks = [Track.parse(t) for t in raw["tracks"]]
        self.returns = raw["returns"]
        if (
            any(t.layer not in self.layers or not t.uid or not t.net for t in self.tracks)
            or len({t.uid for t in self.tracks}) != len(self.tracks)
            or any(ly is not None and ly not in self.layers for ly, _ in raw["blocked"])
            or len({v["uuid"] for v in self.returns}) != len(self.returns)
        ):
            raise ValueError("Inconsistent native tracks, obstacles or via identities")
        self.states = {}
        self.links = {}
        self.obstructions = {}
        self.reference_obstructions = {}
        self.chords = {}
        ground_tracks = {t.uid for t in self.tracks if t.net == self.reference}
        for name in self.layers:
            common = [
                (None, sh.box(*(np.asarray(b) / SCALE)))
                for ly, b in raw["blocked"]
                if ly in (None, name)
            ]
            tracks = [
                (t.uid, t.line.buffer(t.width / 2 * 1.00031, quad_segs=32))
                for t in self.tracks
                if t.layer == name
            ]
            other = common + tracks
            self.obstructions[name] = ([k for k, _ in other], sh.STRtree([p for _, p in other]))
            # An inscribed segment or point can only disqualify a candidate.
            # Every survivor is still checked with the full polygon intersection.
            centers = [np.asarray(p.bounds).reshape(2, 2).mean(axis=0) for _, p in common]
            self.chords[name] = np.asarray(
                [*([c, c] for c in centers), *(t.endpoints for t in self.tracks if t.layer == name)],
                float,
            ).reshape(-1, 2, 2)
            self.reference_obstructions[name] = sh.STRtree(
                [p for uid, p in tracks if uid not in ground_tracks]
                + [sh.box(*(np.asarray(b) / SCALE)) for ly, b in raw["blocked"] if ly == name]
            )

    def _metal(self, state, name, field):
        key = (state, name, field)
        if key not in self.states:
            self.states[key] = _union(self.raw[state][name][field])
            sh.prepare(self.states[key])
        return self.states[key]

    def _plane(self, state, layer):
        key = (state, layer, "parts")
        if key not in self.states:
            ground = self._metal(state, layer, "ground")
            copper = self._metal(state, layer, "all_copper")
            shield = ground.intersection(copper)
            self.states[key] = [
                part for part in sh.get_parts(shield) if part.geom_type == "Polygon" and part.area > 0
            ]
            sh.prepare(self.states[key])
        return self.states[key]

    def _stack(self, layer, side_er):
        idx = self.layers.index(layer)
        refs = [self.layers[i] for i in (idx - 1, idx + 1) if 0 <= i < len(self.layers)]
        job = SiTask.model_validate(
            {
                **BASE,
                "name": "native cross section",
                "stackup": "from_board",
                "kicad": {
                    "path": "copy.kicad_pcb",
                    "nets": ["window" if self.reference != "window" else "trace"],
                    "signal_layer": layer,
                    "reference_net": self.reference,
                    "clearance_mm": 1.0,
                    "side_er": side_er if len(refs) == 2 else None,
                },
            }
        )
        return refs, _build_stack(job, self.stack, idx)

    def _ground(self, state, refs, sample):
        picked = []
        for ref in refs:
            matches = [i for i, part in enumerate(self._plane(state, ref)) if part.covers(sample)]
            if len(matches) != 1:
                return set()
            picked.append(matches[0])
        if len(refs) == 1:
            return {"single_plane"}
        key = (state, *zip(refs, picked, strict=True))
        if key not in self.links:
            planes = [self._plane(state, ref)[i] for ref, i in zip(refs, picked, strict=True)]
            self.links[key] = set(_links(planes, self.returns, self.margin))
        return self.links[key]

    def _obstacles(self, layer, selected, strip):
        labels, tree = self.obstructions[layer]
        return np.array(
            [i for i in tree.query(strip, predicate="intersects") if labels[i] not in selected],
            dtype=np.intp,
        )

    def candidates(self, layer, minimum, nets, uuids, mode):
        sources = [
            t
            for t in self.tracks
            if t.layer == layer
            and t.net != self.reference
            and t.line.length >= minimum
            and (not nets or t.net in nets)
            and (not uuids or t.uid in uuids)
        ]
        sources.sort(key=lambda t: t.uid)
        if uuids:
            indexed = {t.uid: t for t in sources}
            if set(indexed) == set(uuids):
                yield [indexed[key] for key in uuids]
            return
        if mode not in {"pair", "coupling"} and len(nets) < 2:
            for t in sources:
                yield [t]
        if mode != "single" and len(nets) != 1 and len(sources) > 1:
            idx = self.layers.index(layer)
            height = min(
                self.stack["gaps"][i]["height_mm"]
                for i in (idx - 1, idx)
                if 0 <= i < len(self.layers) - 1
            )
            index = sh.STRtree([t.line for t in sources])
            widest = max(t.width for t in sources)
            for i, a in enumerate(sources):
                pitch = (a.width + widest) / 2 if mode == "coupling" else a.width
                for j in sorted(
                    index.query(a.line, predicate="dwithin", distance=pitch + 30 * height + TOL)
                ):
                    if j <= i:
                        continue
                    b = sources[j]
                    if (
                        a.net == b.net
                        or (mode != "coupling" and a.width != b.width)
                        or np.linalg.norm(a.direction - b.direction) > 1e-9
                    ):
                        continue
                    start, stop = zip(*(t.span(a.direction) for t in (a, b)), strict=True)
                    if min(stop) - max(start) >= minimum:
                        yield [b, a] if nets and b.net == nets[0] else [a, b]

    def select(self, group, refs, field, minimum, inset=None, detail=None, *, coupling=False):
        lead = group[0]
        layer = lead.layer
        w = lead.width
        d = lead.direction
        normal = np.array([-d[1], d[0]])
        if any(
            (not coupling and t.width != w) or t.layer != layer or np.linalg.norm(d - t.direction) > 1e-9
            for t in group
        ):
            return None, "not_parallel" if coupling else "not_parallel_equal_width"
        if len({t.net for t in group}) != len(group):
            return None, "same_net_pair"
        heights = [np.dot(t.endpoints[0], normal) for t in group]
        widths = [t.width for t in group]
        gap = (
            None if len(group) == 1 else round(float(abs(heights[0] - heights[1]) - sum(widths) / 2), 9)
        )
        if any(
            not 0.03 <= value / field.min_height <= 30 for value in (*widths, gap) if value is not None
        ):
            return None, "outside_shape_limit"
        margin = 5 * field.max_height + self.margin
        starts, ends = zip(*(t.span(d) for t in group), strict=True)
        lo, hi = max(starts), min(ends)
        if hi - lo < minimum + 2 * margin:
            return None, "short_overlap"
        if inset is not None and (inset < margin or hi - lo < minimum + 2 * inset):
            return None, "invalid_fixed_window"
        bounds = list(zip(heights, widths, strict=True))
        below = min(h - margin - width / 2 for h, width in bounds)
        above = max(h + margin + width / 2 for h, width in bounds)

        def rect(a, b, y0=below, y1=above):
            return sh.Polygon(
                [a * d + y0 * normal, b * d + y0 * normal, b * d + y1 * normal, a * d + y1 * normal]
            )

        pad = 0.0 if inset is None else inset - margin
        strip = rect(lo + pad, hi - pad)
        chosen = {t.uid for t in group}
        intervals = []
        cause = "short_overlap"

        def exclude(shape, reason, affected=None):
            nonlocal cause
            if not shape.is_empty:
                intervals.extend(_ranges(shape, d))
                cause = reason
                if detail is not None:
                    point = shape.representative_point()
                    detail.update(
                        affected_layer=affected or layer,
                        witness_mm=np.round(point.coords[0], 9).tolist(),
                    )

        def open_runs():
            if inset is not None:
                a, b = lo + inset, hi - inset
                return (
                    []
                    if any(end >= a - margin and start <= b + margin for start, end in intervals)
                    else [(a, b)]
                )
            return [
                (a + margin, b - margin)
                for a, b in _free((lo, hi), intervals)
                if b - a >= minimum + 2 * margin
            ]

        indices = self._obstacles(layer, chosen, strip)
        blockers = []
        for ref in refs:
            tree = self.reference_obstructions[ref]
            blockers.extend((ref, tree.geometries[j]) for j in tree.query(strip, predicate="intersects"))
        if len(indices) and detail is None:
            # On dense boards most candidates are already blocked by a trace
            # centreline or the centre of an obstacle. Both endpoints being
            # strictly inside the lateral limits proves the full chord is inside.
            chords = self.chords[layer][indices]
            h = chords @ normal
            inside = ((h > below + TOL) & (h < above - TOL)).all(axis=1)
            x = chords[inside] @ d
            for u, v in x:
                start = max(lo, min(u, v))
                stop = min(hi, max(u, v))
                if start <= stop:
                    intervals.append((start, stop))
            if not open_runs():
                return None, "reference_obstructed" if blockers else "obstacle"
            intervals.clear()
        if not self.outline.covers(strip):
            exclude(strip.difference(self.outline), "board_edge")
        for idx in indices:
            exclude(self.obstructions[layer][1].geometries[idx].intersection(strip), "obstacle")
        for ref, item in blockers:
            exclude(item.intersection(strip), "reference_obstructed", ref)
        if not open_runs():
            return None, cause
        full = sh.union_all(
            [rect(lo - 0.1, hi + 0.1, h - width / 2 - TOL, h + width / 2 + TOL) for h, width in bounds]
        )
        core = sh.union_all(
            [rect(lo + pad, hi - pad, h - width / 2 + TOL, h + width / 2 - TOL) for h, width in bounds]
        )
        for state in ("saved", "refilled"):
            signal = self._metal(state, layer, "all_copper")
            exclude(signal.intersection(strip).difference(full), state + "_neighbour")
            if not signal.covers(core):
                exclude(core.difference(signal), state + "_missing_trace")
            if not open_runs():
                return None, cause
            for ref in refs:
                for feature in ("ground", "all_copper"):
                    metal = self._metal(state, ref, feature)
                    if not metal.covers(strip):
                        exclude(strip.difference(metal), state + "_reference_gap", ref)
                if not open_runs():
                    return None, cause
        for a, b in sorted(open_runs(), key=lambda x: x[0] - x[1]):
            # Verify the full clearance rectangle, including longitudinal padding.
            sub = rect(a - margin + TOL, b + margin - TOL)
            if not self.outline.covers(sub):
                continue
            links = self._ground("saved", refs, sub) & self._ground("refilled", refs, sub)
            if not links:
                cause = "unlinked_or_fragmented_reference"
                if detail is not None:
                    detail.clear()
                continue
            ports = [
                {
                    "uuid": t.uid,
                    "net": t.net,
                    "start_mm": np.round(a * d + h * normal, 9).tolist(),
                    "end_mm": np.round(b * d + h * normal, 9).tolist(),
                }
                for t, h in zip(group, heights, strict=True)
            ]
            return {
                "layer": layer,
                "reference_layers": refs,
                "reference_net": self.reference,
                "reference_via": None if len(refs) == 1 else min(links),
                "ports": ports,
                "length_mm": round(float(b - a), 9),
                "common_overlap_mm": round(float(hi - lo), 9),
                "excluded_ends_mm": [round(float(a - lo), 9), round(float(hi - b), 9)],
                "gap_mm": gap,
                **({"widths_mm": widths} if coupling else {"width_mm": w}),
                "guard_mm": round(margin - TOL, 9),
                "stackup": field.model_dump(),
            }, None
        return None, cause

    def search(
        self, *, minimum=2.0, nets=(), uuids=(), mode="both", layer=None, side_er=None, inset=None
    ):
        if (
            not math.isfinite(minimum)
            or (inset is not None and not 0 < inset <= 10000)
            or minimum < 0.1
            or mode not in {"both", "single", "pair", "coupling"}
            or (layer is not None and layer not in self.layers)
            or (nets and uuids)
            or any(not s.strip() for s in (*nets, *uuids))
            or len(nets) > 2
            or len(uuids) > 2
            or self.reference in nets
            or len(set(nets)) != len(nets)
            or len(set(uuids)) != len(uuids)
            or (side_er is not None and not (1 <= side_er <= 30 and layer in self.layers[1:-1]))
            or (mode != "both" and (uuids or nets) and (len(uuids or nets) == 1) != (mode == "single"))
        ):
            raise ValueError("Check search filters, minimum length, reference and side_er")
        found = []
        reasons = Counter()
        examples = []

        def rejection(group, reason, detail):
            reasons[reason] += 1
            if (nets or uuids) and len(examples) < 32:
                examples.append(
                    {
                        "layer": group[0].layer,
                        "reason": reason,
                        "uuids": [t.uid for t in group],
                        "nets": [t.net for t in group],
                        **(detail or {}),
                    }
                )

        for selected in [layer] if layer else self.layers:
            choices = self.candidates(selected, minimum, nets, uuids, mode)
            try:
                refs, field = self._stack(selected, side_er)
            except UnsupportedBoard as exc:
                for group in choices:
                    rejection(group, exc.code, None)
                continue
            for group in choices:
                detail = {} if (nets or uuids) and len(examples) < 32 else None
                part, reason = self.select(
                    group, refs, field, minimum, inset, detail, coupling=mode == "coupling"
                )
                if part is not None:
                    found.append(part)
                else:
                    rejection(group, reason, detail)
        found.sort(key=lambda x: (-x["length_mm"], [p["uuid"] for p in x["ports"]]))
        if not found and not reasons:
            reasons["no_matching_straight_tracks"] = 1
        return found, dict(reasons), examples


def explicit_request(row, stop_hz):
    return {
        **BASE,
        "name": "KiCad local window " + "+".join(p["uuid"] for p in row["ports"]),
        "stackup": row["stackup"],
        "segments": [{k: row[k] for k in ("width_mm", "length_mm", "gap_mm")}],
        "sweep": {"stop_hz": stop_hz, "points": 101},
    }


def _native_messages(raw):
    messages = raw.get("native_messages", [])
    if not isinstance(messages, list) or any(not isinstance(v, str) or not v.strip() for v in messages):
        raise ValueError("Invalid KiCad diagnostics")
    for text in messages:
        # Only a known font fallback, with no text on any copper layer or the
        # outline, can be kept as an informational note for a geometry study.
        if raw.get("has_physical_text") is not False or not re.fullmatch(
            r"Font '[^\r\n]+' not found; substituting '[^\r\n]+'\.", text
        ):
            raise ValueError("Unresolved KiCad diagnostic: " + text)
    return messages


def _coupling_window(row, stop_hz):
    from pcbphys.coupling import solve as coupled

    task = {
        "format": "pcbphys.coupling/1",
        "name": "KiCad coupling " + "+".join(p["uuid"] for p in row["ports"]),
        "stackup": row["stackup"],
        "sections": [{"kind": "pair", **{k: row[k] for k in ("length_mm", "widths_mm", "gap_mm")}}],
    }
    if stop_hz is not None:
        task.update(reference_ohm=50.0, sweep={"stop_hz": stop_hz, "points": 101})
    result = coupled(task)
    return {
        **row,
        "task": task,
        "status": result["status"],
        "quality": result["quality"],
        "metrics": result["metrics"],
        "coupling_sha256": result["result_sha256"],
        "local_interval": result["intervals"][0] if result["intervals"] else None,
    }


def evaluate(raw, stack, files, *, limit=5, stop_hz=None, **options):
    messages = _native_messages(raw)
    coupling = options.get("mode") == "coupling"
    if coupling:
        from pcbphys.coupling import code_hash
    else:
        code_hash = si_code_hash
        if stop_hz is None:
            stop_hz = 1e9
    if not 1 <= limit <= 100 or (stop_hz is not None and not 0 < stop_hz <= 1e12):
        raise ValueError("Use 1 to 100 windows and a positive upper sweep frequency")
    index = WindowIndex(raw, stack)
    found, blocked, examples = index.search(**options)
    rows = []
    for row in found[:limit]:
        if coupling:
            rows.append(_coupling_window(row, stop_hz))
            continue
        task = explicit_request(row, stop_hz)
        result = solve(task)
        section = result["sections"][0] if result["status"] == "ok" else {}
        rows.append(
            {
                **row,
                "task": task,
                "status": result["status"],
                "quality": result["quality"],
                "metrics": result["metrics"] if result["status"] == "ok" else None,
                "z_quasistatic_ohm": section.get("z_quasistatic_ohm"),
                "differential_ohm": section.get("differential_ohm"),
                "si_sha256": result["result_sha256"],
            }
        )
    completed = sum(r["status"] == "ok" for r in rows)
    body = {
        "format": "pcbphys.native-coupling.result/1" if coupling else "pcbphys.native-windows.result/1",
        "scope": "Selected straight windows only. No whole-net score, DRC approval, via launch, loss or solder mask.",
        "hardware_validation": "not_established",
        "selection": "fixed_inset" if options.get("inset") is not None else "longest_clear_subwindow",
        "whole_route_evaluated": False,
        "input": {"reference": raw["reference"], "limit": limit, "stop_hz": stop_hz, **options},
        "provenance": {
            "files": files,
            "native": raw["native"],
            "native_messages": messages,
            "has_physical_text": raw.get("has_physical_text"),
            "code_sha256": code_hash(),
            "adapter_sha256": file_hash(Path(__file__)),
            "capture_sha256": file_hash(NATIVE),
        },
        "layers": raw["layers"],
        "stackup_sha256": stack["result_sha256"],
        "clearance": "Each side and end at least 5 x larger dielectric gap. Both saved and native in-memory refill must agree on admissibility.",
        "eligible": len(found),
        "blocked_candidates": blocked,
        "blocked_examples": examples,
        "evaluated": len(rows),
        "accepted": completed,
        "windows": rows,
        "status": "ok" if completed else "abstain",
    }
    return {**body, "result_sha256": digest(body)}


def run(board, python, reference, **kwargs):
    return evaluate(*capture(board, python, reference), **kwargs)


def task_lines(result):
    """Export only successful sections. Bind each line back to its local report."""
    lines = []
    for idx, row in enumerate(result["windows"], start=1):
        if row["status"] == "ok" and row["quality"]["passed"]:
            request = {"id": f"local-{result['result_sha256'][:16]}-{idx}", "task": row["task"]}
            lines.append(json.dumps(request, ensure_ascii=False, allow_nan=False, sort_keys=True) + "\n")
    return "".join(lines).encode("utf-8")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("board", type=Path)
    p.add_argument(
        "--kicad-python",
        required=True,
        type=Path,
        help="KiCad 10.0 Python executable with the pcbnew API",
    )
    p.add_argument("--reference", required=True)
    p.add_argument(
        "--mode",
        choices=["both", "pair", "single", "coupling"],
        default="both",
        help="coupling finds parallel pairs including unequal widths and computes intrinsic mutual terms",
    )
    p.add_argument("--layer")
    p.add_argument("--net", action="append", default=[])
    p.add_argument("--uuid", action="append", default=[])
    p.add_argument(
        "--side-er",
        type=float,
        help="For one specified internal layer with declared lateral permittivity",
    )
    p.add_argument("--min-length-mm", type=float, default=2.0)
    p.add_argument(
        "--inset-mm",
        type=float,
        help="Require the full common span less this amount at each end. Do not trim around obstacles.",
    )
    p.add_argument(
        "--stop-hz",
        type=float,
        help="Upper frequency for 50-ohm ports. Default 1 GHz in SI modes, no port waves in coupling mode.",
    )
    p.add_argument("--limit", type=int, default=5)
    p.add_argument("-o", type=Path)
    p.add_argument(
        "--tasks-out",
        type=Path,
        help="New .jsonl file for pcbphys.stream. Only accepted numerical windows are exported.",
    )
    opt = p.parse_args(argv)
    try:
        if opt.o and (opt.o.exists() or opt.o.suffix.lower() != ".json"):
            raise ValueError("Select a new .json output file")
        if opt.tasks_out and (opt.tasks_out.exists() or opt.tasks_out.suffix.lower() != ".jsonl"):
            raise ValueError("Select a new .jsonl file for local tasks")
        result = run(
            opt.board,
            opt.kicad_python,
            opt.reference,
            mode=opt.mode,
            layer=opt.layer,
            nets=opt.net,
            uuids=opt.uuid,
            minimum=opt.min_length_mm,
            inset=opt.inset_mm,
            side_er=opt.side_er,
            limit=opt.limit,
            stop_hz=opt.stop_hz,
        )
        content = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        if opt.o:
            opt.o.parent.mkdir(exist_ok=True, parents=True)
            with opt.o.open("x", encoding="utf8", newline="\n") as dst:
                dst.write(content)
        else:
            sys.stdout.buffer.write(content.encode("utf8"))
        if opt.tasks_out and result["accepted"]:
            opt.tasks_out.parent.mkdir(exist_ok=True, parents=True)
            with opt.tasks_out.open("xb") as dst:
                dst.write(task_lines(result))
        return 0 if result["status"] == "ok" else 3
    except (
        ArithmeticError,
        ValueError,
        OSError,
        sh.errors.GEOSException,
        subprocess.SubprocessError,
    ) as exc:
        sys.stderr.buffer.write((json.dumps({"status": "invalid", "detail": str(exc)}) + "\n").encode())
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
