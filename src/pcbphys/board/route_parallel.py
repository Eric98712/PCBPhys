"""Common, source-coordinate windows for differential and local four-port screens."""

from __future__ import annotations

from collections import Counter, defaultdict
from math import copysign

import shapely as sh

from ..jlceda.geometry import Exclusion
from . import route_coplanar
from .discovery import parallel_spans
from .route_reference import _range
from .route_windows import _clip, _gap, check_span


def _axis(run):
    return sh.LineString([run["start_mm"], run["end_mm"]])


def _corridor(run, p, neighbors):
    """Envelope of both strips, including the space between them and any width asymmetry."""
    original = _axis(run)
    (x0, y0), (x1, y1) = original.coords
    nx, ny = (y0 - y1) / original.length, (x1 - x0) / original.length
    a, b = (original.interpolate(d).coords[0] for d in (p["lo"], p["hi"]))

    def shifted(d):
        return sh.LineString([(x + nx * d, y + ny * d) for x, y in (a, b)])

    w, v = run["width_mm"], p["width_mm"]
    offset = p["shift"] / 2 + copysign(1, p["shift"]) * (v - w) / 4
    ids = set(run["line_ids"] + p["line_ids"])
    ignored = set()
    # Independent aggressor screens may omit other disjoint parallel signal
    # lines. Leave pads, contacts, nonparallel copper and all references intact.
    for other in neighbors:
        if (
            other["net"] != p["net"]
            and other["gap_mm"] > 0
            and other["hi"] > p["lo"]
            and other["lo"] < p["hi"]
            and abs(other["shift"] - p["shift"]) > (v + other["width_mm"]) / 2 + 1e-9
        ):
            ids.update(other["line_ids"])
            ignored.add(other["net"])
    envelope = {"layer": run["layer"], "width_mm": w + v + p["gap_mm"], "line_ids": ids}
    return shifted(0), shifted(p["shift"]), shifted(offset), envelope, sorted(ignored)


def _intervals(s, req, run, p, neighbors):
    a, b, middle, envelope, ignored = _corridor(run, p, neighbors)
    pair = bool(req.nets)
    minimum = req.min_window_mm or req.clearance_mm

    def row(lo, hi):
        item = {
            **_range(a, lo, hi),
            "run": run["id"],
            "layer": run["layer"],
            "line_ids": run["line_ids"],
            "width_mm": run["width_mm"],
            "gap_mm": p["gap_mm"],
        }
        item.pop("offset_mm")
        other = _range(b, lo, hi)
        item["mate" if pair else "aggressor"] = {
            "net": p["net"],
            "line_ids": p["line_ids"],
            "width_mm": p["width_mm"],
            "start_mm": other["start_mm"],
            "end_mm": other["end_mm"],
        }
        if pair:
            item["mate"]["run"] = p["run"]
        else:
            item["omitted_parallel_nets"] = ignored
        return item

    if p["gap_mm"] <= 0 or (pair and abs(run["width_mm"] - p["width_mm"]) > 1e-7):
        reason = "foreign_contact" if p["gap_mm"] <= 0 else "unequal_pair_widths"
        yield {**row(0, middle.length), "reasons": [reason]}, None
        return
    try:
        if s.is_kicad and not pair:
            s.layout.require({p["net"]})
        spans, obstacles = _clip(s, req, envelope, middle)
    except (ValueError, sh.errors.GEOSException) as exc:
        yield (
            {
                **row(0, middle.length),
                **getattr(exc, "marker", {}),
                "reasons": [getattr(exc, "reason", "geometry_overlay")],
            },
            None,
        )
        return
    cursor = 0.0
    for lo, hi in [*spans, (middle.length, middle.length)]:
        if lo > cursor:
            gap = _gap(middle, cursor, lo, obstacles)
            blocked = [obstacles[i] for i in gap["obstacles"]]
            yield (
                {
                    **row(cursor, lo),
                    "reasons": gap["reasons"],
                    "affected_layers": list(dict.fromkeys(o["layer"] for o in blocked)),
                    "blocking_ids": [o["object_id"] for o in blocked if "object_id" in o],
                },
                None,
            )
        cursor = hi
        if hi <= lo:
            continue
        part = row(lo, hi)
        if hi - lo < minimum:
            yield {**part, "reasons": ["short_window"]}, None
            continue
        try:
            local = _axis(_range(middle, lo, hi))
            cp = route_coplanar.section(envelope, lo, hi)
            field = check_span(s, req, envelope, local, coplanar=bool(cp))
            part.update(cp)
        except (ValueError, sh.errors.GEOSException) as exc:
            yield {**part, "reasons": [getattr(exc, "reason", "geometry_overlay")]}, None
        else:
            yield part, field


def _ambiguous(queue, axes):
    """Reject any remaining many-to-one overlap on either leg before counting coverage."""
    by_run = defaultdict(list)
    for i, (part, _) in enumerate(queue):
        for side in (part, part["mate"]):
            axis = axes[side["run"]]
            lo, hi = sorted(axis.project(sh.Point(side[k])) for k in ("start_mm", "end_mm"))
            by_run[side["run"]].append((lo, hi, i))
    rejected = set()
    for spans in by_run.values():
        end, previous = -1, None
        for lo, hi, i in sorted(spans):
            if lo < end - 1e-7:
                rejected.update((previous, i))
            if hi > end:
                end, previous = hi, i
    return rejected


def _continuations(traces):
    """A record split at a tap can belong to multiple runs. Never extend past such a split."""
    counts = Counter(uid for r in traces for uid in r["line_ids"])
    return {
        uid: r["line_ids"]
        for r in traces
        if all(counts[line] == 1 for line in r["line_ids"])
        for uid in r["line_ids"]
    }


def parallel_windows(s, req, runs, solve, mates=None, *, aggressor_net=None, aggressor_runs=()):
    """Prioritize closest gaps for a named aggressor, otherwise longest windows first."""
    excluded, queue, accepted = [], [], []
    by_id = None
    if mates is not None:
        by_id = defaultdict(list)
        for r in mates:
            for uid in r["line_ids"]:
                by_id[uid].append(r)
    continuous = _continuations(aggressor_runs)
    settings = req.pair or req.crosstalk
    count = 0
    for run in runs:
        victim = run.get("net", req.net)
        found = parallel_spans(s.layout, run, {victim, req.reference_net}, settings.max_gap_mm, by_id)
        count += len(found)
        if count > 16384:
            raise Exclusion("route_complexity", "Too many parallel candidates", at=run["start_mm"])
        for p in found:
            if aggressor_net is not None and p["net"] != aggressor_net:
                continue
            if continuous:
                # A collinear continuation just outside the overlap can otherwise
                # clip the window at an arbitrary CAD record boundary.
                ids = p["line_ids"]
                chain = continuous.get(ids[0])
                if chain and all(continuous.get(uid) is chain for uid in ids):
                    p["line_ids"] = chain
            for part, field in _intervals(s, req, run, p, () if req.nets else found):
                if not req.nets and "net" in run:
                    part["net"] = victim
                if field is None:
                    excluded.append(part)
                else:
                    queue.append((part, field))
    queue.sort(key=lambda x: (x[0]["gap_mm"] if aggressor_net else 0, -x[0]["length_mm"]))
    ambiguous = _ambiguous(queue, {r["id"]: _axis(r) for r in runs + mates}) if req.nets else set()
    used = 0
    for i, (part, field) in enumerate(queue):
        if i in ambiguous:
            excluded.append({**part, "reasons": ["ambiguous_pairing"]})
            continue
        if used >= req.max_windows:
            excluded.append({**part, "reasons": ["window_budget_exceeded"]})
            continue
        used += 1
        try:
            values = solve(req, field, part)
        except (ArithmeticError, ValueError) as exc:
            values = {"reasons": [getattr(exc, "code", "invalid_section")], "detail": str(exc)[:256]}
        if values.get("reasons"):
            excluded.append({**part, **values})
        else:
            accepted.append({"id": f"{'D' if req.nets else 'C'}{used}", **part, **values})
    return accepted, excluded
