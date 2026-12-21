"""Local length-scale screens independent of the change in total power."""

from __future__ import annotations

import math

import numpy as np
import shapely as sh

from .discretize import Domain
from .geometry import EPS_MM, Board, barrel_axis


def _via_checks(board: Board) -> list[dict]:
    """Compare a chord's sagitta with nearby geometric separations.

    Refining an existing sheet mesh cannot change an inscribed hole polygon.
    Use the true radius to reject fictitious point samples in the chord slivers.
    """
    sides = board.job.settings.via_sides
    sag_fraction = 1 - math.cos(math.pi / sides)
    findings = []
    vias = {v.id: v for v in board.job.vias}
    for layer, s in board.sheets.items():
        if not s.rings:
            continue
        features = {**s.edges, **s.areas, **s.probes}
        labels = list(features)
        search = sh.STRtree([features[k][1] for k in labels])
        ids = list(s.rings)
        centers = [barrel_axis(vias[k]) for k in ids]
        radii = [vias[k].drill_mm / 2 + vias[k].plating_um / 1000 for k in ids]
        neighbors = sh.STRtree(centers)
        largest = max(radii)
        for i, (label, center, radius) in enumerate(zip(ids, centers, radii)):
            net = vias[label].net
            sag = radius * sag_fraction
            gap = s.landing_mm[label]
            feature = "copper_outline"
            for ix in search.query(center, predicate="dwithin", distance=radius + 100 * sag):
                key = labels[ix]
                other, shape = features[key]
                if other != net:
                    continue
                distance = float(center.distance(shape)) - radius
                if isinstance(shape, sh.Point) and distance < -EPS_MM:
                    raise ValueError(f"{key}: probe inside nominal barrel {label} on {layer}")
                # An area covering the rim is intentional and clipped during import.
                if EPS_MM < distance < gap:
                    gap, feature = distance, key
            if sag > 0.01 * gap:
                findings.append(_finding("via_polygon", layer, label, feature, sag, 0.01 * gap))
            for j in neighbors.query(
                center, predicate="dwithin", distance=(radius + largest) * (1 + 100 * sag_fraction)
            ):
                if j >= i or vias[ids[j]].net != net:
                    continue
                gap = center.distance(centers[j]) - radius - radii[j]
                combined = (radius + radii[j]) * sag_fraction
                if combined > 0.01 * gap:
                    findings.append(
                        _finding("via_pair_polygon", layer, label, ids[j], combined, 0.01 * gap)
                    )
    return findings


def _finding(kind, layer, entity, feature, actual, limit):
    return {
        "kind": kind,
        "layer": layer,
        "id": entity,
        "feature": feature,
        "size_mm": float(actual),
        "limit_mm": float(limit),
    }


def _uniform_edges(board: Board, d: Domain) -> list[dict]:
    contacts = [c for c in board.job.contacts if c.edge_mm and c.mode == "uniform"]
    if not contacts:
        return []
    # Including all incident elements catches coarse triangles at the two ends.
    elem = d.triangles
    xy = d.xy[elem]
    lengths = np.max(np.linalg.norm(xy - xy[:, [1, 2, 0]], axis=2), axis=1)
    nodal = np.zeros(len(d.xy))
    for col in elem.T:
        np.maximum.at(nodal, col, lengths)
    failed = []
    for c in contacts:
        local = nodal[d.boundary_segments[c.id]].max()
        width = board.sheets[c.layer].edges[c.id][1].length
        if local > width / 4 + EPS_MM:
            failed.append(_finding("uniform_edge", c.layer, c.id, "contact_length", local, width / 4))
    return failed


def _points(board: Board, d: Domain) -> list[dict]:
    points = {p.id: p for p in board.job.probes if p.at_mm}
    findings = []
    used = {k for obs in board.job.observations for k in (obs.positive, obs.negative)}
    for obs in board.job.observations:
        a, b = points.get(obs.positive), points.get(obs.negative)
        if a is None or b is None or a.layer != b.layer or a.net != b.net:
            continue
        gap = math.dist(a.at_mm, b.at_mm)
        local = max(d.probe_edge_mm[a.id], d.probe_edge_mm[b.id])
        if EPS_MM < gap < local - EPS_MM:
            findings.append(_finding("probe_pair", a.layer, obs.id, "point_spacing", local, gap))
    # A pair can be widely separated yet both lie close to a discontinuity in
    # boundary loading. Local element size must resolve the distance to it.
    for p in points.values():
        if p.id not in used:
            continue
        local = d.probe_edge_mm[p.id]
        for label, (net, line) in board.sheets[p.layer].edges.items():
            if net != p.net:
                continue
            dist = min(math.dist(p.at_mm, line.coords[k]) for k in (0, -1))
            if dist < local - EPS_MM:
                findings.append(_finding("probe_edge_end", p.layer, p.id, label, local, dist))
    return findings


def resolution_screen(board: Board, d: Domain, flux: dict) -> dict:
    """Report conservative geometric heuristics, never an error certificate."""
    findings = _via_checks(board)
    # A globally affine P1 field has no unresolved in-plane gradient
    # variation. Avoid flagging an exact uniform strip just for its size.
    if flux["max"] > 1e-20:
        findings.extend(_uniform_edges(board, d))
        findings.extend(_points(board, d))
    return {"passed": not findings, "findings": findings}
