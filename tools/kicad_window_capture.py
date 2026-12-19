"""Read-only KiCad 10 geometry snapshot. Run by line_windows with KiCad's Python.

The native API is used for resolved complex pads, arcs and board outlines.
No other code in the distribution needs to import pcbnew. The snapshot is
transient and never included in the release or printed by the parent process.
"""

from __future__ import annotations

import argparse
import json
from hashlib import sha256
from pathlib import Path

import pcbnew as p
import wx


class NativeLog(wx.Log):
    """Route KiCad diagnostics to the snapshot, never to an interactive log dialog."""

    def __init__(self):
        super().__init__()
        self.messages = set()
        self.errors = set()

    def DoLogRecord(self, level, msg, info):
        # Do not preserve wx timestamps, process IDs, debug or image-loader info.
        if level <= wx.LOG_Warning:
            self.errors.add(str(msg))
        elif level == wx.LOG_Message:
            self.messages.add(str(msg))


def xy(point):
    return [int(point.x), int(point.y)]


def box(item):
    b = item.GetBoundingBox()
    return [b.GetX(), b.GetY(), b.GetRight(), b.GetBottom()]


def chain(loop):
    if loop.ArcCount() or loop.PointCount() < 3:
        raise ValueError("Native contour was not tessellated into a polygon")
    return [xy(loop.GetPoint(i)) for i in range(loop.PointCount())]


def contours(shape):
    return [
        [chain(shape.COutline(i)), *[chain(shape.CHole(i, j)) for j in range(shape.HoleCount(i))]]
        for i in range(shape.OutlineCount())
    ]


def regions(board, layers, reference):
    data = {}
    zones = list(board.Zones())
    for footprint in board.GetFootprints():
        zones.extend(footprint.Zones())
    for layer in layers:
        ground = []
        for z in zones:
            if z.GetIsRuleArea() or not z.IsOnLayer(layer) or z.GetNetname() != reference:
                continue
            if z.HasFilledPolysForLayer(layer):
                poly = p.SHAPE_POLY_SET(z.GetFilledPolysList(layer))
                poly.Unfracture()
                ground.extend(contours(poly))
        copper = p.SHAPE_POLY_SET()
        board.ConvertBrdLayerToPolygonalContours(layer, copper)
        copper.Simplify()
        data[p.LayerName(layer)] = {"ground": ground, "all_copper": contours(copper)}
    return data


def read(path, reference):
    if p.GetMajorMinorVersion() != "10.0" or p.FromMM(1) != 1000000:
        raise ValueError("The native window adapter is qualified for KiCad 10.0 with nm coordinates")
    original = sha256(path.read_bytes()).hexdigest()
    board = p.LoadBoard(str(path))
    layers = list(board.GetEnabledLayers().CuStack())
    outers = layers[0], layers[-1]
    if not board.GetDesignSettings().m_HasStackup:
        raise ValueError("The board has no saved stackup")
    if not board.BuildConnectivity():
        raise ValueError("KiCad was unable to build connectivity")
    outline = p.SHAPE_POLY_SET()
    if not board.GetBoardPolygonOutlines(outline, False, None, False, True):
        raise ValueError("Closed, non-inferred board outline required")
    tracks = []
    blocked = []
    returns = []
    for t in board.GetTracks():
        if t.GetClass() == "PCB_TRACK" and t.GetNetname():
            tracks.append(
                {
                    "uuid": t.m_Uuid.AsString(),
                    "net": t.GetNetname(),
                    "layer": p.LayerName(t.GetLayer()),
                    "a": xy(t.GetStart()),
                    "b": xy(t.GetEnd()),
                    "width": int(t.GetWidth()),
                }
            )
        elif t.GetClass() == "PCB_VIA":
            blocked.append([None, box(t)])
            if (
                t.GetNetname() == reference
                and t.GetViaType() == p.VIATYPE_THROUGH
                and (t.GetPrimaryDrillStartLayer(), t.GetPrimaryDrillEndLayer()) == outers
                and not t.GetRemoveUnconnected()
                and t.GetBackdrillMode() == p.BACKDRILL_MODE_NO_BACKDRILL
                and t.GetFrontPostMachiningMode()
                == t.GetBackPostMachiningMode()
                == p.PAD_DRILL_POST_MACHINING_MODE_NOT_POST_MACHINED
                and t.GetSecondaryDrillSize() is None
                and t.GetTertiaryDrillSize() is None
            ):
                widths = [t.GetWidth(i) for i in layers]
                if min(widths) > t.GetDrillValue() > 0:
                    returns.append(
                        {
                            "uuid": t.m_Uuid.AsString(),
                            "xy": xy(t.GetPosition()),
                            "radius": max(widths) / 2,
                        }
                    )
        else:
            blocked.append([None, box(t)])
    for pad in board.GetPads():
        drill = pad.GetDrillSize()
        if drill.x or drill.y:
            blocked.append([None, box(pad)])
        else:
            for i in layers:
                if pad.IsOnLayer(i):
                    blocked.append([p.LayerName(i), box(pad)])
    graphics = [
        *board.GetDrawings(),
        *(item for fp in board.GetFootprints() for item in fp.GraphicalItems()),
    ]
    for obj in graphics:
        for i in layers:
            if obj.IsOnLayer(i):
                blocked.append([p.LayerName(i), box(obj)])
    # A substituted font may change copper or the board edge. Include fields
    # and tables as well as ordinary standalone and footprint text.
    has_physical_text = any(
        obj.GetLayer() in (*layers, p.Edge_Cuts)
        and (hasattr(obj, "GetText") or obj.GetClass() in ("PCB_TABLE", "PCB_TEXTBOX"))
        for obj in [*graphics, *(field for fp in board.GetFootprints() for field in fp.GetFields())]
    )
    if len({t["uuid"] for t in tracks}) != len(tracks):
        raise ValueError("Duplicate native trace identifiers")
    saved = regions(board, layers, reference)
    # Work only on the ephemeral in-memory board, retaining the saved geometry too.
    if not p.ZONE_FILLER(board).Fill(board.Zones()):
        raise ValueError("The native in-memory refill failed")
    filled = regions(board, layers, reference)
    if original != sha256(path.read_bytes()).hexdigest():
        raise ValueError("Board changed during native read")
    return {
        "format": "pcbphys.native-window/1",
        "board_sha256": original,
        "native": p.GetBuildVersion(),
        "has_physical_text": has_physical_text,
        "layers": [p.LayerName(i) for i in layers],
        "thickness_nm": int(board.GetDesignSettings().GetBoardThickness()),
        "arc_error_nm": int(board.GetDesignSettings().m_MaxError),
        "outline": contours(outline),
        "reference": reference,
        "tracks": tracks,
        "blocked": blocked,
        "returns": returns,
        "saved": saved,
        "refilled": filled,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("board", type=Path)
    parser.add_argument("reference")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    journal = NativeLog()
    previous = wx.Log.SetActiveTarget(journal)
    data = read(args.board.resolve(strict=True), args.reference)
    wx.Log.FlushActive()
    if journal.errors:
        raise ValueError("KiCad diagnostic: " + " / ".join(sorted(journal.errors)))
    data["native_messages"] = sorted(journal.messages)
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, separators=(",", ":"), allow_nan=False)
