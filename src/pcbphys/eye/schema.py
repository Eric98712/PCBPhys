"""Input contract for matched NRZ channel eyes and optional source coordinates."""

from __future__ import annotations

from math import dist, isfinite
from pathlib import Path
from typing import Literal, Self

from pydantic import Field, model_validator

from ..contract import decode
from ..schema import Name, Point, Spec
from ..si.schema import SiTask


class Limits(Spec):
    """Absolute thresholds. The impedance error uses 2*R on a differential pair."""

    min_height_v: float | None = Field(default=None, gt=0)
    min_width_ui: float | None = Field(default=None, gt=0, le=1)
    max_impedance_error_ohm: float | None = Field(default=None, gt=0)

    @model_validator(mode="after")
    def populated(self) -> Self:
        if all(value is None for value in self.model_dump().values()):
            raise ValueError("Supply at least one eye or impedance limit, or omit limits")
        return self


class EyeTask(Spec):
    format: Literal["pcbphys.eye/1"]
    name: Name
    channel: SiTask = Field(
        description="Matched passive SI model. edge.incident_v is the incident full swing in volts."
    )
    bitrate_bps: float = Field(ge=1, le=1e12, description="NRZ bit rate for the complete channel")
    reverse: bool = Field(
        default=False, description="Swap the assigned transmit and receive ends, preserving polarity."
    )
    samples_per_ui: Literal[64, 128, 256, 512, 1024, 2048, 4096] = Field(
        default=256, description="Minimum sampling density. Auto-increased for fast Gaussian edges."
    )
    limits: Limits | None = None

    @model_validator(mode="after")
    def matched_ports(self) -> Self:
        if self.channel.edge is None:
            raise ValueError("channel.edge is required. Specify rise_ps and incident_v")
        if self.channel.edge.window_ps is not None:
            raise ValueError("Periodic steady-state eyes have no channel.edge.window_ps")
        if self.channel.victim is not None:
            raise ValueError("Only matched terminations are supported. Remove channel.victim")
        return self

    @property
    def ui_ps(self) -> float:
        return 1e12 / self.bitrate_bps

    @property
    def mode(self) -> int:
        # A mirror pair is driven antisymmetrically. The odd mode is column 1.
        return self.channel.lines - 1

    @property
    def impedance_reference_ohm(self) -> float:
        return self.channel.reference_ohm * self.channel.lines


class Trace(Spec):
    start_mm: Point
    end_mm: Point
    uuid: Name


class Route(Spec):
    """Source attribution for explicit segments supplied by a separate design reader."""

    type: Literal["jlceda"]
    board_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    signal_layer: Name
    y_axis: Literal["up", "down"] = "up"
    net_names: list[Name] = Field(min_length=1, max_length=2)
    slices: list[list[Trace]] = Field(min_length=1, max_length=128)
    reference_net: Name | None = None
    reference_layers: list[Name] | None = Field(default=None, min_length=1, max_length=2)
    clearance_mm: float | None = Field(default=None, gt=0)
    warnings: list[str] = Field(default_factory=list)

    def check(self, channel: SiTask) -> None:
        """Never attach coordinates to a different trace, topology or port convention."""
        if channel.kicad is not None:
            raise ValueError("Cannot override the coordinates of a KiCad channel")
        if len(self.net_names) != channel.lines or len(set(self.net_names)) != channel.lines:
            raise ValueError("Expected one distinct signal name per conductor")
        if self.reference_net in self.net_names:
            raise ValueError("Signal and reference nets must be distinct")
        if self.reference_layers and (
            self.signal_layer in self.reference_layers
            or len(set(self.reference_layers)) != len(self.reference_layers)
        ):
            raise ValueError("Signal and reference layers must be distinct")
        if len(self.slices) != len(channel.segments) or any(
            len(row) != channel.lines for row in self.slices
        ):
            raise ValueError("Expected one route slice per section and one trace per conductor")
        eps = 1e-6  # mm, for rounded source coordinates only
        first = self.slices[0][0]
        length = dist(first.start_mm, first.end_mm)
        if not length or not isfinite(length):
            raise ValueError("Zero or nonfinite source length")
        dx, dy = [(b - a) / length for a, b in zip(first.start_mm, first.end_mm, strict=True)]
        for i, (row, section) in enumerate(zip(self.slices, channel.segments, strict=True)):
            for j, trace in enumerate(row):
                if i and dist(self.slices[i - 1][j].end_mm, trace.start_mm) > eps:
                    raise ValueError("Discontinuous source route")
                x, y = trace.start_mm
                expected = [x + dx * section.length_mm, y + dy * section.length_mm]
                if (
                    abs(dist(trace.start_mm, trace.end_mm) - section.length_mm) > eps
                    or dist(trace.end_mm, expected) > eps
                ):
                    raise ValueError("Source trace length or direction differs from the segment")
            if len(row) == 2:
                x, y = [b - a for a, b in zip(row[0].start_mm, row[1].start_mm, strict=True)]
                if (
                    abs(dx * x + dy * y) > eps
                    or abs(abs(dx * y - dy * x) - (section.width_mm + section.gap_mm)) > eps
                ):
                    raise ValueError("Source spacing or port planes differ from the pair model")


def load_task(path: str | Path) -> EyeTask:
    return EyeTask.model_validate(decode(Path(path).read_bytes()))


def schema_for(kind: str = "task") -> dict:
    if kind == "route":
        return Route.model_json_schema()
    if kind == "result":
        from .report import result_schema

        return result_schema()
    if kind != "task":
        raise ValueError("Expected task, route or result")
    schema = EyeTask.model_json_schema()
    defs = schema["$defs"]
    channel = defs["SiTask"]
    channel["required"].append("edge")
    channel["properties"]["edge"] = {"$ref": "#/$defs/Edge"}
    channel["properties"]["victim"] = {"type": "null"}
    channel["oneOf"] = [
        {"required": [field], "properties": {field: {"type": typ}, other: {"type": "null"}}}
        for field, typ, other in (("segments", "array", "kicad"), ("kicad", "object", "segments"))
    ]
    defs["Edge"]["properties"]["window_ps"] = {"type": "null"}
    defs["Limits"]["anyOf"] = [
        {"required": [key], "properties": {key: {"type": "number"}}}
        for key in defs["Limits"]["properties"]
    ]
    return schema
