"""Two passive routes, expressed in physical path order from near to far."""

from __future__ import annotations

from typing import Annotated, Literal, Self

from pydantic import ConfigDict, Field, model_validator

from ..schema import Name, Spec
from ..si.schema import BoardSource, Er, Length, Lossless, Resistance, Stackup, Sweep, Width

Widths = Annotated[list[Width], Field(min_length=2, max_length=2)]
Distance = Annotated[float, Field(ge=0, le=100_000)]


class Pair(Spec):
    """Both strips present throughout a common parallel run."""

    kind: Literal["pair"]
    length_mm: Length
    widths_mm: Widths
    gap_mm: Width = Field(description="Clear edge-to-edge gap, in mm")

    @property
    def lengths(self):
        return self.length_mm, self.length_mm


class Separate(Spec):
    """Two ideal isolated lines. Zero length is a through connection."""

    kind: Literal["separate"]
    lengths_mm: list[Distance] = Field(min_length=2, max_length=2)
    widths_mm: Widths

    @property
    def lengths(self):
        return tuple(self.lengths_mm)

    @model_validator(mode="after")
    def present(self) -> Self:
        if not any(self.lengths) or any(0 < x < 1e-5 for x in self.lengths):
            raise ValueError("At least one lead is required. Use 0 for a through or at least 1e-5 mm")
        return self


Piece = Annotated[Pair | Separate, Field(discriminator="kind")]


class Controls(Spec):
    resolution: int = Field(default=12, ge=8, le=32, multiple_of=2)
    extent_h: float = Field(default=96.0, ge=12, le=96)
    matrix_rtol: float = Field(default=0.015, gt=0, le=0.05)
    scattering_atol: float = Field(default=0.01, gt=0, le=0.03)
    coupling_atol: float = Field(default=0.001, gt=0, le=0.01)


class Coating(Spec):
    """Uniform film on the substrate and a rectangular cap on each surface strip."""

    model: Literal["rectangular_conformal"]
    thickness_mm: Width
    er: Er
    source: Name = Field(description="Material record or an explicit scenario label")


class TwoNets(BoardSource):
    nets: list[Name] = Field(min_length=2, max_length=2, description="Drive line first")


def check_pieces(pieces, stack):
    if not (1 <= len(pieces) <= 128) or not any(isinstance(s, Pair) for s in pieces):
        raise ValueError("Expected 1–128 sections including at least one parallel interval")
    for i, part in enumerate(pieces):
        dims = [w for w, length in zip(part.widths_mm, part.lengths, strict=True) if length]
        if isinstance(part, Pair):
            dims.append(part.gap_mm)
        if not all(0.03 <= value / stack.min_height <= 30 for value in dims):
            raise ValueError(f"Section {i}: width and gap ratios to minimum height must be in [0.03,30]")


class CouplingTask(Spec):
    format: Literal["pcbphys.coupling/1"]
    name: Name
    stackup: Stackup | Literal["from_board"]
    kicad: TwoNets | None = None
    sections: list[Piece] | None = Field(default=None, min_length=1, max_length=128)
    loss: Lossless = Field(default_factory=lambda: Lossless(model="lossless"))
    coating: Coating | None = None
    reference_ohm: Resistance | None = None
    sweep: Sweep | None = None
    settings: Controls = Field(default_factory=Controls)

    @model_validator(mode="after")
    def valid_sources(self) -> Self:
        if (self.reference_ohm is None) != (self.sweep is None):
            raise ValueError(
                "For matched-port waves, supply both reference_ohm and sweep. Omit both for intrinsic coupling"
            )
        if self.stackup == "from_board":
            if self.kicad is None or self.sections is not None:
                raise ValueError("from_board needs one KiCad source and no explicit sections")
        else:
            if self.kicad is not None or not self.sections:
                raise ValueError("Explicit stackup needs explicit sections and no KiCad source")
            check_pieces(self.sections, self.stackup)
        return self

    model_config = ConfigDict(
        json_schema_extra={
            "if": {
                "anyOf": [
                    {"required": ["sweep"], "properties": {"sweep": {"type": "object"}}},
                    {"required": ["reference_ohm"], "properties": {"reference_ohm": {"type": "number"}}},
                ]
            },
            "then": {
                "required": ["sweep", "reference_ohm"],
                "properties": {"sweep": {"type": "object"}, "reference_ohm": {"type": "number"}},
            },
            "oneOf": [
                {
                    "required": ["kicad"],
                    "properties": {
                        "kicad": {"type": "object"},
                        "sections": {"type": "null"},
                        "stackup": {"const": "from_board"},
                    },
                },
                {
                    "required": ["sections"],
                    "properties": {
                        "kicad": {"type": "null"},
                        "stackup": {"type": "object"},
                        "sections": {
                            "type": "array",
                            "contains": {
                                "type": "object",
                                "required": ["kind"],
                                "properties": {"kind": {"const": "pair"}},
                            },
                        },
                    },
                },
            ],
        }
    )
