"""Explicit modelling choices for a read-only EasyEDA Pro evaluation."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated, Literal, Self

from pydantic import Field, model_validator

from ..contract import decode
from ..eye.schema import Limits
from ..pdn.schema import Probe, Shunt
from ..pdn.schema import Settings as PdnSettings
from ..pdn.schema import Sweep as PdnSweep
from ..schema import Name, Spec
from ..si.schema import Broadband, Edge, Lossless, Resistance, Width
from ..si.schema import Settings as SiSettings
from .reader import COPPER

LayerId = Annotated[int, Field(ge=1, le=46)]


class EyeRequest(Spec):
    kind: Literal["eye"]
    nets: list[Name] = Field(min_length=1, max_length=2)
    signal_layer: LayerId
    reference_net: Name
    clearance_mm: Width
    reverse: bool = Field(default=False, description="Swap excitation/receiver along the straight axis")
    reference_ohm: Resistance
    bitrate_bps: float = Field(ge=1, le=1e12)
    loss: Annotated[Lossless | Broadband, Field(discriminator="model")]
    edge: Edge
    limits: Limits | None = None
    settings: SiSettings = Field(default_factory=SiSettings)
    samples_per_ui: Literal[64, 128, 256, 512, 1024, 2048, 4096] = 256

    @model_validator(mode="after")
    def topology(self) -> Self:
        if len(set(self.nets + [self.reference_net])) != len(self.nets) + 1:
            raise ValueError("Select distinct nets")
        if self.signal_layer not in COPPER:
            raise ValueError("Select a signal copper layer")
        if self.edge.window_ps is not None:
            raise ValueError("A periodic eye does not use a transient end time")
        return self


class Anchor(Spec):
    id: Name
    pad_id: Name = Field(
        description="PCB-level rectangular surface PAD identifier, projected onto both planes"
    )


class PlaneRequest(Spec):
    kind: Literal["pdn"]
    power_layer: LayerId
    return_layer: LayerId
    power_net: Name
    return_net: Name
    rho_ohm_m: float = Field(ge=1e-10, le=1e-5)
    ports: list[Anchor] = Field(min_length=1, max_length=16)
    shunts: list[Shunt] = Field(max_length=128)
    probes: list[Probe] = Field(min_length=1, max_length=32)
    sweep: PdnSweep
    settings: PdnSettings = Field(default_factory=PdnSettings)

    @model_validator(mode="after")
    def topology(self) -> Self:
        if (
            {self.power_layer, self.return_layer} - COPPER
            or self.power_layer == self.return_layer
            or self.power_net == self.return_net
        ):
            raise ValueError("Select different power and return copper layers and nets")
        if len({p.pad_id for p in self.ports}) != len(self.ports):
            raise ValueError("Duplicate pad anchors")
        return self


class JlcTask(Spec):
    format: Literal["pcbphys.jlceda/1"]
    name: Name
    project: Name
    pcb: Name | None = None
    thickness_unit: Literal["0.1mm", "mil"] = Field(
        description="Confirm the generator's LAYER_PHYS convention. All other lengths in PCB records are mil."
    )
    source: Name = Field(description="Stackup, orientation and model provenance")
    analysis: Annotated[EyeRequest | PlaneRequest, Field(discriminator="kind")]


def load_task(path: str | Path) -> JlcTask:
    return JlcTask.model_validate(decode(Path(path).read_bytes()))
