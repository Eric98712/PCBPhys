"""Explicit load hypotheses for one uncertain passive receiver."""

from __future__ import annotations

from typing import Annotated, Literal, Self

from pydantic import Field, model_validator

from ..schema import Name, Spec

R = Annotated[float, Field(ge=0.1, le=1e12)]
C = Annotated[float, Field(ge=0, le=1e6)]


class FixedShunt(Spec):
    r_ohm: R
    c_pf: C


class CapRange(Spec):
    kind: Literal["parallel_rc"]
    r_ohm: R | None = Field(
        description="Fixed parallel resistance. Explicit null means no resistive branch."
    )
    min_pf: C
    max_pf: C

    @model_validator(mode="after")
    def order(self) -> Self:
        if self.min_pf > self.max_pf:
            raise ValueError("Receiver capacitance interval is reversed")
        return self


class Passive(Spec):
    kind: Literal["passive_disk"]
    max_reflection: float = Field(
        ge=0, le=1, description="Radius about zero, at the task's real reference impedance"
    )


class LoadCase(Spec):
    format: Literal["pcbphys.loads/1"]
    source: Name = Field(description="Provenance or explicit hypothesis for these terminations")
    source_ohm: R = Field(description="Thevenin series resistance on near1, open-circuit voltage 1 V")
    far1: FixedShunt
    receiver: Literal["near2", "far2"]
    other_victim: FixedShunt = Field(description="Shunt at the other end of line 2")
    unknown: Annotated[CapRange | Passive, Field(discriminator="kind")]
    max_change_v_per_v: float = Field(
        gt=0, le=0.05, description="Numerical perturbation screen, not a hardware tolerance"
    )
