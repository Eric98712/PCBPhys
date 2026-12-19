"""Read-only polygon plane-pair impedance and dominant peak sensitivity."""

from pathlib import Path

from ..contract import decode
from .analysis import Impedance, code_hash, impedance, solve
from .contract import schema_for, verify
from .schema import PlanesTask, PolygonTask


def load_task(path: str | Path) -> PlanesTask:
    return PlanesTask.model_validate(decode(Path(path).read_bytes()))


__all__ = [
    "Impedance",
    "PlanesTask",
    "PolygonTask",
    "code_hash",
    "impedance",
    "load_task",
    "schema_for",
    "solve",
    "verify",
]
