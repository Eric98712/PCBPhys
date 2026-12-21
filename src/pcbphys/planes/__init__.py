"""Read-only polygon plane-pair impedance and dominant peak sensitivity."""

from pathlib import Path

from ..contract import decode
from .analysis import Impedance, code_hash, impedance, solve
from .contract import schema_for, verify
from .overlap import overlap_regions, polygon_rings, port_region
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
    "overlap_regions",
    "polygon_rings",
    "port_region",
    "schema_for",
    "solve",
    "verify",
]
