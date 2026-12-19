"""Read-only steady thermal and electrothermal board assessment."""

from pathlib import Path

from .analysis import code_hash, solve
from .contract import schema_for, site_temperatures, verify
from .schema import ThermalTask, load_task

__all__ = [
    "ThermalTask",
    "code_hash",
    "load_task",
    "schema_for",
    "site_temperatures",
    "solve",
    "solve_file",
    "verify",
]


def solve_file(path: Path | str, **options):
    return solve(load_task(path), base_dir=Path(path).parent, **options)
