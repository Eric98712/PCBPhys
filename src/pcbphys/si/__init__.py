"""Single-ended and symmetric pair quasi-TEM analysis with explicit reference planes."""

from __future__ import annotations

from pathlib import Path


def solve(task, *, base_dir: str | Path = ".") -> dict:
    """Return the versioned report for an explicit task or SiTask."""
    from .analysis import solve as run

    return run(task, base_dir=base_dir)


def solve_file(path: str | Path) -> dict:
    """Read a strict UTF-8 JSON task, resolving any board relative to its directory."""
    from .schema import load_task

    return solve(load_task(path), base_dir=Path(path).parent)
