"""PRBS7 eyes for passive, matched single-ended or symmetric differential channels."""

from __future__ import annotations

from pathlib import Path

from .analysis import solve
from .report import render_html
from .schema import EyeTask, Route, load_task, schema_for

__all__ = ["EyeTask", "Route", "load_task", "render_html", "schema_for", "solve", "solve_file"]


def solve_file(path: str | Path, *, include_waveform: bool = True, solver=None) -> dict:
    return solve(
        load_task(path), base_dir=Path(path).parent, include_waveform=include_waveform, solver=solver
    )
