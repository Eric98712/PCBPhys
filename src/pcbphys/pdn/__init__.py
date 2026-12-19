"""Multiport small-signal assessment of a rectangular power/return plane pair."""

from pathlib import Path

from .analysis import solve
from .contract import schema_for, verify
from .html import render_html
from .network import Response, impedance
from .schema import PdnTask, load_task

__all__ = [
    "PdnTask",
    "Response",
    "impedance",
    "load_task",
    "render_html",
    "schema_for",
    "solve",
    "solve_file",
    "verify",
]


def solve_file(path: str | Path, **options):
    return solve(load_task(path), **options)
