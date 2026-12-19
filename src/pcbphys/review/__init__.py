"""Read-only review entry points and detached output helpers."""

from __future__ import annotations

import hashlib
import json
import os
import sys
import tempfile
from functools import lru_cache
from pathlib import Path


@lru_cache(maxsize=1)
def code_hash():
    """Identify this review interface separately from the SI/PI solver it calls."""
    sha = hashlib.sha256()
    for path in sorted(Path(__file__).parent.glob("*.py")):
        sha.update(path.name.encode())
        sha.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return sha.hexdigest()


def check_outputs(*, inputs, out: Path | None, html: Path | None, protected: Path | None = None):
    """All outputs are sidecars. Reject aliases before creating either one."""
    targets = []
    for path, extension in ((out, ".json"), (html, ".html")):
        if path is None:
            continue
        if (
            path.suffix.lower() != extension
            or ":" in path.name
            or path.resolve().suffix.lower() != extension
            or any(p.suffix.lower() == ".eprj3" for p in path.resolve().parents)
        ):
            raise ValueError(f"Expected detached {extension} output")
        if path.is_symlink() or (path.exists() and (not path.is_file() or path.stat().st_nlink != 1)):
            raise ValueError(f"Output cannot be a link or directory: {path}")
        if protected is not None and path.resolve().is_relative_to(protected.resolve()):
            raise ValueError("Store reports outside the source EDA project directory")
        for source in [*inputs, *targets]:
            if path.resolve() == source.resolve() or (
                path.exists() and source.exists() and path.samefile(source)
            ):
                raise ValueError("Report files and source files must be distinct")
        targets.append(path)


def _save(path: Path, content: str):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", dir=path.parent, encoding="utf-8", newline="\n", delete=False
    ) as handle:
        name = handle.name
        try:
            handle.write(content)
        except BaseException:
            handle.close()
            Path(name).unlink(missing_ok=True)
            raise
    try:
        os.replace(name, path)
    finally:
        Path(name).unlink(missing_ok=True)


def emit(report: dict, out: Path | None, html: Path | None = None, renderer=None):
    text = json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if html is not None:
        _save(html, renderer(report))
    if out is not None:
        _save(out, text)
    elif hasattr(sys.stdout, "buffer") and not sys.stdout.isatty():
        sys.stdout.buffer.write(text.encode("utf-8"))
    else:
        sys.stdout.write(text)


def json_for_html(data):
    """Embed in a script[type=application/json] element, including untrusted board text."""
    text = json.dumps(data, allow_nan=False, ensure_ascii=False, separators=(",", ":"))
    return text.replace("&", "\\u0026").replace("<", "\\u003c").replace(">", "\\u003e")
