"""Single-ended Touchstone 1.x. Explicit reference, four rows per frequency.

Each row holds 4 complex entries in ordinary receiver-by-drive order. A 4-port
file must not use the special Touchstone two-port transpose convention.
"""

from __future__ import annotations

import re
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..coupling.solve import PORTS

SCALES = {"HZ": 1.0, "KHZ": 1e3, "MHZ": 1e6, "GHZ": 1e9}
NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?")
MAX_BYTES = 32 * 1024 * 1024
MAX_POINTS = 65536


def _numbers(tokens):
    if any(NUMBER.fullmatch(s) is None for s in tokens):
        raise ValueError("Expected decimal Touchstone values")
    return [float(s) for s in tokens]


def _header(tokens):
    if (
        len(tokens) != 6
        or tokens[1] not in SCALES
        or tokens[2] != "S"
        or tokens[3] not in {"RI", "MA", "DB"}
        or tokens[4] != "R"
    ):
        raise ValueError("Expected a single explicit # unit S RI/MA/DB R resistance option line")
    z = _numbers(tokens[-1:])[0]
    if not 0.1 <= z <= 1e5:
        raise ValueError("Invalid real reference impedance")
    return SCALES[tokens[1]], tokens[3], z


def _decode(data, encoding):
    a, b = data[..., 0], data[..., 1]
    if encoding == "RI":
        return a + 1j * b
    if encoding == "DB":
        if a.max() > 120 or a.min() < -6000:
            raise ValueError("Invalid dB amplitude")
        a = np.power(10.0, a / 20)
    if np.any(a < 0) or abs(b).max() > 1e9:
        raise ValueError("Invalid linear amplitude or phase")
    return a * np.exp(1j * np.deg2rad(b))


def read_s4p(folder, capture, provenance):
    """Check a manifest entry and return canonical frequencies, matrix and real reference."""
    root = Path(folder).resolve(strict=True)
    path = (root / capture.path).resolve(strict=True)
    if not path.is_relative_to(root) or not path.is_file() or path.suffix.lower() != ".s4p":
        raise ValueError("Use a local .s4p file inside the capture directory")
    with path.open("rb") as handle:
        raw = handle.read(MAX_BYTES + 1)
    if len(raw) > MAX_BYTES:
        raise ValueError("Four-port input exceeds 32 MiB")
    if sha256(raw).hexdigest() != capture.sha256:
        raise ValueError("Four-port capture hash mismatch")
    option = None
    frequencies = []
    rows = []
    for line in raw.decode("utf-8-sig").splitlines():
        body, _, comment = line.partition("!")
        label = comment.strip().lower()
        if any(item in label for item in ("port impedance", "mixed-mode", "mixed mode", "mixed_mode")):
            raise ValueError("Use common real references and single-ended ports")
        if label.startswith("ports:"):
            labels = [v.strip() for v in label.split(":", 1)[1].split(",")]
            if sorted(labels) == sorted(PORTS) and labels != capture.port_order:
                raise ValueError("Embedded port convention differs from manifest")
        if label.startswith("pcbphys ") and provenance == "measured":
            raise ValueError("A PCBPhys numerical export cannot be declared measured")
        tokens = body.upper().split()
        if not tokens:
            continue
        if tokens[0] == "#" and option is None and not rows:
            option = _header(tokens)
            continue
        first = len(rows) % 4 == 0
        if option is None or len(tokens) != (9 if first else 8):
            raise ValueError("Expected four rows of four complex values per frequency")
        values = _numbers(tokens)
        if first:
            frequencies.append(values.pop(0) * option[0])
            if len(frequencies) > MAX_POINTS:
                raise ValueError("Too many four-port samples")
        rows.append(values)
    if not option or not rows or len(rows) % 4:
        raise ValueError("Empty or incomplete four-port data")
    f = np.asarray(frequencies)
    data = np.asarray(rows).reshape(-1, 4, 4, 2)
    if not np.isfinite(f).all() or not np.isfinite(data).all() or f[0] < 0 or not np.all(np.diff(f) > 0):
        raise ValueError("Require finite responses and increasing nonnegative frequencies")
    s = _decode(data, option[1])
    if not np.isfinite(s).all() or abs(s).max() > 1e6:
        raise ValueError("Invalid complex amplitude")
    order = [capture.port_order.index(k) for k in PORTS]
    return f, s[:, order, :][:, :, order], option[2]
