"""Content-addressed board inputs and accepted line windows, scoped to one host.

No cache entry identifies a file by name or mtime. Each edited snapshot still
goes through net resolution, geometric checks and extraction in file order.
Only the lexing of equal records and the construction of equal planar fills
can be skipped before the full-board checks have passed.
"""

from __future__ import annotations

import ctypes as ct
from collections import OrderedDict
from copy import deepcopy
from hashlib import sha256
from threading import RLock

import sexpdata

from ._native import PTR, SIZE, bind
from .contract import digest


class _Bounded:
    """Limit both entry count and an estimate of retained decoded storage."""

    def __init__(self, maximum, byte_limit):
        self.maximum = maximum
        self.budget = byte_limit
        self.items = OrderedDict()
        self.clear()

    def clear(self):
        self.items.clear()
        self.hits = self.misses = self.used = self.evictions = 0

    def lookup(self, key):
        record = self.items.get(key)
        if record is None:
            self.misses += 1
            return None
        self.hits += 1
        self.items.move_to_end(key)
        return record[0]

    def save(self, key, value, weight):
        if weight > self.budget or key in self.items:
            return
        while len(self.items) >= self.maximum or self.used + weight > self.budget:
            self.used -= self.items.popitem(last=False)[1][1]
            self.evictions += 1
        self.items[key] = value, weight
        self.used += weight

    def stats(self):
        return {
            "hits": self.hits,
            "misses": self.misses,
            "currsize": len(self.items),
            "maxsize": self.maximum,
            "estimated_bytes": self.used,
            "budget": self.budget,
            "evictions": self.evictions,
        }


def _parse(data):
    return sexpdata.parse(data.decode("utf-8"), nil=None, true=None)


def _clone(row):
    # The fast grammar admits only lists and immutable atom values. Even
    # identical repeated records must have independently mutable containers.
    return [_clone(x) if isinstance(x, list) else x for x in row]


class GeometryCache:
    def __init__(self, core):
        self._index = bind(core.lib, "kicad_records", [ct.c_char_p, SIZE, PTR, SIZE, ct.POINTER(SIZE)])
        self._lock = RLock()
        self._records = _Bounded(8192, 16 << 20)
        self._windows = _Bounded(32, 8 << 20)
        self._fills = _Bounded(256, 8 << 20)
        self._atoms = _Bounded(8192, 8 << 20)
        self._tables = {
            "kicad_records": self._records,
            "windows": self._windows,
            "fills": self._fills,
            "jlceda_records": self._atoms,
        }

    def stats(self):
        with self._lock:
            return {key: cache.stats() for key, cache in self._tables.items()}

    def clear(self):
        with self._lock:
            for cache in self._tables.values():
                cache.clear()

    def parse(self, raw):
        data = raw.removeprefix(b"\xef\xbb\xbf")
        count = SIZE()
        if self._index(data, len(data), None, 0, count):
            return _parse(data)
        spans = (SIZE * (2 * count.value))()
        if self._index(data, len(data), spans, count.value, count):
            return _parse(data)
        with self._lock:
            rows = []
            missing = []
            for i in range(0, len(spans), 2):
                key = data[spans[i] : spans[i + 1]]
                value = self._records.lookup(key)
                if value is None:
                    missing.append((len(rows), key))
                rows.append(value)
            if missing:
                # One parser invocation for all misses. Never publish an
                # unparsed record, even if a later one is malformed.
                parsed = _parse(b" ".join(key for _, key in missing))
                if len(parsed) != len(missing) or not all(type(row) is list for row in parsed):
                    return _parse(data)
                for (i, key), row in zip(missing, parsed, strict=True):
                    rows[i] = row
                    self._records.save(key, row, 256 + 24 * len(key))
            return [[sexpdata.Symbol("kicad_pcb"), *(_clone(row) for row in rows)]]

    def atom(self, key, decode):
        # Parse each revision once. The caller still arbitrates every
        # ticket and document identity, including conflicts and deletions.
        with self._lock:
            cached = self._atoms.lookup(key)
            if cached is None:
                cached = decode(key)
                self._atoms.save(key, cached, 512 + 12 * len(key))
            return deepcopy(cached)

    def fill(self, points, build):
        key = tuple(map(tuple, points))
        with self._lock:
            value = self._fills.lookup(key)
            if value is None:
                value = build(points)
                self._fills.save(key, value, 512 + 224 * len(key))
            return value  # immutable Shapely geometry

    def window(self, kind, job, file, extract):
        inputs = job.model_dump(include={"kicad", "stackup", "loss"})
        board = sha256(file.read_bytes()).hexdigest()
        key = kind, board, digest(inputs)
        with self._lock:
            saved = self._windows.lookup(key)
            if saved is not None:
                return deepcopy(saved)
            value = extract()
            info = value.provenance if kind == "si" else value[2]
            if info["board_sha256"] != board or sha256(file.read_bytes()).hexdigest() != board:
                from .si.board import UnsupportedBoard

                raise UnsupportedBoard(
                    "board_changed", "KiCad source changed during geometry extraction"
                )
            self._windows.save(key, deepcopy(value), 4096 + 3 * len(str(value)))
            return value
