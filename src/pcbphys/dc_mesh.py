"""Per-host reuse of immutable planar triangulations, never voltages or verdicts."""

from __future__ import annotations

from collections import OrderedDict
from hashlib import sha256
from threading import Lock

import numpy as np
import shapely as sh

from .contract import digest
from .elements import _subdivide
from .mesh import LayerMesh, MeshBudgetExceeded, mesh_layer


def _arrays(mesh):
    yield mesh.xy_mm
    yield mesh.triangles
    yield mesh.triangle_nets
    yield from mesh.region_triangles.values()


def _key(job, layer, sheet, edge, parent):
    """Use the actual post-drill copper and contact constraints, not filenames.

    A reused planar refinement must descend from the identical parent. A new
    base mesh with the same nominal edge as a bisected mesh need not coincide.
    Probe weights, contact resistances, material parameters and excitations
    are evaluated afresh after looking up the purely geometric triangulation.
    """
    state = sha256()

    def feed(data):
        state.update(len(data).to_bytes(8, "little"))
        state.update(data)

    def metadata(value):
        feed(bytes.fromhex(digest(value)))

    metadata((layer.id, layer.z_mm, layer.thickness_um, edge, job.settings.via_sides))
    metadata([(c.id, c.mode) for c in job.contacts if c.layer == layer.id])
    metadata([v.model_dump(exclude={"material"}) for v in job.vias if v.id in sheet.rings])
    for items in (sheet.copper, sheet.areas, sheet.edges, sheet.rings):
        metadata(len(items))
        for key in sorted(items):
            net, geom = (key, items[key]) if items is sheet.copper else items[key]
            metadata((key, net))
            feed(sh.to_wkb(geom, byte_order=1))
    metadata(parent is not None)
    if parent is not None:
        metadata(list(parent.region_triangles))
        for a in _arrays(parent):
            metadata((a.dtype.str, a.shape))
            feed(memoryview(np.ascontiguousarray(a)).cast("B"))
    return state.digest()


def _freeze(a):
    # Bytes-backed arrays cannot be made writable by flipping an ndarray flag.
    if a.dtype.hasobject:
        raise TypeError("Expected numeric or fixed-width mesh arrays")
    return np.frombuffer(a.tobytes(), dtype=a.dtype).reshape(a.shape)


def _copy(mesh, convert):
    return LayerMesh(
        convert(mesh.xy_mm),
        convert(mesh.triangles),
        convert(mesh.triangle_nets),
        {k: convert(a) for k, a in mesh.region_triangles.items()},
        mesh.required_nodes,
    )


class MeshCache:
    """Bounded, per-core LRU, keyed by layer and parent mesh contents."""

    def __init__(self, max_bytes=64 << 20, max_entries=128):
        self._lock = Lock()
        self._max_bytes = max_bytes
        self._max_entries = max_entries
        self._generation = 0
        self._entries = OrderedDict()
        self.clear()

    def clear(self):
        with self._lock:
            self._generation += 1
            self._entries.clear()
            self._hits = self._misses = self._evictions = self._oversized = self._bytes = 0

    def stats(self):
        with self._lock:
            return {
                "hits": self._hits,
                "misses": self._misses,
                "entries": len(self._entries),
                "evictions": self._evictions,
                "oversized": self._oversized,
                "bytes": self._bytes,
                "max_bytes": self._max_bytes,
                "max_entries": self._max_entries,
            }

    def get(self, job, layer, sheet, edge, limit, parent):
        key = _key(job, layer, sheet, edge, parent)
        with self._lock:
            generation = self._generation
            record = self._entries.get(key)
            if record is not None:
                mesh, _ = record
                # The remaining budget can shrink after a neighboring edit.
                if limit < mesh.required_nodes:
                    raise MeshBudgetExceeded(
                        "Mesh exceeds max_nodes. Increase max_edge_mm or the node budget"
                    )
                self._entries.move_to_end(key)
                self._hits += 1
                return _copy(mesh, np.ndarray.view)
            self._misses += 1
        if parent is None:
            mesh = mesh_layer(sheet.copper, sheet.areas, edge, max_nodes=limit)
        else:
            mesh = _subdivide(parent, limit)

        size = 512 + sum(a.nbytes + 128 for a in _arrays(mesh))
        size += sum(4 * len(name) + 128 for name in mesh.region_triangles)
        if size > self._max_bytes or self._max_entries <= 0:
            with self._lock:
                if generation == self._generation:
                    self._oversized += 1
            return mesh
        frozen = _copy(mesh, _freeze)
        with self._lock:
            # Concurrent readers may build the same key. A concurrent clear
            # must not resurrect an older snapshot.
            if generation == self._generation and key not in self._entries:
                while self._bytes + size > self._max_bytes or len(self._entries) >= self._max_entries:
                    _, (_, dropped) = self._entries.popitem(last=False)
                    self._bytes -= dropped
                    self._evictions += 1
                self._entries[key] = (frozen, size)
                self._bytes += size
        return mesh
