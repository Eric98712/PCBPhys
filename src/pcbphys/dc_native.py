"""C++17 P1 conductor bridge. All views are borrowed for one synchronous call."""

from __future__ import annotations

import ctypes as ct
from math import prod

import numpy as np

from .dc_mesh import MeshCache
from .mesh import MeshBudgetExceeded
from .system import Solution


def _members(names, dtype):
    return [(name, dtype) for name in names.split()]


class _Buffer(ct.Structure):
    _fields_ = [("data", ct.c_void_p), ("count", ct.c_size_t)]


class _Mesh(ct.Structure):
    _fields_ = [
        *_members("vertices faces materials", ct.c_size_t),
        *_members("triangles dof grad area sheet_s rho_ohm_m", ct.c_void_p),
    ]


class _Tap(ct.Structure):
    _fields_ = [("count", ct.c_size_t), ("dof", ct.c_void_p), ("weight", ct.c_void_p)]


class _Pair(ct.Structure):
    _fields_ = [
        ("positive", _Tap),
        ("negative", _Tap),
        ("kelvin_link", ct.c_int64),
        ("reference_ohm", ct.c_double),
    ]


class _Contact(ct.Structure):
    _fields_ = [
        ("count", ct.c_size_t),
        ("faces", ct.c_void_p),
        ("terminal", ct.c_int64),
        ("ohm_mm2", ct.c_double),
    ]


class _Link(ct.Structure):
    _fields_ = [
        ("a", ct.c_int64),
        ("b", ct.c_int64),
        ("ohm", ct.c_double),
        ("wall", ct.POINTER(_Mesh)),
        ("mean_a", _Tap),
        ("mean_b", _Tap),
    ]


class _Input(ct.Structure):
    _fields_ = [
        *_members("dofs layers drives observations interfaces links", ct.c_size_t),
        ("mesh", ct.POINTER(_Mesh)),
        ("layer", ct.c_void_p),
        ("drive", ct.POINTER(_Pair)),
        ("observe", ct.POINTER(_Pair)),
        ("contact", ct.POINTER(_Contact)),
        ("link", ct.POINTER(_Link)),
    ]


class _Output(ct.Structure):
    _fields_ = [
        *_members("voltage z h branch kelvin layer_loss interface_loss wall_loss", _Buffer),
        ("component", ct.c_void_p),
        *_members(
            "component_count problem_index components driven unknowns matrix_nnz refinements",
            ct.c_size_t,
        ),
        *_members(
            "initial_residual max_kcl power_mismatch reciprocity_mismatch min_eigenvalue min_resistance",
            ct.c_double,
        ),
        ("passed", ct.c_int32),
    ]


class _Edge(ct.Structure):
    _fields_ = [*_members("face left right port", ct.c_int64), ("contribution", ct.c_double)]


def _bind(lib, name, *types):
    try:
        f = getattr(lib, "pcbphys_dc_" + name)
    except AttributeError as exc:
        raise ValueError("Missing C++17 DC kernel in native library") from exc
    f.restype = ct.c_int
    f.argtypes = list(types)
    return f


def _status(code, job=None, k=None):
    if code == 0:
        return
    if code == 1:
        raise ValueError("Invalid native DC array, mesh, material, or terminal")
    if code == 3:
        raise ValueError("Native DC workspace or array size limit exceeded")
    if code == 4:
        raise ValueError(f"port {job.ports[k].id!r} spans disconnected physical islands")
    if code == 5:
        raise ValueError(f"observation {job.observations[k].id!r} spans disconnected physical islands")
    if code == 6:
        raise ValueError(f"{job.observations[k].id}: floating observation on an undriven island")
    if code == 7:
        raise ValueError(f"{job.observations[k].id}: Kelvin reference on a different island")
    if code == 8:
        raise ValueError("A drive port is shorted by terminal constraints")
    if code == 9:
        raise ValueError("Nonmanifold edge with more than two adjacent triangles")
    raise ArithmeticError("Native DC solve failed a finite-value or positive-definiteness check")


def _allocate(*shape):
    if prod(shape) > 32_000_000:
        raise ValueError("Native DC result exceeds 32 million values per output")
    return np.empty(shape, dtype=np.float64)


def _out(a):
    return _Buffer(a.ctypes.data, a.size)


class _Views:
    """Own all aligned copies of non-native, strided or converted input arrays."""

    def __init__(self):
        self.arrays = []

    def ptr(self, a, shape, dtype=np.float64):
        data = np.asarray(a)
        if data.shape != shape or data.dtype.kind not in ("iuf" if dtype == np.float64 else "iu"):
            raise ValueError(f"Expected real DC input of shape {shape} and dtype {dtype}")
        if (
            dtype == np.int32
            and data.dtype != np.int32
            and data.size
            and (data.min() < 0 or data.max() > np.iinfo(np.int32).max)
        ):
            raise ValueError("Invalid native DC layer index")
        view = np.require(data, dtype=dtype, requirements=["C", "A"])
        self.arrays.append(view)
        return view.ctypes.data

    def mesh(self, domain, dof=None, *, wall=False):
        ids = domain.dof if dof is None else dof
        triangles = domain.mesh.triangles if wall else domain.triangles
        n, t = len(ids), len(triangles)
        materials = 1 if wall else t
        return _Mesh(
            n,
            t,
            materials,
            self.ptr(triangles, (t, 3), np.int64),
            self.ptr(ids, (n,), np.int64),
            self.ptr(domain.grad[:t], (t, 3, 2)),
            self.ptr(domain.area[:t], (t,)),
            self.ptr([domain.sheet_s] if wall else domain.sheet_s[:t], (materials,)),
            self.ptr([domain.rho] if wall else domain.rho[:t], (materials,)),
        )

    def tap(self, weights):
        ids, values = weights
        n = len(ids)
        return _Tap(n, self.ptr(ids, (n,), np.int64), self.ptr(values, (n,)))

    def link(self, item):
        link = _Link(item.a, item.b, item.ohm)
        if item.wall is not None:
            link.wall = ct.pointer(self.mesh(item.wall, wall=True))
            link.mean_a = self.tap(item.wall.mean_a)
            link.mean_b = self.tap(item.wall.mean_b)
        return link

    def inputs(self, job, d, links, contacts):
        taps = {name: self.tap(tap) for name, tap in d.taps.items()}
        resistor = {link.id: i for i, link in enumerate(links) if link.kind == "resistor"}

        def pair(o):
            ref = getattr(o, "kelvin", None)
            i = resistor[ref.resistor] if ref else -1
            ohm = (ref.reference_ohm or links[i].ohm) if ref else 0.0
            return _Pair(taps[o.positive], taps[o.negative], i, ohm)

        def contact(item):
            ids = d.regions[item.id]
            n = len(ids)
            return _Contact(
                n, self.ptr(ids, (n,), np.int64), int(d.taps[item.id][0][0]), item.contact_ohm_mm2
            )

        return _Input(
            d.n,
            len(job.layers),
            len(job.ports),
            len(job.observations),
            len(contacts),
            len(links),
            ct.pointer(self.mesh(d)),
            self.ptr(d.tri_layers, (len(d.triangles),), np.int32),
            (_Pair * len(job.ports))(*(pair(p) for p in job.ports)),
            (_Pair * len(job.observations))(*(pair(o) for o in job.observations)),
            (_Contact * len(contacts))(*(contact(c) for c in contacts)),
            (_Link * len(links))(*(self.link(link) for link in links)),
        )


class DcKernel:
    """Typed bridge to sparse factorization, loss, fields and error indicators."""

    def __init__(self, core):
        self.identity = core.identity
        self.meshes = MeshCache()
        self._solve = _bind(core.lib, "solve", ct.POINTER(_Input), ct.POINTER(_Output))
        args = (ct.POINTER(_Mesh), ct.c_size_t, ct.c_size_t)
        data = (ct.c_void_p, ct.c_void_p)
        self._fields = _bind(core.lib, "fields", *args, *data, _Buffer, _Buffer, _Buffer)
        self._upper = _bind(core.lib, "upper", *args, ct.c_size_t, *data, _Buffer)
        self._flux = _bind(core.lib, "flux", *args, ct.c_void_p, *data, _Buffer, ct.POINTER(_Edge))
        self._refine = _bind(
            core.lib,
            "refine",
            ct.c_size_t,
            ct.c_size_t,
            ct.c_size_t,
            *data,
            _Buffer,
            ct.c_void_p,
            ct.c_size_t,
            ct.POINTER(ct.c_size_t),
        )

    def stats(self):
        return {"dc_mesh": self.meshes.stats()}

    def clear(self):
        self.meshes.clear()

    def refine(self, mesh, limit):
        n, t = len(mesh.xy_mm), len(mesh.triangles)
        message = "Refined mesh exceeds max_nodes. Adjust the starting mesh or node budget"
        # A valid plane triangulation has fewer than twice as many triangles
        # as vertices. Bail out before allocating impossibly large children.
        if n > limit or 2 * t > limit:
            raise MeshBudgetExceeded(message)
        arrays = _Views()
        xy = arrays.ptr(mesh.xy_mm, (n, 2))
        triangles = arrays.ptr(mesh.triangles, (t, 3), np.int64)
        count = ct.c_size_t()
        coords = _allocate(min(limit, n + 3 * t), 2)
        children = np.empty((t * 4, 3), dtype=np.int64)
        code = self._refine(
            n,
            t,
            limit,
            xy,
            triangles,
            _out(coords),
            children.ctypes.data,
            children.size,
            ct.byref(count),
        )
        if code == 3:
            raise MeshBudgetExceeded(message)
        _status(code)
        return coords[: count.value], children

    def solve(self, board, d, links):
        job = board.job
        n, p, o = d.n, len(job.ports), len(job.observations)
        if n * p > 32_000_000:
            raise ValueError("Too many simultaneous voltage unknowns; reduce ports or mesh nodes")
        contacts = [c for c in job.contacts if c.mode == "interface"]
        walls = [link for link in links if link.wall is not None]
        arrays = _Views()
        inputs = arrays.inputs(job, d, links, contacts)
        x, z, h = _allocate(n, p), _allocate(p, p), _allocate(o, p)
        branch, kelvin = _allocate(len(links), p), _allocate(o, p)
        layer_loss = _allocate(len(job.layers), p, p)
        contact_loss = _allocate(len(contacts), p, p)
        wall_loss = _allocate(len(walls), p, p)
        component = np.empty(n, dtype=np.int32)
        output = _Output(
            *(_out(a) for a in (x, z, h, branch, kelvin, layer_loss, contact_loss, wall_loss)),
            component.ctypes.data,
            n,
        )
        code = self._solve(ct.byref(inputs), ct.byref(output))
        _status(code, job, output.problem_index)
        for link, gram in zip(walls, wall_loss, strict=True):
            link.wall_loss = gram
        checks = {
            "initial_matrix_residual_a": output.initial_residual,
            "iterative_refinements": output.refinements,
            "max_kcl_a_per_unit_a": output.max_kcl,
            "max_power_mismatch_normalized": output.power_mismatch,
            "max_reciprocity_mismatch_normalized": output.reciprocity_mismatch,
            "min_symmetric_eigenvalue_ohm": output.min_eigenvalue,
            "min_driving_resistance_ohm": output.min_resistance,
            "passed": bool(output.passed),
        }
        stats = {
            "mesh_nodes": len(d.xy),
            "triangles": len(d.area),
            "wall_triangles": sum(len(link.wall.area) for link in walls),
            "wall_internal_nodes": d.n - len(np.unique(d.dof)) - len(contacts),
            "unknowns": output.unknowns,
            "physical_components": output.components,
            "driven_components": output.driven,
            "matrix_nnz": output.matrix_nnz,
            "copper_area_mm2": float(d.area.sum()),
            "unit_drives": p,
        }
        idle = output.components - output.driven
        return Solution(
            d,
            links,
            x,
            z,
            h,
            branch,
            {obs.id: kelvin[k] for k, obs in enumerate(job.observations) if obs.kelvin},
            {layer.id: layer_loss[k] for k, layer in enumerate(job.layers)},
            {c.id: contact_loss[k] for k, c in enumerate(contacts)},
            component,
            checks,
            stats,
            [f"{idle} unexcited physical island(s) present"] if idle else [],
            native=self,
        )

    def fields(self, sol, amps):
        d = sol.domain
        n, p = sol.x.shape
        arrays = _Views()
        x = arrays.ptr(sol.x, (n, p))
        currents = arrays.ptr(amps, (p,))
        result = {
            "xy_mm": d.xy,
            "triangles": d.triangles,
            "layer_index": d.tri_layers,
            "net": d.tri_nets,
            "component": sol.component[d.dof],
        }

        def reconstruct(mesh, prefix):
            v = _allocate(mesh.vertices)
            j = _allocate(mesh.faces, 2)
            loss = _allocate(mesh.faces)
            _status(self._fields(ct.byref(mesh), n, p, x, currents, _out(v), _out(j), _out(loss)))
            result[prefix + "potential_v"] = v
            result[prefix + "j_a_per_mm2"] = j
            result[prefix + "loss_w"] = loss

        reconstruct(arrays.mesh(d), "")
        for i, link in enumerate(sol.links):
            if link.wall is None:
                continue
            prefix = f"wall_{i}_"
            result[prefix + "sz_mm"] = link.wall.mesh.xy_mm
            result[prefix + "triangles"] = link.wall.mesh.triangles
            reconstruct(arrays.mesh(link.wall, wall=True), prefix)
        return result

    def upper(self, sol, mapping):
        n, p = int(mapping.dof.max() + 1), len(sol.z)
        arrays = _Views()
        mesh = arrays.mesh(sol.domain, mapping.dof)
        count = len(mapping.fixed)
        fixed = arrays.ptr(mapping.fixed, (count,), np.int64)
        values = arrays.ptr(mapping.values, (count, p))
        gram = _allocate(p, p)
        _status(self._upper(ct.byref(mesh), n, p, count, fixed, values, _out(gram)))
        return gram

    def flux(self, d, x, z):
        p = len(z)
        arrays = _Views()
        mesh = arrays.mesh(d)
        xy = arrays.ptr(d.xy, (mesh.vertices, 2))
        voltage = arrays.ptr(x, (d.n, p))
        z_ptr = arrays.ptr(z, (p, p))
        total = _allocate(p)
        edge = _Edge()
        _status(self._flux(ct.byref(mesh), d.n, p, xy, voltage, z_ptr, _out(total), ct.byref(edge)))
        worst = None
        if edge.face >= 0:
            worst = {
                "layer_index": int(d.tri_layers[edge.face]),
                "net": str(d.tri_nets[edge.face]),
                "endpoints_mm": d.xy[[edge.left, edge.right]].tolist(),
                "port_index": edge.port,
                "contribution": edge.contribution,
            }
        return {"per_port": total.tolist(), "max": float(total.max()), "worst_edge": worst}
