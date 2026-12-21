"""Extract a multiport model once and reuse it for batches of current vectors."""

from __future__ import annotations

import platform
from dataclasses import dataclass, field
from hashlib import sha256
from pathlib import Path

import numpy as np
import scipy
import shapely

from . import __version__
from .bounds import variational_bounds
from .contract import digest, verify_result
from .discretize import discretize
from .flux import flux_indicator
from .geometry import Board, prepare
from .mesh import nested_budget
from .resolution import resolution_screen
from .schema import LINK_ABS_A_PER_A, Job, LoadCase, Settings, load_job
from .system import Solution, solve_system


def _matrix(value) -> np.ndarray:
    if not isinstance(value, np.ndarray) and (
        not isinstance(value, (list, tuple))
        or not all(
            isinstance(row, (list, tuple)) and all(type(x) in (float, int) for x in row) for row in value
        )
    ):
        raise ValueError("Expected rows of real numbers without booleans")
    matrix = np.asarray(value)
    if matrix.dtype.kind not in "iuf":
        raise ValueError("Expected real numeric values")
    return matrix.astype(np.float64, copy=False)


@dataclass(frozen=True)
class Response:
    port_v: np.ndarray
    observation_v: np.ndarray
    power_w: np.ndarray
    accepted: np.ndarray
    observation_change_v: np.ndarray
    power_interval_w: np.ndarray | None
    observation_sign_resolved: np.ndarray


def _resolves_sign(values, changes, absolute_floor):
    """Screen for unresolved polarity, without inferring a continuum error bound."""
    return np.abs(values) > np.abs(changes) + absolute_floor


def _stable_voltage(current, values, changes, absolute, relative):
    limit = np.sum(np.abs(current), axis=1, keepdims=True) * absolute + relative * np.abs(values)
    return np.all(np.abs(changes) <= limit, axis=1)


def _stable_power(current, values, changes, absolute, relative):
    limit = np.sum(np.abs(current), axis=1) ** 2 * absolute + relative * np.abs(values)
    return np.abs(changes) <= limit


@dataclass(frozen=True)
class Network:
    """Power-conjugate drive matrix Z and open-circuit observation matrix H."""

    ports: tuple[str, ...]
    observations: tuple[str, ...]
    z_ohm: np.ndarray
    h_ohm: np.ndarray
    delta_z_ohm: np.ndarray
    delta_h_ohm: np.ndarray
    absolute_tolerance_ohm: float
    relative_tolerance: float
    power_bounds: tuple[np.ndarray, np.ndarray] | None

    @classmethod
    def from_report(cls, report: dict) -> Network:
        verify_result(report)

        def names(key: str) -> tuple[str, ...]:
            items = report.get(key)
            if not isinstance(items, list) or not all(
                isinstance(p, dict) and isinstance(p.get("id"), str) and p["id"].strip() for p in items
            ):
                raise ValueError(f"Invalid {key} list")
            result = tuple(p["id"] for p in items)
            if len(set(result)) != len(result):
                raise ValueError(f"Duplicate {key} id")
            return result

        ports, observations = names("ports"), names("observations")
        z = _matrix(report.get("z_ohm"))
        h = _matrix(report.get("h_ohm"))
        if not observations and h.shape == (0,):
            h = np.empty((0, len(ports)))
        if (
            not ports
            or z.shape != (len(ports), len(ports))
            or h.shape != (len(observations), len(ports))
            or not np.isfinite(z).all()
            or not np.isfinite(h).all()
        ):
            raise ValueError("Invalid matrix dimensions or values")
        diagonal = np.diag(z)
        if np.any(diagonal <= 0):
            raise ValueError("Nonpositive driving-point resistance")
        scale = np.sqrt(diagonal)
        if (
            np.max(np.abs(z - z.T) / np.outer(scale, scale)) > 1e-7
            or np.linalg.eigvalsh((z + z.T) * 0.5)[0] < -1e-10 * diagonal.max()
        ):
            raise ValueError("Nonreciprocal or nonpassive Z matrix")
        delta = report.get("mesh_delta")
        if not isinstance(delta, dict) or not {"z_ohm", "h_ohm"} <= delta.keys():
            raise ValueError("Missing coarse-to-fine changes for current-vector checks")
        dz = _matrix(delta.get("z_ohm"))
        dh = _matrix(delta.get("h_ohm"))
        if not observations and dh.shape == (0,):
            dh = np.empty_like(h)
        if (
            dz.shape != z.shape
            or dh.shape != h.shape
            or not np.isfinite(dz).all()
            or not np.isfinite(dh).all()
        ):
            raise ValueError("Invalid mesh-change matrices")
        settings = report.get("specification")
        if (
            not isinstance(settings, dict)
            or "settings" not in settings
            or not isinstance(settings["settings"], dict)
        ):
            raise ValueError("Missing tolerance settings")
        tolerances = Settings.model_validate(settings["settings"])
        bounds = report["quality"].get("variational_bounds")
        if not isinstance(bounds, dict) or type(bounds.get("available")) is not bool:
            raise ValueError("Missing availability of variational bounds")
        envelope = None
        if bounds["available"]:
            lo = _matrix(bounds.get("lower_power_matrix_ohm"))
            hi = _matrix(bounds.get("upper_power_matrix_ohm"))
            for m in (lo, hi):
                if m.shape != z.shape or not np.isfinite(m).all():
                    raise ValueError("Invalid terminal power bounds")
                m.setflags(write=False)
            envelope = (lo, hi)
        for m in (z, h, dz, dh):
            m.setflags(write=False)
        return cls(
            ports,
            observations,
            z,
            h,
            dz,
            dh,
            tolerances.absolute_tolerance_ohm,
            tolerances.relative_tolerance,
            envelope,
        )

    def batch(self, currents_a: np.ndarray) -> Response:
        """Each row holds one complete, signed drive vector in self.ports order."""
        current = _matrix(currents_a)
        if (
            current.ndim != 2
            or current.shape[1] != len(self.ports)
            or current.dtype.kind not in "iuf"
            or not np.isfinite(current).all()
        ):
            raise ValueError("Expected a finite, real (cases, ports) array in A")
        with np.errstate(over="raise", invalid="raise"):
            port = current @ self.z_ohm.T
            sense = current @ self.h_ohm.T
            power = np.einsum("ij,ij->i", current, port)
            dz_v = current @ self.delta_z_ohm.T
            dh_v = current @ self.delta_h_ohm.T
            absolute, relative = self.absolute_tolerance_ohm, self.relative_tolerance
            accepted = _stable_voltage(current, port, dz_v, absolute, relative)
            accepted &= _stable_voltage(current, sense, dh_v, absolute, relative)
            change_w = np.einsum("ij,ij->i", current, dz_v)
            accepted &= _stable_power(current, power, change_w, absolute, relative)
            interval = None
            if self.power_bounds:
                interval = np.column_stack(
                    [np.einsum("ij,ij->i", current, current @ matrix.T) for matrix in self.power_bounds]
                )
                if not np.isfinite(interval).all():
                    raise ArithmeticError("Non-finite power interval")
                accepted &= _stable_power(
                    current, power, interval[:, 1] - interval[:, 0], absolute, relative
                )
        if not all(np.isfinite(x).all() for x in (port, sense, power, dz_v, dh_v, change_w)):
            raise ArithmeticError("Non-finite batch output")
        floor = np.sum(np.abs(current), axis=1, keepdims=True) * absolute
        polarity = _resolves_sign(sense, dh_v, floor) & accepted[:, None]
        return Response(port, sense, power, accepted, dh_v, interval, polarity)


@dataclass
class Analysis:
    report: dict
    solution: Solution
    board: Board
    source_json: str = field(repr=False)
    base_dir: Path = field(repr=False)

    @property
    def network(self) -> Network:
        return Network.from_report(self.report)

    def fields(self, case_id: str) -> dict[str, np.ndarray]:
        case = next((c for c in self.report["cases"] if c["id"] == case_id), None)
        if case is None:
            raise ValueError(f"Unknown load case {case_id!r}")
        currents = np.array([case["currents_a"][p.id] for p in self.board.job.ports])
        return self.solution.fields(currents)


def _load_cases(job: Job) -> list[LoadCase]:
    return job.cases or [LoadCase(id=p.id, currents_a={p.id: 1.0}) for p in job.ports]


def _vector(job: Job, case: LoadCase) -> np.ndarray:
    return np.array([case.currents_a.get(p.id, 0.0) for p in job.ports])


def _case_result(job: Job, sol: Solution, case: LoadCase) -> dict:
    amps = _vector(job, case)
    port_v, obs_v = sol.z @ amps, sol.h @ amps
    current = sol.branch @ amps
    sheet = {name: float(amps @ q @ amps) for name, q in sol.layer_loss.items()}
    interface = {name: float(amps @ q @ amps) for name, q in sol.interface_loss.items()}
    links = []
    resistor_rows = {}
    for k, (link, value) in enumerate(zip(sol.links, current)):
        axial_power = float(value**2 * link.ohm)
        power = float(amps @ link.wall_loss @ amps) if link.wall is not None else axial_power
        links.append(
            {
                "id": link.id,
                "kind": link.kind,
                "layers": link.layers,
                "current_a": float(value),
                "voltage_v": float(value * link.ohm),
                "loss_w": power,
                "nonuniform_loss_w": (power - axial_power) if link.wall is not None else None,
            }
        )
        if link.kind == "resistor":
            resistor_rows[link.id] = k
    errors = {}
    for o in job.observations:
        if o.kelvin:
            k = resistor_rows[o.kelvin.resistor]
            ref = o.kelvin.reference_ohm or sol.links[k].ohm
            error = float(sol.kelvin[o.id] @ amps)
            # A ratio is undefined at zero branch current. Refuse ratios within
            # the numerical current-balance floor, including cancellation cases.
            measurable = abs(current[k]) > max(1e-12, 10 * sol.checks["max_kcl_a_per_unit_a"]) * np.sum(
                abs(amps)
            )
            errors[o.id] = {
                "resistor": o.kelvin.resistor,
                "branch_a": float(current[k]),
                "reference_ohm": ref,
                "reference_v": float(ref * current[k]),
                "error_v": error,
                "error_ohm": float(error / current[k]) if measurable else None,
                "relative_error": float(error / (ref * current[k])) if measurable else None,
            }
    source = float(amps @ port_v)
    total = sum(sheet.values()) + sum(interface.values()) + sum(link["loss_w"] for link in links)
    return {
        "id": case.id,
        "currents_a": {p.id: float(v) for p, v in zip(job.ports, amps)},
        "port_v": {p.id: float(v) for p, v in zip(job.ports, port_v)},
        "observation_v": {o.id: float(v) for o, v in zip(job.observations, obs_v)},
        "kelvin": errors,
        "links": links,
        "layer_loss_w": sheet,
        "interface_loss_w": interface,
        "input_power_w": source,
        "dissipated_w": total,
        "power_residual_w": source - total,
    }


def _metrics(sol: Solution) -> dict[str, np.ndarray]:
    return {
        "z_ohm": sol.z,
        "h_ohm": sol.h,
        "link_a_per_a": sol.branch,
        "wall_loss_w_per_a2": np.array([link.wall_loss for link in sol.links if link.wall is not None]),
        "kelvin_error_ohm_per_drive": np.array(list(sol.kelvin.values())),
        "layer_loss_w_per_a2": np.array(list(sol.layer_loss.values())),
        "interface_loss_w_per_a2": np.array(list(sol.interface_loss.values())),
    }


def _interfaces(job: Job, sol: Solution) -> dict:
    """A scale check independent of the change in total resistance."""
    domain = sol.domain
    result = {}
    for p in job.contacts:
        if p.mode != "interface":
            continue
        group = domain.regions[p.id]
        transfer = float(np.sqrt(p.contact_ohm_mm2 * domain.sheet_s[group[0]]))
        xy = domain.xy[domain.triangles[group]]
        maximum = float(np.max(np.linalg.norm(xy - xy[:, [1, 2, 0]], axis=-1)))
        result[p.id] = {
            "transfer_length_mm": transfer,
            "max_local_edge_mm": maximum,
            "passed": maximum <= transfer * (1 + 1e-10),
        }
    return result


def _surface_gaps(board: Board, sol: Solution) -> dict:
    """Flag unresolved thickness spreading between nearby top contacts."""
    findings = []
    by_layer = {layer.id: layer.thickness_um * 1e-3 for layer in board.job.layers}
    ideal = {c.id for c in board.job.contacts if c.mode == "ideal" and c.outline_mm}
    for name, sheet in board.sheets.items():
        labels = [label for label in sheet.areas if label in ideal]
        if len(labels) < 2:
            continue
        thickness = by_layer[name]
        index = shapely.STRtree([sheet.areas[label][1] for label in labels])
        for i, label in enumerate(labels):
            net, geom = sheet.areas[label]
            neighbors = index.query(geom, predicate="dwithin", distance=40 * thickness + 1e-10)
            for j in neighbors:
                if j >= i:
                    continue
                other = labels[j]
                if sheet.areas[other][0] != net:
                    continue
                u, v = [sol.domain.taps[p][0][0] for p in (label, other)]
                if sol.component[u] != sol.component[v] or not np.any(sol.x[u] != sol.x[v]):
                    continue
                gap = float(geom.distance(sheet.areas[other][1]))
                findings.append(
                    {
                        "contacts": [other, label],
                        "net": net,
                        "layer": name,
                        "gap_mm": gap,
                        "gap_over_thickness": gap / thickness,
                        "abstain": gap <= 10 * thickness + 1e-10,
                    }
                )
    return {
        "abstain_at_or_below": 10,
        "warn_at_or_below": 40,
        "findings": findings,
        "passed": not any(x["abstain"] for x in findings),
    }


def _changes(job: Job, previous: dict, current: dict) -> dict:
    """Use an absolute floor near cancellations. This is not an error upper bound."""
    result = {}
    for name, fine in current.items():
        if not fine.size:
            continue
        delta = np.abs(fine - previous[name])
        absolute = LINK_ABS_A_PER_A if name == "link_a_per_a" else job.settings.absolute_tolerance_ohm
        limit = absolute + job.settings.relative_tolerance * np.abs(fine)
        idx = np.unravel_index(np.argmax(delta - limit), delta.shape)
        result[name] = {
            "max_abs_change": float(delta.max()),
            "absolute_tolerance": absolute,
            "worst_margin_index": [int(x) for x in idx],
            "change_at_index": float(delta[idx]),
            "limit_at_index": float(limit[idx]),
            "passed": bool(np.all(delta <= limit)),
        }
    return result


def _check_case(job: Job, case: LoadCase, previous: dict, current: dict) -> dict:
    """Test the requested combination too. Stable columns can nearly cancel."""
    if not previous:
        return {"passed": False, "violations": ["mesh_refinement_missing"]}
    amps = _vector(job, case)
    magnitude = np.sum(np.abs(amps))
    failed, details = [], {}
    for name, fine in current.items():
        if not fine.size:
            continue
        value = fine @ amps
        difference = (fine - previous[name]) @ amps
        absolute = LINK_ABS_A_PER_A if name == "link_a_per_a" else job.settings.absolute_tolerance_ohm
        scale = magnitude
        if fine.ndim == 3:
            value, difference = value @ amps, difference @ amps
            scale *= magnitude
        limit = absolute * scale + job.settings.relative_tolerance * np.abs(value)
        if np.any(np.abs(difference) > limit):
            failed.append(name)
        if name == "h_ohm":
            details["observation_change_v"] = {
                o.id: float(diff) for o, diff in zip(job.observations, difference)
            }
        if (
            name == "z_ohm"
            and not _stable_power(
                amps[None, :], amps @ value, amps @ difference, absolute, job.settings.relative_tolerance
            )[0]
        ):
            failed.append("input_power_w")
    return {"passed": not failed, "violations": failed, **details}


def _code_hash() -> str:
    from .core import current

    core = current()
    return _source_hash() if core is None else core.snapshot("dc", _source_hash)


def _source_hash() -> str:
    code = sha256()
    for file in sorted(Path(__file__).parent.glob("*.py")):
        code.update(file.name.encode())
        code.update(file.read_bytes().replace(b"\r\n", b"\n"))
    return code.hexdigest()


def solve(job: Job | dict, *, base_dir: str | Path = ".") -> Analysis:
    """Solve one board. A single mesh is diagnostic and always abstains."""
    if not isinstance(job, Job):
        job = Job.model_validate(job)
    board = prepare(job, base_dir)
    return _solve_prepared(board, job.model_dump_json(), base_dir)


def _solve_prepared(board: Board, source_json: str, base_dir: str | Path) -> Analysis:
    """Use an already validated board, including any source-bound adapter metadata."""
    job = board.job
    levels, previous, meshes = [], {}, {}
    with np.errstate(divide="raise", invalid="raise", over="raise"):
        initial = None
        if job.settings.adaptive_passes:
            from .adaptive import adaptive_basis

            initial, history = adaptive_basis(board)
            board.warnings.append(
                f"Flux-adaptive initial mesh (node counts {history}). Separate nested mesh checks retained."
            )
        for level in range(job.settings.levels):
            edge = job.settings.max_edge_mm / 2**level
            domain = discretize(board, edge, meshes=meshes, initial=initial)
            if level == 0 and initial is None and job.settings.levels > 1:
                # A planar triangulation has <3V unique edges. Only sort edges
                # when a uniform refinement may exceed the user's node limit.
                factor = 4 ** (job.settings.levels - 1)
                if len(domain.xy) * factor > job.settings.max_nodes:
                    nested_budget({k: m for k, m in meshes.items() if isinstance(k, str)}, job.settings)
            sol = solve_system(board, domain)
            del domain
            initial = None
            current = _metrics(sol)
            changes = _changes(job, previous, current) if previous else {}
            if previous:
                # In a nested Galerkin space the driving power for a fixed
                # current cannot decrease. Test all linear combinations.
                dz = sol.z - previous["z_ohm"]
                scale = np.sqrt(np.maximum(np.diag(sol.z), 1e-30))
                normalized = (dz + dz.T) * 0.5 / np.outer(scale, scale)
                lowest = float(np.linalg.eigvalsh(normalized)[0])
                sol.checks["min_normalized_power_increment"] = lowest
                sol.checks["passed"] = sol.checks["passed"] and lowest >= -1e-7
            levels.append(
                {
                    "max_edge_mm": edge,
                    **sol.stats,
                    "checks": sol.checks,
                    "changes": changes,
                    "interfaces": _interfaces(job, sol),
                }
            )
            if level + 1 < job.settings.levels:
                # Only the small response matrices are needed for the next comparison.
                previous = current
                del sol
        indicator = flux_indicator(sol.domain, sol.x, sol.z)
        indicator["limit"] = 0.1
        indicator["passed"] = indicator["max"] <= indicator["limit"]
        bounds = variational_bounds(job, sol)
        gaps = _surface_gaps(board, sol)
        resolution = resolution_screen(board, sol.domain, indicator)
        cases = []
        for case in _load_cases(job):
            result = _case_result(job, sol, case)
            result["mesh_check"] = _check_case(job, case, previous, current)
            if bounds["available"]:
                amps = _vector(job, case)
                lo, hi = (
                    float(amps @ np.asarray(bounds[f"{side}_power_matrix_ohm"]) @ amps)
                    for side in ("lower", "upper")
                )
                result["power_interval_w"] = [lo, hi]
                if not _stable_power(
                    amps[None, :],
                    result["input_power_w"],
                    hi - lo,
                    job.settings.absolute_tolerance_ohm,
                    job.settings.relative_tolerance,
                )[0]:
                    result["mesh_check"].setdefault("violations", []).append("power_interval_w")
                    result["mesh_check"]["passed"] = False
            cases.append(result)
    reasons = []
    if not resolution["passed"]:
        kinds = {item["kind"] for item in resolution["findings"]}
        if kinds & {"via_polygon", "via_pair_polygon"}:
            reasons.append("via_polygon_unresolved")
        if "uniform_edge" in kinds:
            reasons.append("uniform_edge_unresolved")
        if kinds & {"probe_pair", "probe_edge_end"}:
            reasons.append("point_probe_unresolved")
    if gaps["findings"]:
        board.warnings.append("Nearby ideal surface contacts can have unmodeled 3D spreading resistance")
    if not gaps["passed"]:
        reasons.append("surface_gap_needs_3d_check")
    if not all(level["checks"]["passed"] for level in levels):
        reasons.append("algebraic_consistency_failed")
    if not all(v["passed"] for v in levels[-1]["interfaces"].values()):
        reasons.append("contact_transfer_length_unresolved")
    if not indicator["passed"]:
        reasons.append("large_interior_flux_jumps")
    if bounds["available"] and not bounds["passed"]:
        reasons.append("variational_power_gap_exceeds_tolerance")
    if len(levels) < 2:
        reasons.append("mesh_refinement_missing")
    elif not all(change["passed"] for change in levels[-1]["changes"].values()):
        reasons.append("mesh_change_exceeds_tolerance")
    if previous and not all(case["mesh_check"]["passed"] for case in cases):
        reasons.append("load_case_mesh_change_exceeds_tolerance")
    mesh_delta = None
    if previous:
        mesh_delta = {key: (current[key] - previous[key]).tolist() for key in ("z_ohm", "h_ohm")}
        key = "kelvin_error_ohm_per_drive"
        mesh_delta[key] = dict(zip(sol.kelvin, (current[key] - previous[key]).tolist()))
    for case in cases:
        amps = np.array([case["currents_a"][p.id] for p in job.ports])
        floor = job.settings.absolute_tolerance_ohm * np.sum(np.abs(amps))
        signed = case["mesh_check"].get("observation_change_v", {})
        case["observation_sign_resolved"] = {
            name: not reasons and bool(_resolves_sign(v, signed[name], floor))
            for name, v in case["observation_v"].items()
        }
        for name, row in case["kelvin"].items():
            row["error_sign_resolved"] = not reasons and bool(
                _resolves_sign(
                    row["error_v"], np.dot(mesh_delta["kelvin_error_ohm_per_drive"][name], amps), floor
                )
            )
    provenance = {
        **board.hashes,
        **({"backend": sol.native.identity} if getattr(sol, "native", None) is not None else {}),
        "version": __version__,
        "code_sha256": _code_hash(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "shapely": shapely.__version__,
        "geos": shapely.geos_version_string,
    }
    report = {
        "format": "pcbphys.dc.result/1",
        "name": job.name,
        "status": "abstain" if reasons else "ok",
        "scope": "isothermal_ohmic_dc",
        "hardware_validation": "not_established",
        "provenance": provenance,
        "specification": job.model_dump(exclude={"copper", "ports", "observations", "kicad", "name"}),
        "ports": [p.model_dump() for p in job.ports],
        "observations": [p.model_dump() for p in job.observations],
        "z_ohm": sol.z.tolist(),
        "h_ohm": sol.h.tolist(),
        "mesh_delta": mesh_delta,
        "links": [
            {
                "kind": link.kind,
                "id": link.id,
                "layers": link.layers,
                "resistance_ohm": link.ohm,
                "model": "shell"
                if link.wall is not None
                else ("axial" if link.kind == "via" else "lumped"),
                "a_per_a": row.tolist(),
            }
            for link, row in zip(sol.links, sol.branch)
        ],
        "kelvin_error_ohm_per_drive": {k: row.tolist() for k, row in sol.kelvin.items()},
        "quality": {
            "passed": not reasons,
            "reasons": reasons,
            "levels": levels,
            "flux_indicator": indicator,
            "variational_bounds": bounds,
            "surface_gap_screen": gaps,
            "resolution_screen": resolution,
        },
        "warnings": board.warnings + sol.warnings,
        "cases": cases,
    }
    # Canonical JSON also rejects non-finite values returned by external BLAS.
    report["result_sha256"] = digest(report)
    return Analysis(report, sol, board, source_json, Path(base_dir).resolve())


def solve_file(path: str | Path) -> Analysis:
    path = Path(path)
    return solve(load_job(path), base_dir=path.parent)
