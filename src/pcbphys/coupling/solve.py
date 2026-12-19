"""Intrinsic local feedback and optional four-port propagation for a fixed geometry."""

from __future__ import annotations

import platform
from hashlib import sha256
from math import sqrt
from pathlib import Path

import numpy as np
import scipy
import shapely
from scipy.constants import c

from .. import __version__
from ..contract import digest
from ..core import current, provenance
from ..si.analysis import si_code_hash
from ..si.board import UnsupportedBoard
from ..si.network import inspect_network
from .field import field
from .geometry import resolve
from .network import decompose, modes, scattering
from .schema import CouplingTask, Pair

PORTS = ["near1", "near2", "far1", "far2"]
CHANNELS = ("next", "fext")


def code_hash():
    core = current()
    return _source_hash() if core is None else core.snapshot("coupling", _source_hash)


def _source_hash():
    h = sha256(si_code_hash().encode())
    for file in sorted(Path(__file__).parent.glob("*.py")):
        h.update(file.name.encode())
        h.update(file.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def _ri(a):
    return [float(a.real), float(a.imag)]


def _per_unit(f):
    cm, lm = -f.cap[0, 1], f.ind[0, 1]
    return {
        "cm_pf_per_m": float(cm * 1e12),
        "lm_nh_per_m": float(lm * 1e9),
        "k_c": float(cm / sqrt(f.cap[0, 0] * f.cap[1, 1])),
        "k_l": float(lm / sqrt(f.ind[0, 0] * f.ind[1, 1])),
    }


def _static(parts, profiles, geo, quality):
    intervals = []
    offsets = [0.0, 0.0]
    for i, (p, f, origins) in enumerate(zip(parts, profiles[0], geo["slices"], strict=True)):
        if isinstance(p, Pair):
            nominal = _per_unit(f)
            others = [_per_unit(profile[i]) for profile in profiles[1:]]
            changes = {k: sum(abs(v - alt[k]) for alt in others) for k, v in nominal.items()}
            # Widely separated buried lines can have a mutual term smaller than
            # numerical noise even when the Maxwell matrix is well conditioned.
            # Do not allow an optimiser to rank a tiny negative value as better.
            if any(nominal[k] <= max(1e-10, changes[k]) for k in ("k_c", "k_l")):
                _problem(quality, "mutual_below_numerical_resolution", geo, i)
            intervals.append(
                {
                    "index": i,
                    "offsets_mm": offsets.copy(),
                    "sources": origins,
                    "widths_mm": p.widths_mm,
                    "length_mm": p.length_mm,
                    "gap_mm": p.gap_mm,
                    **nominal,
                    "sensitivity_abs": changes,
                    "next": None,
                    "fext": None,
                }
            )
        offsets = [a + b for a, b in zip(offsets, p.lengths, strict=True)]
    metrics = {
        "line_lengths_mm": offsets,
        "coupled_length_mm": sum(row["length_mm"] for row in intervals),
        "integrated_cm_pf": sum(row["length_mm"] * row["cm_pf_per_m"] * 1e-3 for row in intervals),
        "integrated_lm_nh": sum(row["length_mm"] * row["lm_nh_per_m"] * 1e-3 for row in intervals),
        "max_k_c": max(row["k_c"] for row in intervals),
        "max_k_l": max(row["k_l"] for row in intervals),
        "sensitivity_abs": {
            "integrated_cm_pf": sum(
                row["length_mm"] * row["sensitivity_abs"]["cm_pf_per_m"] * 1e-3 for row in intervals
            ),
            "integrated_lm_nh": sum(
                row["length_mm"] * row["sensitivity_abs"]["lm_nh_per_m"] * 1e-3 for row in intervals
            ),
            "max_k_c": max(row["sensitivity_abs"]["k_c"] for row in intervals),
            "max_k_l": max(row["sensitivity_abs"]["k_l"] for row in intervals),
        },
        "next": None,
        "fext": None,
    }
    return intervals, metrics


def _issues():
    return {
        "passed": False,
        "reasons": [],
        "section_index": None,
        "coordinates_mm": None,
        "detail": None,
        "diagnostics": {},
    }


def _problem(checks, code, geo, index=None):
    if code not in checks["reasons"]:
        checks["reasons"].append(code)
    if index is not None and checks["section_index"] is None:
        checks["section_index"] = int(index)
        origins = geo["slices"][index]
        if origins:
            checks["coordinates_mm"] = origins[0]["start_mm"]


def _screen(task, stack, parts, geo, q):
    # A file record boundary inside an unchanged section is not a junction.
    runs = []
    span = stack.height_mm + stack.upper_height + stack.thickness_mm
    film = task.coating
    if film:
        if stack.kind != "microstrip":
            _problem(q, "coating_requires_surface", geo)
        elif not (
            0.005 <= film.thickness_mm / stack.height_mm <= 0.5
            and stack.thickness_mm >= 0.005 * stack.height_mm
        ):
            _problem(q, "coating_outside_shape_limit", geo)
        span += film.thickness_mm
    for i, p in enumerate(parts):
        if isinstance(p, Pair):
            span = max(span, sum(p.widths_mm) + p.gap_mm + (2 * film.thickness_mm if film else 0.0))
            key = (tuple(p.widths_mm), p.gap_mm)
        else:
            widths = tuple(w if l else None for w, l in zip(p.widths_mm, p.lengths, strict=True))
            span = max(
                span, max(w for w in widths if w is not None) + (2 * film.thickness_mm if film else 0.0)
            )
            key = (widths, None)
        if runs and key == runs[-1][0]:
            runs[-1][2] = [u + v for u, v in zip(runs[-1][2], p.lengths, strict=True)]
        else:
            runs.append([key, i, p.lengths])
    shortest, index = min((d, i) for _, i, lengths in runs for d in lengths if d)
    q["diagnostics"]["shortest_run_h"] = shortest / stack.max_height
    if shortest < 3 * stack.max_height:
        _problem(q, "short_discontinuity_region", geo, index)
    if task.kicad and task.kicad.clearance_mm < 5 * stack.max_height:
        _problem(q, "insufficient_reference_clearance", geo)
    if task.sweep:
        fraction = span * 1e-3 * task.sweep.stop_hz * sqrt(_max_er(task, stack)) / c
        q["diagnostics"]["max_transverse_wavelength_fraction"] = fraction
        if fraction > 0.1:
            _problem(q, "transverse_size_exceeds_quasi_tem_screen", geo)


def _max_er(task, stack):
    return max(stack.max_er, task.coating.er) if task.coating else stack.max_er


def _profiles(task, stack, parts, geo, q):
    cfg = task.settings
    triples = [
        (cfg.resolution, cfg.extent_h),
        (cfg.resolution // 2, cfg.extent_h),
        (cfg.resolution, cfg.extent_h / 2),
    ]
    models = [[field(stack, p, n, extent, task.coating) for p in parts] for n, extent in triples]
    checks = q["diagnostics"]
    checks["max_field_residual"] = max(f.residual for model in models for f in model)
    for prefix, other in zip(("mesh", "extent"), models[1:], strict=True):
        rel = []
        delta = []
        for ref, alt in zip(models[0], other, strict=True):
            change = 0.0
            for a, b in ((ref.cap, alt.cap), (ref.ind, alt.ind)):
                # Scale off-diagonal differences by geometric self terms.
                # A relative error divided by near-zero mutual terms is unusable.
                denom = np.sqrt(np.outer(a.diagonal(), a.diagonal()))
                change = max(change, float(np.max(abs(a - b) / denom)))
            rel.append(change)
            ka, kb = _per_unit(ref), _per_unit(alt)
            delta.append(max(abs(ka[k] - kb[k]) for k in ("k_c", "k_l")))
        checks[prefix + "_matrix_change"] = max(rel)
        checks[prefix + "_k_change"] = max(delta)
        if max(rel) > cfg.matrix_rtol:
            _problem(q, prefix + "_matrix_change", geo, rel.index(max(rel)))
        if max(delta) > cfg.coupling_atol:
            _problem(q, prefix + "_k_change", geo, delta.index(max(delta)))
    return models


def _network(task, stack, parts, geo, profiles, q, intervals, metrics, full, capture):
    cfg, ref, sweep = task.settings, task.reference_ohm, task.sweep
    checks = q["diagnostics"]

    def chain(fields, diagonal=False):
        return [
            modes(p, f, ref, _max_er(task, stack), uncoupled=diagonal)
            for p, f in zip(parts, fields, strict=True)
        ]

    nominal = chain(profiles[0])
    df = (sweep.stop_hz - sweep.start_hz) / (sweep.points - 1)
    fraction = float(df * sum(max(m.seconds) for m in nominal))
    checks["frequency_step_times_flight"] = fraction
    if fraction > 1 / 16:
        _problem(q, "coarse_frequency_grid", geo)
        return None
    f = np.linspace(sweep.start_hz, sweep.stop_hz, sweep.points)
    fine = np.empty(2 * len(f) - 1)
    fine[::2], fine[1::2] = f, (f[1:] + f[:-1]) / 2
    both = scattering(nominal, fine, lane="nominal" if capture is None else "load")
    # A resident load study also uses midpoint frequencies for its two
    # perturbations. Keep these matrices local until all checks have passed.
    matrices = [both]
    s = both[::2]
    mid = both[1::2]
    checks.update(inspect_network(both, True))
    if checks["max_singular_value"] > 1 + 1e-8 or checks["unitarity_max_abs"] > 1e-8:
        _problem(q, "nonunitary_lossless", geo)
    if checks["reciprocity_max_abs"] > 1e-9:
        _problem(q, "nonreciprocal", geo)
    change = float(abs(mid - (s[:-1] + s[1:]) / 2).max())
    checks["midpoint_interpolation_change_abs"] = change
    if change > cfg.scattering_atol:
        _problem(q, "frequency_midpoint_change", geo)
    ports = np.array([1, 3])
    coupling = s[:, ports, 0]
    peak = np.argmax(abs(coupling), axis=0)
    values = coupling[peak, np.arange(2)]
    grid_change = np.maximum(0.0, abs(mid[:, ports, 0]).max(axis=0) - abs(values))
    checks["interleaved_coupling_change_abs"] = float(max(grid_change))
    if max(grid_change) > cfg.coupling_atol:
        _problem(q, "unresolved_coupling_peak", geo)
    change = grid_change.copy()
    for name, fields in zip(("mesh", "extent"), profiles[1:], strict=True):
        if capture is None:
            alternate = scattering(chain(fields), f, lane=name)
        else:
            matrices.append(scattering(chain(fields), fine, lane="load_" + name))
            alternate = matrices[-1][::2]
        diff = abs(alternate - s)
        peak_diff = diff[:, ports, 0].max(axis=0)
        change += peak_diff
        checks[name + "_s_change_abs"] = float(diff.max())
        checks[name + "_coupling_change_abs"] = float(max(peak_diff))
        if diff.max() > cfg.scattering_atol:
            _problem(q, name + "_s_change", geo)
        if max(peak_diff) > cfg.coupling_atol:
            _problem(q, name + "_coupling_change", geo)
    if q["reasons"]:
        return None
    terms, res, boundary = decompose(nominal, chain(profiles[0], True), f[peak], s[peak], ports)
    checks.update(reconstruction_max_abs=res, terminal_wave_residual=boundary)
    for k, label in enumerate(CHANNELS):
        v = values[k]
        reliable = bool(abs(v) > max(change[k], 1e-10))
        metrics[label] = {
            "peak_abs": float(abs(v)),
            "frequency_hz": float(f[peak[k]]),
            "response_ri": _ri(v),
            "sensitivity_abs": float(change[k]),
            "projection_resolved": reliable,
        }
        for row in intervals:
            electric, magnetic = terms[row["index"], k]
            row[label] = {
                "electric_ri": _ri(electric),
                "magnetic_ri": _ri(magnetic),
                "projection": float(((electric + magnetic) * v.conjugate()).real / abs(v))
                if reliable
                else None,
            }
    if capture is not None:
        spectra = np.stack(matrices)
        fine.flags.writeable = spectra.flags.writeable = False
        capture.append((fine, spectra))
    if full:
        return {"frequency_hz": f.tolist(), "s_real": s.real.tolist(), "s_imag": s.imag.tolist()}
    return None


def evaluate(task, folder, *, full=False, _capture=None):
    """Internal stream adapter. Only the full path materializes all S samples."""
    geo = {"type": "kicad" if task.kicad else "explicit"}
    q = _issues()
    metrics, intervals, sections, spectrum = None, [], [], None
    try:
        stack, parts, geo = resolve(task, Path(folder))
        _screen(task, stack, parts, geo, q)
        if not q["reasons"]:
            with np.errstate(divide="raise", invalid="raise", over="raise", under="ignore"):
                profiles = _profiles(task, stack, parts, geo, q)
                intervals, metrics = _static(parts, profiles, geo, q)
                if task.sweep and not q["reasons"]:
                    spectrum = _network(
                        task, stack, parts, geo, profiles, q, intervals, metrics, full, _capture
                    )
                if full and not q["reasons"]:
                    for i, (part, f) in enumerate(zip(parts, profiles[0], strict=True)):
                        sections.append(
                            {
                                "index": i,
                                "geometry": part.model_dump(),
                                "sources": geo["slices"][i],
                                "c_f_m": f.cap.tolist(),
                                "l_h_m": f.ind.tolist(),
                                "c0_f_m": f.vacuum.tolist(),
                                "field_residual": f.residual,
                            }
                        )
    except UnsupportedBoard as exc:
        geo.update(getattr(exc, "geometry", {}))
        q.update(reasons=[exc.code], detail=str(exc), coordinates_mm=exc.coordinates_mm)
    except (ArithmeticError, np.linalg.LinAlgError) as exc:
        q.update(reasons=["numerical_failure"], detail=str(exc))
    q["passed"] = good = not q["reasons"]
    warnings = [
        "Ideal continuous reference, quasi-static fields. No conductor loss, end fringing, bends, vias, pads or active devices.",
        "Explicit rectangular dielectric film on both traces and substrate. No openings, thickness variations or meniscus."
        if task.coating
        else "Bare conductors. Solder mask is omitted unless explicitly specified.",
        "Integrated mutual terms are distributed geometry indicators, not lumped circuit elements.",
        "Sensitivity reports changes under numerical checks. It excludes model error and material tolerances.",
    ]
    if task.sweep:
        warnings.extend(
            [
                "Matched equal real ports, incident wave on near1. Sampled maxima, not continuous bounds.",
                "Signed projections are coherent contributions at the stated frequency, not the effect of deleting a section.",
            ]
        )
    if good and len(parts) > 1:
        warnings.append(
            "Ideal voltage/current continuity at junctions. Coupling is omitted on separate leads."
        )
    if task.kicad:
        for warning in geo.get("warnings", []):
            if task.coating:
                warning = warning.replace(
                    "behind them, mask and dispersion", "behind them and dispersion"
                )
            warnings.append(warning)
    geo["coating"] = task.coating.model_dump() if task.coating else None
    result = {
        "family": "coupling",
        "scope": "lossless_four_port" if task.sweep else "intrinsic_quasi_static",
        "context": {
            k: geo.get(k)
            for k in (
                "type",
                "coating",
                "net_names",
                "signal_layer",
                "reference_layers",
                "reference_net",
                "affected_reference",
            )
        },
        "status": "ok" if good else "abstain",
        "quality": q,
        "reference_ohm": task.reference_ohm,
        "port_order": PORTS.copy() if task.sweep else None,
        "warnings": warnings,
        "metrics": metrics if good else None,
        "intervals": intervals if good else [],
    }
    if full:
        result.update(
            sections=sections if good else [],
            sweep=spectrum if good else None,
            resolved_stackup=stack.model_dump() if good else geo.get("resolved_stackup"),
        )
    return result, geo.get("board_sha256")


def solve(task: CouplingTask | dict, *, base_dir: str | Path = ".") -> dict:
    job = CouplingTask.model_validate(task.model_dump() if isinstance(task, CouplingTask) else task)
    return _report(job, base_dir)


def _load_snapshot(job: CouplingTask, base_dir):
    """Pass through in-process spectra only. Never trust a serialized network here."""
    capture = []
    report = _report(job, base_dir, capture)
    if report["status"] != "ok":
        return report, None
    if len(capture) != 1:
        raise ArithmeticError("Missing load study spectra")
    return report, capture[0]


def _report(job, base_dir, capture=None):
    data, board = evaluate(job, base_dir, full=True, _capture=capture)
    body = {
        "format": "pcbphys.coupling.result/1",
        "hardware_validation": "not_established",
        "specification": job.model_dump(),
        "provenance": {
            **provenance(),
            "version": __version__,
            "code_sha256": code_hash(),
            "input_sha256": digest(job.model_dump()),
            "board_sha256": board,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
        },
        **data,
    }
    return {**body, "result_sha256": digest(body)}
