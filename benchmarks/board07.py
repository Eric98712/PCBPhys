"""Read-only same-board timing and independent copper/line-model comparisons."""

from __future__ import annotations

import argparse
import json
import math
import platform
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np

from pcbphys.board import load_task, solve
from pcbphys.core import NativeCore, backend, current
from pcbphys.si.export import accepted_arrays

EX = Path(__file__).resolve().parents[1] / "examples" / "board"


def _reference(report):
    """Physical constants and dimensions are specified independently of the CAD adapter."""
    import skrf
    from skrf.media import MLine

    si = report["analyses"]["channel"]["result"]
    f, actual = accepted_arrays(si)
    matrix = np.broadcast_to(np.eye(2, dtype=complex), actual.shape)
    comparisons = []
    for row, (width_mil, length_mil) in zip(
        si["sections"], [(10, 600), (4, 800), (10, 600)], strict=True
    ):
        line = MLine(
            frequency=skrf.Frequency(start=1, stop=1, npoints=1, unit="GHz"),
            w=width_mil * 25.4e-6,
            h=150e-6,
            t=35e-6,
            ep_r=4.1,
            model="hammerstadjensen",
            disp="none",
            diel="frequencyinvariant",
            rho=1.724e-8,
        )
        z = float(np.asarray(line.z0).real.item())
        er = float(np.asarray(line.ep_reff).real.item())
        z_pcb = row["z_quasistatic_ohm"][0]
        comparisons.append(
            {
                "width_mil": width_mil,
                "length_mil": length_mil,
                "mline_ohm": z,
                "pcbphys_ohm": z_pcb,
                "abs_relative_z_difference": abs(z_pcb / z - 1),
                "mline_effective_er": er,
                "pcbphys_effective_er": row["effective_er"][0],
            }
        )
        # Compare only the lossless, nondispersive line parameters. No MLine loss path is used.
        phase = 2 * math.pi * f * length_mil * 25.4e-6 * math.sqrt(er) / 299792458
        c, t = np.cos(phase), 1j * np.sin(phase)
        block = np.array([[c, z * t], [t / z, c]]).transpose(2, 0, 1)
        matrix = matrix @ block
    (a, b), (c, d) = matrix.transpose(1, 2, 0)
    denominator = a + b / 50 + c * 50 + d
    s11 = (a + b / 50 - c * 50 - d) / denominator
    s21 = 2 / denominator
    return {
        "model": "scikit-rf Hammerstad-Jensen quasi-static line + lossless ABCD cascade",
        "version": skrf.__version__,
        "sections": comparisons,
        "max_abs_delta_s11": float(np.max(abs(s11 - actual[:, 0, 0]))),
        "max_abs_delta_s21": float(np.max(abs(s21 - actual[:, 1, 0]))),
    }


def _timed(stem, repeats, *, discovery=False):
    task = load_task(EX / f"{stem}.json").model_dump()
    if discovery:
        task["analyses"] = {}
    result = solve(task, base_dir=EX)
    if result["status"] != "ok":
        raise RuntimeError(f"{stem} abstained")
    elapsed = []
    for _ in range(repeats):
        start = perf_counter()
        sample = solve(task, base_dir=EX)
        elapsed.append(1e3 * (perf_counter() - start))
        if sample["result_sha256"] != result["result_sha256"]:
            raise RuntimeError(f"Repeated {stem} result digest differs")
    return result, {
        "board_sha256": result["board"]["board_sha256"],
        "median_ms": median(elapsed),
        "min_ms": min(elapsed),
        "max_ms": max(elapsed),
        "status": result["status"],
        "verdict": result["verdict"],
    }


def run(repeats=5, *, mline=False):
    timing = {}
    mixed, timing["mixed"] = _timed("mixed", repeats)
    via, timing["via"] = _timed("via", repeats)
    _, timing["kicad"] = _timed("kicad", repeats)
    _, timing["discovery_only"] = _timed("mixed", repeats, discovery=True)
    drop = mixed["analyses"]["rail"]["result"]["cases"][0]["port_v"]["rail"]
    link = via["analyses"]["rail"]["result"]["links"][0]
    analytical_drop = 2 * 1.724e-8 * (1500 / 40) / 35e-6
    resistance = 1.724e-8 * 1.035e-3 / (math.pi * 25e-6 * (12 * 25.4e-6 + 25e-6))
    delta = abs(drop / analytical_drop - 1)
    delta_via = abs(link["resistance_ohm"] / resistance - 1)
    if max(delta, delta_via) > 1e-8:
        raise RuntimeError("Uniform bar or axial barrel resistance regression")
    return {
        "format": "pcbphys.board.benchmark/1",
        "backend": current().identity if current() else "python",
        "platform": platform.platform(),
        "python": platform.python_version(),
        "repeats": repeats,
        "scope": "Warm solve() with board file I/O and report hashing. Task loading, CLI startup and writing excluded.",
        "timings": timing,
        "bar": {
            "closed_form_v": analytical_drop,
            "simulation_v": drop,
            "abs_relative_difference": delta,
        },
        "barrel": {
            "closed_form_ohm": resistance,
            "simulation_ohm": link["resistance_ohm"],
            "abs_relative_difference": delta_via,
        },
        "external_model": _reference(mixed) if mline else None,
        "hardware_validation": "not_established",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", type=Path)
    parser.add_argument(
        "--mline", action="store_true", help="Also run the optional scikit-rf cross-check"
    )
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if not 1 <= args.repeats <= 100:
        parser.error("Choose 1 to 100 repeats")
    with backend(NativeCore(args.core) if args.core else None):
        print(json.dumps(run(args.repeats, mline=args.mline), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
