"""CLI entry, integrity checks and no-clobber four-port interchange."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from ..contract import decode, digest
from ..si.network import inspect_network
from .report import RESULT, Accepted
from .schema import CouplingTask
from .solve import PORTS, solve


def accepted_arrays(report):
    r = RESULT.validate_python(report)
    if not isinstance(r, Accepted) or r.sweep is None or r.specification.sweep is None:
        raise ValueError("Expected an accepted four-port solve")
    if digest({k: v for k, v in report.items() if k != "result_sha256"}) != r.result_sha256:
        raise ValueError("Coupling report digest mismatch")
    task = r.specification
    if r.provenance.input_sha256 != digest(task.model_dump()) or r.reference_ohm != task.reference_ohm:
        raise ValueError("Inconsistent coupling task")
    if r.port_order != PORTS or r.scope != "lossless_four_port":
        raise ValueError("Inconsistent coupling port convention")
    sweep = task.sweep
    f = np.asarray(r.sweep.frequency_hz)
    real, imag = map(np.asarray, (r.sweep.s_real, r.sweep.s_imag))
    if (
        not np.array_equal(f, np.linspace(sweep.start_hz, sweep.stop_hz, sweep.points))
        or real.shape != imag.shape
        or real.shape != (f.size, 4, 4)
    ):
        raise ValueError("Invalid four-port grid or shape")
    s = real + 1j * imag
    q = inspect_network(s, True)
    if q["reciprocity_max_abs"] > 1e-9 or q["unitarity_max_abs"] > 1e-8:
        raise ValueError("Invalid lossless scattering network")
    for port, peak in ((1, r.metrics.next), (3, r.metrics.fext)):
        ix = int(np.argmax(abs(s[:, port, 0])))
        if (
            peak is None
            or f[ix] != peak.frequency_hz
            or abs(s[ix, port, 0] - complex(*peak.response_ri)) > 1e-12
            or abs(abs(s[ix, port, 0]) - peak.peak_abs) > 1e-12
        ):
            raise ValueError("Port readouts and spectrum differ")
    return f, s


def write_touchstone(report, path):
    """RI format in standard 4-port row order. Never replace an earlier result."""
    f, s = accepted_arrays(report)
    target = Path(path)
    if target.suffix.lower() != ".s4p":
        raise ValueError("Use a .s4p extension for coupled lines")
    header = [
        "! PCBPhys lossless quasi-TEM, no hardware validation",
        "! Ports: " + ", ".join(PORTS),
        "! result_sha256 " + report["result_sha256"],
        f"# Hz S RI R {report['reference_ohm']:.17g}",
    ]
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("x", encoding="ascii", newline="\n") as out:
        try:
            out.write("\n".join(header) + "\n")
            for hz, matrix in zip(f, s, strict=True):
                for i, row in enumerate(matrix):
                    prefix = f"{hz:.17g} " if i == 0 else "  "
                    out.write(prefix + " ".join(f"{z.real:.17g} {z.imag:.17g}" for z in row) + "\n")
            out.flush()
        except BaseException:
            out.close()
            target.unlink(missing_ok=True)
            raise


def run_cli(args, emit, distinct):
    if args.command == "coupling-schema":
        emit(RESULT.json_schema() if args.result else CouplingTask.model_json_schema(), args.output)
        return 0
    task = CouplingTask.model_validate(decode(args.task.read_bytes()))
    board = args.task.parent / task.kicad.path if task.kicad else None
    ts = args.touchstone
    distinct(args.task, board, ts, args.output)
    if ts and (ts.suffix.lower() != ".s4p" or ts.exists() or not task.sweep):
        raise ValueError("Touchstone requires a new .s4p path and an explicit frequency sweep")
    result = solve(task, base_dir=args.task.parent)
    if ts and result["status"] == "ok":
        write_touchstone(result, ts)
    emit(result, args.output)
    return 0 if result["status"] == "ok" else 3
