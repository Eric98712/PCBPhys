"""JSON CLI with distinct successful, invalid and numerically inconclusive exits."""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

import numpy as np
from pydantic import ValidationError
from shapely.errors import GEOSException

from . import __version__
from .contract import decode
from .core import run_cli
from .enclosure import enclose
from .evaluate import Network, solve
from .limits import EnclosedNetwork, compare_voltage, enclosed_ranges
from .ranges import RangeSpec, evaluate_ranges
from .report_schema import report_schema
from .schema import Job, load_job
from .tolerance import ResistorSpec, prepare_resistors, resistor_limits


def _emit(payload: dict, target: Path | None) -> None:
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=False) + "\n"
    if target is None:
        if hasattr(sys.stdout, "buffer") and not sys.stdout.isatty():
            sys.stdout.buffer.write(text.encode("utf-8"))
        else:
            sys.stdout.write(text)
    else:
        target.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as temp:
            path = Path(temp.name)
            temp.write(text.encode("utf-8"))
        try:
            path.replace(target)
        finally:
            path.unlink(missing_ok=True)


def _distinct(*paths: Path | None) -> None:
    used = [path.resolve() for path in paths if path is not None]
    if len(set(used)) != len(used):
        raise ValueError("Inputs and output files must have distinct paths")


def _batch(report: Path, currents: Path) -> dict:
    saved = decode(report.read_bytes())
    bounded = isinstance(saved, dict) and saved.get("format") == "pcbphys.dc.enclosure/1"
    network = EnclosedNetwork.from_report(saved) if bounded else Network.from_report(saved)
    data = decode(currents.read_bytes())
    if (
        not isinstance(data, dict)
        or set(data) != {"ports", "currents_a"}
        or data["ports"] != list(network.ports)
    ):
        raise ValueError("Batch needs ports in report order and a currents_a matrix")
    batch = network.batch(data["currents_a"])
    if bounded:
        return {
            "format": "pcbphys.dc.enclosed-batch/1",
            "status": "ok",
            "hardware_validation": "not_established",
            "enclosure_sha256": network.enclosure_sha256,
            "ports": list(network.ports),
            "currents_a": data["currents_a"],
            "columns": saved["columns"],
            "voltage_interval_v": batch.voltage_interval_v.tolist(),
            "voltage_sign": batch.voltage_sign.tolist(),
            "voltage_width_within_tolerance": batch.voltage_width_within_tolerance.tolist(),
            "power_interval_w": batch.power_interval_w.tolist(),
            "power_width_within_tolerance": batch.power_width_within_tolerance.tolist(),
        }
    return {
        "format": "pcbphys.dc.batch/1",
        "status": "ok" if batch.accepted.all() else "abstain",
        "accepted": batch.accepted.tolist(),
        "observation_change_v": batch.observation_change_v.tolist(),
        "observation_sign_resolved": batch.observation_sign_resolved.tolist(),
        "result_sha256": saved["result_sha256"],
        "currents_a": data["currents_a"],
        "ports": list(network.ports),
        "observations": list(network.observations),
        "port_v": batch.port_v.tolist(),
        "observation_v": batch.observation_v.tolist(),
        "power_w": batch.power_w.tolist(),
        "power_interval_w": batch.power_interval_w.tolist()
        if batch.power_interval_w is not None
        else None,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="pcbphys", description="PCB DC, line, coupling and return-path evaluation"
    )
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    from .loops.cli import add_loop_commands
    from .si.cli import add_commands

    signals = add_commands(commands)
    add_loop_commands(commands)
    coupling = commands.add_parser("coupling", help="Passive coupling of two partially parallel traces")
    coupling.add_argument("task", type=Path)
    coupling.add_argument("-o", "--output", type=Path)
    coupling.add_argument("--touchstone", type=Path, help="New .s4p file for an accepted solution")
    coupling_schema = commands.add_parser("coupling-schema", help="Coupled route JSON schema")
    coupling_schema.add_argument("--result", action="store_true")
    coupling_schema.add_argument("-o", "--output", type=Path)
    stack = commands.add_parser(
        "stackup", help="Extract copper elevations and dielectric plies from KiCad"
    )
    stack.add_argument("board", type=Path)
    stack.add_argument("-o", "--output", type=Path)
    transition = commands.add_parser(
        "transition", help="Inspect KiCad through-via stubs and adjacent return planes"
    )
    transition.add_argument("task", type=Path)
    transition.add_argument("-o", "--output", type=Path)
    transition_schema = commands.add_parser(
        "transition-schema", help="Emit the transition task contract"
    )
    transition_schema.add_argument("-o", "--output", type=Path)
    transition_schema.add_argument(
        "--result", action="store_true", help="Emit the transition result contract"
    )
    solver = commands.add_parser("solve", help="Solve a JSON task, exit 3 on numerical abstention")
    solver.add_argument("task", type=Path)
    solver.add_argument("--fields", type=Path, help="Optional diagnostic element fields in NPZ format")
    solver.add_argument("--case", help="Case id for exported fields, default is the first")
    bound = commands.add_parser(
        "enclose", help="Complementary energy bounds for DC ports and finite-area probes"
    )
    bound.add_argument("task", type=Path)
    select = bound.add_mutually_exclusive_group()
    select.add_argument("--observation", action="append", help="Repeat to select observation ids")
    select.add_argument("--ports-only", action="store_true", help="Compute terminal power only")
    refinement = bound.add_mutually_exclusive_group()
    refinement.add_argument(
        "--extra-levels", type=int, default=0, help="Additional subdivisions for the bound only"
    )
    refinement.add_argument(
        "--adaptive-steps", type=int, help="P2/BDM1 on one sheet, with 0 to 12 local refinement steps"
    )
    schema = commands.add_parser("schema", help="Export the task or result JSON Schema")
    contracts = schema.add_mutually_exclusive_group()
    contracts.add_argument("--result", action="store_true", help="Emit the solver report contract")
    contracts.add_argument("--range", action="store_true", help="Emit the current range input contract")
    contracts.add_argument(
        "--resistance", action="store_true", help="Emit the resistor interval input contract"
    )
    batch = commands.add_parser("batch", help="Use an accepted multiport matrix or energy enclosure")
    batch.add_argument("report", type=Path)
    batch.add_argument("currents", type=Path)
    ranges = commands.add_parser("ranges", help="Extrema of signed observations over bounded currents")
    ranges.add_argument("report", type=Path)
    ranges.add_argument("spec", type=Path)
    limits = commands.add_parser(
        "limits", help="Check voltage budgets with a saved enclosure and current box"
    )
    limits.add_argument("report", type=Path)
    limits.add_argument("spec", type=Path)
    compare = commands.add_parser(
        "compare-limits", help="Compare worst absolute voltages for two candidate copper layouts"
    )
    compare.add_argument("left", type=Path)
    compare.add_argument("right", type=Path)
    compare.add_argument("spec", type=Path)
    compare.add_argument("--margin-v", type=float, required=True)
    basis = commands.add_parser(
        "resistor-basis", help="Prepare a common basis for finite lumped resistor ranges"
    )
    basis.add_argument("task", type=Path)
    basis.add_argument("spec", type=Path)
    basis.add_argument("--extra-levels", type=int, default=0)
    tolerance = commands.add_parser(
        "resistor-limits", help="Worst voltage over independent resistor and current ranges"
    )
    tolerance.add_argument("basis", type=Path)
    tolerance.add_argument("spec", type=Path)
    for command in (solver, schema, batch, ranges, bound, limits, compare, basis, tolerance):
        command.add_argument(
            "-o", "--output", type=Path, help="Write JSON to this file instead of stdout"
        )
    return run_cli(parser, argv, _run, *signals, coupling, solver, bound, basis, stack)


def _run(args, parser):
    from .loops.cli import run_loop
    from .si.cli import run_si

    try:
        if args.command.startswith("coupling"):
            from .coupling.export import run_cli

            return run_cli(args, _emit, _distinct)
        if args.command.startswith("transition"):
            from .transition import RESULT, TransitionTask, screen

            if args.command == "transition-schema":
                _emit(
                    RESULT.json_schema() if args.result else TransitionTask.model_json_schema(),
                    args.output,
                )
                return 0
            _distinct(args.task, args.output)
            task = TransitionTask.model_validate(decode(args.task.read_bytes()))
            _distinct(args.task.parent / task.kicad.path, args.output)
            result = screen(task, base_dir=args.task.parent)
            _emit(result, args.output)
            return 0 if result["status"] == "ok" else 3
        if args.command == "stackup":
            from .stackup import inspect_board

            _distinct(args.board, args.output)
            _emit(inspect_board(args.board), args.output)
            return 0
        if args.command.startswith("si"):
            return run_si(args, _emit, _distinct)
        if args.command.startswith("loop"):
            return run_loop(args, _emit, _distinct)
        if args.command == "schema":
            model = ResistorSpec if args.resistance else (RangeSpec if args.range else Job)
            _emit(report_schema() if args.result else model.model_json_schema(), args.output)
        elif args.command in {"resistor-basis", "resistor-limits"}:
            spec = decode(args.spec.read_bytes())
            if args.command == "resistor-basis":
                job = load_job(args.task)
                kicad = args.task.parent / job.kicad.path if job.kicad else None
                _distinct(args.task, kicad, args.spec, args.output)
            else:
                _distinct(args.basis, args.spec, args.output)
            try:
                if args.command == "resistor-basis":
                    result = prepare_resistors(
                        job, spec, base_dir=args.task.parent, extra_levels=args.extra_levels
                    )
                else:
                    result = resistor_limits(decode(args.basis.read_bytes()), spec)
            except (ArithmeticError, np.linalg.LinAlgError) as exc:
                result = {
                    "format": "pcbphys.dc.error/1",
                    "status": "abstain",
                    "error": type(exc).__name__,
                    "detail": str(exc),
                }
            _emit(result, args.output)
            if result["status"] != "ok":
                return 3
        elif args.command == "enclose":
            job = load_job(args.task)
            kicad = args.task.parent / job.kicad.path if job.kicad else None
            _distinct(args.task, kicad, args.output)
            try:
                result = enclose(
                    solve(job, base_dir=args.task.parent),
                    observations=[] if args.ports_only else args.observation,
                    extra_levels=args.extra_levels,
                    adaptive_steps=args.adaptive_steps,
                )
            except ArithmeticError as exc:
                result = {
                    "format": "pcbphys.dc.error/1",
                    "status": "abstain",
                    "error": type(exc).__name__,
                    "detail": str(exc),
                }
            _emit(result, args.output)
            if result["status"] != "ok":
                return 3
        elif args.command == "compare-limits":
            _distinct(args.left, args.spec, args.output)
            _distinct(args.right, args.spec, args.output)
            result = compare_voltage(
                decode(args.left.read_bytes()),
                decode(args.right.read_bytes()),
                decode(args.spec.read_bytes()),
                margin_v=args.margin_v,
            )
            _emit(result, args.output)
            if result["status"] != "ok":
                return 3
        elif args.command in {"ranges", "limits"}:
            _distinct(args.report, args.spec, args.output)
            handler = evaluate_ranges if args.command == "ranges" else enclosed_ranges
            result = handler(decode(args.report.read_bytes()), decode(args.spec.read_bytes()))
            _emit(result, args.output)
            if result["status"] != "ok":
                return 3
        elif args.command == "batch":
            _distinct(args.report, args.currents, args.output)
            result = _batch(args.report, args.currents)
            _emit(result, args.output)
            if result["status"] != "ok":
                return 3
        else:
            job = load_job(args.task)
            kicad = args.task.parent / job.kicad.path if job.kicad else None
            _distinct(args.task, kicad, args.output, args.fields)
            if args.case and not args.fields:
                raise ValueError("--case requires --fields")
            analysis = solve(job, base_dir=args.task.parent)
            report = analysis.report
            if args.fields:
                case = args.case or report["cases"][0]["id"]
                data = analysis.fields(case)
                args.fields.parent.mkdir(parents=True, exist_ok=True)
                with args.fields.open("wb") as stream:
                    np.savez_compressed(
                        stream,
                        **data,
                        status=report["status"],
                        case_id=case,
                        layers=[x.id for x in analysis.board.job.layers],
                        **analysis.board.hashes,
                    )
            _emit(report, args.output)
            if report["status"] != "ok":
                return 3
        return 0
    except (
        ValueError,
        ArithmeticError,
        OSError,
        KeyError,
        TypeError,
        IndexError,
        AttributeError,
        GEOSException,
    ) as exc:
        message = str(exc)
        if isinstance(exc, ValidationError):
            message = exc.errors(include_url=False, include_context=False, include_input=False)
        family = next(
            (
                s
                for s in ("si", "coupling", "loop", "transition", "stackup")
                if args.command.startswith(s)
            ),
            "dc",
        )
        error = {
            "format": f"pcbphys.{family}.error/1",
            "status": "invalid",
            "error": type(exc).__name__,
            "detail": message,
        }
        print(json.dumps(error, ensure_ascii=False), file=sys.stderr)
        return 2
