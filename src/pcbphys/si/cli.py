"""Command bindings. Keep the SI engine out of the DC solve path."""

from __future__ import annotations

from pathlib import Path

from ..contract import decode


def add_commands(commands):
    run = commands.add_parser("si", help="Solve a quasi-TEM line or symmetric pair")
    run.add_argument("task", type=Path)
    run.add_argument("--touchstone", type=Path, help="Write accepted S data as .s2p or .s4p (Hz, RI)")
    batch = commands.add_parser("si-batch", help="Reuse line sections for length and edge variants")
    batch.add_argument("task", type=Path)
    batch.add_argument("spec", type=Path)
    compare = commands.add_parser("si-compare", help="Compare two line designs over paired scenarios")
    compare.add_argument("left", type=Path)
    compare.add_argument("right", type=Path)
    compare.add_argument("spec", type=Path)
    schema = commands.add_parser("si-schema", help="Export a signal integrity JSON Schema")
    schema.add_argument(
        "kind", choices=["task", "result", "batch", "compare"], nargs="?", default="task"
    )
    for cmd in (run, batch, compare, schema):
        cmd.add_argument("-o", "--output", type=Path, help="Write JSON to this file instead of stdout")
    return run, batch, compare


def run_si(args, emit, distinct):
    from .schema import load_task, schema_for

    if args.command == "si-schema":
        emit(schema_for(args.kind), args.output)
        return 0

    from .analysis import solve
    from .export import write_touchstone

    tasks = [args.left, args.right] if args.command == "si-compare" else [args.task]
    jobs = [load_task(p) for p in tasks]
    boards = [p.parent / j.kicad.path for j, p in zip(jobs, tasks, strict=True) if j.kicad]
    spec = getattr(args, "spec", None)
    ts = getattr(args, "touchstone", None)
    inputs = [*tasks, *boards, *([spec] if spec else [])]
    # Two candidates may legitimately reference the same source board.
    distinct(args.output, ts)
    for source in inputs:
        distinct(source, args.output, ts)
    if ts and ts.suffix.lower() != f".s{2 * jobs[0].lines}p":
        raise ValueError("Touchstone extension must match port count (.s2p or .s4p)")
    if args.command == "si":
        result = solve(jobs[0], base_dir=args.task.parent)
        if ts and result["status"] == "ok":
            write_touchstone(result, ts)
    elif args.command == "si-batch":
        from .variants import batch

        result = batch(jobs[0], decode(spec.read_bytes()), base_dir=args.task.parent)
    else:
        from .variants import compare

        result = compare(
            *jobs, decode(spec.read_bytes()), base_dirs=(args.left.parent, args.right.parent)
        )
    emit(result, args.output)
    return 0 if result["status"] == "ok" else 3
