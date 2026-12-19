"""Command bindings for deliberately local, port-defined return models."""

from pathlib import Path

from ..contract import decode


def add_loop_commands(commands):
    run = commands.add_parser("loop", help="Local excess inductance of a slot or a via return section")
    run.add_argument("task", type=Path)
    run.add_argument("--fields", action="store_true", help="Include spatial samples in the JSON result")
    batch = commands.add_parser("loop-batch", help="Evaluate independent local features")
    batch.add_argument("spec", type=Path)
    compare = commands.add_parser("loop-compare", help="Compare like-for-like slot or via geometries")
    compare.add_argument("left", type=Path)
    compare.add_argument("right", type=Path)
    compare.add_argument("spec", type=Path)
    observe = commands.add_parser(
        "loop-observe", help="Check a paired prediction against calibrated .s2p files"
    )
    observe.add_argument("prediction", type=Path)
    observe.add_argument("spec", type=Path)
    schema = commands.add_parser("loop-schema", help="Local model JSON contracts")
    schema.add_argument(
        "kind", choices=("task", "result", "batch", "compare", "observe"), nargs="?", default="task"
    )
    for cmd in (run, batch, compare, observe, schema):
        cmd.add_argument("-o", "--output", type=Path, help="Write JSON to this file instead of stdout")


def run_loop(args, emit, distinct):
    from .schema import BatchSpec, load_job, schema_for

    if args.command == "loop-schema":
        emit(schema_for(args.kind), args.output)
        return 0
    from .evaluate import solve
    from .variants import batch, compare

    if args.command == "loop-observe":
        from .observe import Observation, observe

        distinct(args.prediction, args.spec, args.output)
        config = Observation.model_validate(decode(args.spec.read_bytes()))
        for row in [*config.pairs, *config.zero_controls]:
            for item in (row.left, row.right):
                distinct(args.spec.parent / item.path, args.output)
        report = observe(decode(args.prediction.read_bytes()), config, base_dir=args.spec.parent)
        emit(report, args.output)
        return 0 if report["status"] == "ok" else 3

    if args.command == "loop":
        tasks = [args.task]
    else:
        distinct(args.output, args.spec)
        spec = decode(args.spec.read_bytes())
        if args.command == "loop-compare":
            tasks = [args.left, args.right]
        else:
            request = BatchSpec.model_validate(spec)
            tasks = [args.spec.parent / row.path if row.path else args.spec for row in request.cases]
    jobs = []
    for index, path in enumerate(tasks):
        distinct(path, args.output)
        inline = request.cases[index].task if args.command == "loop-batch" else None
        job = inline or load_job(path)
        if hasattr(job.geometry, "path"):
            distinct(path.parent / job.geometry.path, args.output)
        jobs.append(job)
    if args.command == "loop":
        report = solve(jobs[0], base_dir=tasks[0].parent, fields=args.fields)
    elif args.command == "loop-compare":
        report = compare(*jobs, spec, base_dirs=[path.parent for path in tasks])
    else:
        report = batch(jobs, request, base_dirs=[path.parent for path in tasks])
    emit(report, args.output)
    return 0 if report["status"] == "ok" else 3
