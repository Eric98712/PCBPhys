"""Local magnetostatic return-path models for an aperture and a group of barrels."""

from __future__ import annotations

from pathlib import Path


def solve(task, *, base_dir: str | Path = ".", fields: bool = False):
    from .evaluate import solve as evaluate

    return evaluate(task, base_dir=base_dir, fields=fields)


def solve_file(path: str | Path, *, fields: bool = False):
    from .schema import load_job

    return solve(load_job(path), base_dir=Path(path).parent, fields=fields)


def solve_many(tasks, *, base_dir: str | Path = "."):
    """Evaluate a mapping of case IDs to independent tasks without intermediate files."""
    from .schema import BatchSpec
    from .variants import batch

    request = BatchSpec.model_validate(
        {
            "format": "pcbphys.loop.batch/1",
            "cases": [{"id": name, "task": task} for name, task in tasks.items()],
        }
    )
    return batch([row.task for row in request.cases], request, base_dirs=[base_dir] * len(request.cases))


def compare(left, right, spec, *, base_dirs=(".", ".")):
    from .variants import compare as paired

    return paired(left, right, spec, base_dirs=base_dirs)
