"""Controlled movement of the two stripline ports. The central probes stay fixed.

The original benchmark is retained verbatim. This supplementary experiment
changes only the longitudinal extent and the available decay time. The reducer
also considers exactly the first 2.5 ns of each new record.
"""

from __future__ import annotations

import argparse
import json
import tempfile
from contextlib import chdir
from hashlib import sha256
from pathlib import Path

import numpy as np

if __package__:
    from . import multilayer_fdtd as base
else:
    import multilayer_fdtd as base

OUT = base.OUT.parent / "launch-fdtd"
TRIALS = (
    (6, "middle", 30),
    (6, "middle", 24),
    (6, "middle", 42),
    (4, "middle", 30),
    (6, "fine", 30),
    (6, "dense", 30),
)


def geometry(n, mode, mesh, half, solver):
    cs, names, meta = base.geometry(n, mode, mesh, solver)
    dx = meta["dx_mm"]
    nx = round(half / dx)
    if nx * dx != half or half <= meta["half_mm"]:
        raise ValueError("Port must be on an exterior mesh plane")
    x = np.arange(-nx - 2, nx + 3) * dx
    cs.GetGrid().SetLines(0, x)
    shifted = []
    for prim in cs.GetAllPrimitives():
        name = prim.GetProperty().GetName()
        if name in names:
            continue
        if not (name in {"strip", "lower", "side_and_upper"} or name.startswith("port_")):
            raise ValueError("Unexpected geometry " + name)
        for get, put in ((prim.GetStart, prim.SetStart), (prim.GetStop, prim.SetStop)):
            pt = get().copy()
            if abs(pt[0]) < meta["half_mm"] - 1e-8:
                raise ArithmeticError("Cannot move an internal primitive")
            pt[0] = np.copysign(half + (2 * dx if name in {"lower", "side_and_upper"} else 0), pt[0])
            put(pt)
        shifted.append(name)
    if len(shifted) != 10 or len(names) != 12 or cs.GetGrid().GetQtyLines(0) != len(x):
        raise ArithmeticError("Incomplete port displacement")
    meta["half_mm"] = half
    meta["cells"][0] = len(x)
    return cs, names, meta


def run(n, mode, mesh, half, dest, threads):
    label = f"buried-{n}-{mode}-{mesh}-x{half}"
    dest.mkdir(parents=True, exist_ok=True)
    limit = 7.5e-9 if half == 42 else 5e-9
    with tempfile.TemporaryDirectory(dir=dest, prefix="trial_") as tmp:
        trial = Path(tmp).resolve()
        solver = base.openEMS.openEMS(NrTS=400000, EndCriteria=base.END, MaxTime=limit, OverSampling=24)
        cs, names, meta = geometry(n, mode, mesh, half, solver)
        xml = trial / "model.xml"
        solver.Write2XML(str(xml))
        with chdir(trial):
            rc = solver.Run(str(trial), numThreads=threads, verbose=0, dump_statistics=True)
        del cs, solver
        if rc:
            raise RuntimeError(f"openEMS failed with {rc}")
        stats = [
            float(row.split("%")[0]) for row in (trial / "openEMS_stats.txt").read_text().splitlines()
        ]
        if int(stats[0]) != np.prod(meta["cells"]) or stats[3] < 2.49e-9:
            raise ArithmeticError("Incomplete port-displacement experiment")
        signals = {}
        for name in names:
            data = np.loadtxt(trial / name, comments="%")
            if not np.isfinite(data).all() or np.max(abs(data[:, 1])) == 0:
                raise ArithmeticError(name)
            clock = f"t_{name[0]}"
            if not np.array_equal(signals.setdefault(clock, data[:, 0]), data[:, 0]):
                raise ArithmeticError("Probes within a field must share a clock")
            signals[name] = data[:, 1]
        samples = dest / (label + ".npz")
        np.savez_compressed(samples, **signals)
        result = {
            "format": "pcbphys.multilayer.launch-fdtd/1",
            "case": label,
            "geometry": meta,
            "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "base_script_sha256": sha256(Path(base.__file__).read_bytes()).hexdigest(),
            "xml_sha256": sha256(xml.read_bytes()).hexdigest(),
            "npz_sha256": sha256(samples.read_bytes()).hexdigest(),
            "openems": base.openEMS.__version__,
            "csxcad": base.CSXCAD.__version__,
            "time_step_s": stats[1],
            "iterations": int(stats[2]),
            "actual_time_s": stats[3],
            "reached_time_limit": bool(stats[3] >= limit - 1.5 * stats[1]),
            "end_criteria": base.END,
            "time_limit_s": limit,
        }
        (dest / (label + ".xml")).write_bytes(xml.read_bytes())
        (dest / (label + ".json")).write_text(
            json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n",
            encoding="utf8",
            newline="\n",
        )
        print(label, meta["cells"], int(stats[2]), "steps", flush=True)


if __name__ == "__main__":
    options = {f"{n}-{mesh}-x{half}": (n, mesh, half) for n, mesh, half in TRIALS}
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trials", nargs="+", choices=options, default=list(options))
    p.add_argument("--mode", nargs="+", choices=base.MODES, default=list(base.MODES))
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--threads", type=int, default=3)
    args = p.parse_args()
    if not 1 <= args.threads <= 64:
        p.error("Use 1 to 64 threads")
    for key in args.trials:
        n, mesh, half = options[key]
        for mode in args.mode:
            run(n, mode, mesh, half, args.out.resolve(), args.threads)
