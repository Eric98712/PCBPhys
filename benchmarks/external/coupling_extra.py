"""Independent openEMS launches for the staggered coupon.

Preserve the original port-1 script byte-for-byte. Use exactly its geometry,
mesh, run length and probes, changing only the active lumped excitation. The
coarse run includes the two reverse launches to test x-reflection explicitly.
"""

from __future__ import annotations

import argparse
import json
import tempfile
from contextlib import chdir
from hashlib import sha256
from pathlib import Path

import CSXCAD
import numpy as np
import openEMS
from benchmarks.external import coupling_fdtd as first


def checksum(file):
    return sha256(Path(file).read_bytes()).hexdigest()


class Drive:
    def __init__(self, engine, port):
        self.engine = engine
        self.port = port
        self.seen = []

    def __getattr__(self, name):
        return getattr(self.engine, name)

    def AddLumpedPort(self, number, *args, **kwargs):
        if kwargs["excite"] != int(number == 1):
            raise ValueError("Unexpected original excitation")
        self.seen.append(number)
        kwargs["excite"] = int(number == self.port)
        return self.engine.AddLumpedPort(number, *args, **kwargs)


def run(case, mesh, port, threads, dest):
    key = f"{case}-{mesh}-p{port}"
    dest.mkdir(parents=True, exist_ok=True)
    main = dest / (key + ".json")
    result_path = dest / (key + ".npz")
    model_path = dest / (key + ".xml")
    if any(p.exists() for p in (main, result_path, model_path)):
        raise FileExistsError("Select a fresh output directory for " + key)
    hashes = {"script_sha256": checksum(__file__), "geometry_script_sha256": checksum(first.__file__)}
    with tempfile.TemporaryDirectory(dir=dest, prefix="trial_") as tmp:
        folder = Path(tmp).resolve()
        fdtd = openEMS.openEMS(NrTS=400000, EndCriteria=first.END, MaxTime=first.LIMIT, OverSampling=32)
        wrapper = Drive(fdtd, port)
        cs, geometry = first.setup(wrapper, case, mesh)
        if wrapper.seen != [1, 2, 3, 4]:
            raise RuntimeError("Wrong port order")
        xml = folder / "model.xml"
        fdtd.Write2XML(str(xml))
        print(key, "grid", geometry["grid_points"], flush=True)
        with chdir(folder):
            rc = fdtd.Run(str(folder), numThreads=threads, verbose=0, dump_statistics=True)
        del cs, wrapper, fdtd
        if rc:
            raise RuntimeError("openEMS failed with code " + str(rc))
        stats = [float(x.split("%")[0]) for x in (folder / "openEMS_stats.txt").read_text().splitlines()]
        if int(stats[0]) != np.prod(geometry["grid_points"]) or stats[3] < 3.65e-9:
            raise ArithmeticError("Incomplete simulation")
        if hashes != {
            "script_sha256": checksum(__file__),
            "geometry_script_sha256": checksum(first.__file__),
        }:
            raise RuntimeError("The solver driver changed during collection")
        data = {}
        for probe in ("ut", "it"):
            for i in range(1, 5):
                name = f"port_{probe}_{i}"
                a = np.loadtxt(folder / name, comments="%")
                if not np.isfinite(a).all() or not np.any(a[:, 1]) or not np.all(np.diff(a[:, 0]) > 0):
                    raise ArithmeticError(name)
                data[name] = a
        with result_path.open("xb") as handle:
            np.savez_compressed(handle, **data)
        with model_path.open("xb") as handle:
            handle.write(xml.read_bytes())
        result = {
            **hashes,
            "format": "pcbphys.coupling.extra-drive/1",
            "case": case,
            "geometry": geometry,
            "driven_port": port,
            "openems": openEMS.__version__,
            "csxcad": CSXCAD.__version__,
            "time_step_s": stats[1],
            "iterations": int(stats[2]),
            "actual_time_s": stats[3],
            "end_criteria": first.END,
            "time_limit_s": first.LIMIT,
            "reached_time_limit": bool(stats[3] >= first.LIMIT - 1.5 * stats[1]),
            "xml_sha256": checksum(model_path),
            "npz_sha256": checksum(result_path),
        }
        with main.open("x", encoding="utf8", newline="\n") as handle:
            handle.write(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")
        print(key, "saved", int(stats[2]), "steps", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", choices=first.MESH, nargs="+", default=list(first.MESH))
    parser.add_argument("--cases", choices=first.CASES, nargs="+", default=list(first.CASES))
    parser.add_argument("--ports", type=int, choices=(2, 3, 4), nargs="+")
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--out", type=Path, default=first.OUT)
    args = parser.parse_args()
    if not 1 <= args.threads <= 64:
        parser.error("Choose 1 to 64 threads")
    for level in args.mesh:
        for case in args.cases:
            for port in args.ports or ((2, 3, 4) if level == "coarse" else (2,)):
                run(case, level, port, args.threads, args.out.resolve())
