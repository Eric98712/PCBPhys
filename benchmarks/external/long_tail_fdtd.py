"""Explore the failed uniform-slot moment check with a longer time cap.

Only the time cap changes relative to the 900 MHz fixture.
Run after slow_pulse_fdtd.py. Use the same relative layout in a working copy.
"""

from __future__ import annotations

import argparse
import json
import tempfile
from contextlib import chdir
from pathlib import Path

import CSXCAD
import numpy as np
import openEMS
import slow_pulse_fdtd as base

OUT = base.REF / "tail-fdtd"
CASES = ("base2_solid", "base2_slot")
CAP_S = 30e-9
STEPS = 200000


def run(name, dest, threads):
    root = base.REF / "slow-fdtd"
    earlier = root / f"{name}.json"
    prior = json.loads(earlier.read_bytes())
    if prior["script_sha256"] != base.digest(base.__file__) or prior["time_limit_s"] != base.MAX_TIME:
        raise ValueError("Need an unmodified 10 ns parent record")
    dest.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=dest, prefix="trial_") as folder:
        path = Path(folder).resolve()
        driver = openEMS.openEMS(
            NrTS=STEPS, EndCriteria=base.END_CRITERIA, MaxTime=CAP_S, OverSampling=200
        )
        cs, meta = base.build(name, driver)
        xml = path / "model.xml"
        driver.Write2XML(str(xml))
        spatial = base.compare_space(xml, name)
        if meta != prior["geometry"] or spatial != prior["original_xml_sha256"]:
            raise ArithmeticError("Changed parent fixture")
        print("Starting", name, meta["cells"], flush=True)
        with chdir(path):
            rc = driver.Run(str(path), numThreads=threads, verbose=0, dump_statistics=True)
        if rc:
            raise RuntimeError(f"openEMS failed with {rc}")
        stats = [
            float(row.split("%")[0]) for row in (path / "openEMS_stats.txt").read_text().splitlines()
        ]
        if int(stats[0]) != np.prod(meta["cells"]) or stats[3] <= base.MAX_TIME:
            raise ArithmeticError("Invalid mesh or insufficient record length")
        result = {
            "format": "pcbphys.loop.long-tail/1",
            "case": name,
            "geometry": meta,
            "script_sha256": base.digest(__file__),
            "parent_json_sha256": base.digest(earlier),
            "parent_script_sha256": base.digest(base.__file__),
            "xml_sha256": base.digest(xml),
            "openems": openEMS.__version__,
            "csxcad": CSXCAD.__version__,
            "time_step_s": stats[1],
            "iterations": int(stats[2]),
            "actual_time_s": stats[3],
            "end_criteria": base.END_CRITERIA,
            "time_limit_s": CAP_S,
            "cutoff_hz": base.CUTOFF,
            "probes": {},
        }
        for key in ("port_ut_1", "port_it_1"):
            series = np.loadtxt(path / key, comments="%")
            if not np.all(np.isfinite(series)) or not np.max(abs(series[:, 1])) > 0:
                raise ArithmeticError("Invalid probe " + key)
            result["probes"][key] = series.tolist()
        (dest / (name + ".xml")).write_bytes(xml.read_bytes())
        (dest / (name + ".json")).write_text(
            json.dumps(result, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8", newline="\n"
        )
        print("Finished", name, stats[2], "steps", stats[3], "s", flush=True)
        del cs, driver


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cases", nargs="*", help="One or more of " + ", ".join(CASES))
    cli.add_argument("--threads", type=int, default=3)
    cli.add_argument("--out", type=Path, default=OUT)
    args = cli.parse_args()
    if not 1 <= args.threads <= 64:
        cli.error("Use 1 to 64 threads")
    for case in args.cases or CASES:
        if case not in CASES:
            cli.error("Unknown control " + case)
        run(case, args.out.resolve(), args.threads)
