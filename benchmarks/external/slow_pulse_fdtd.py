"""Repeat two-cell fixtures with a 900 MHz pulse to test transient truncation.

Run as a script in the isolated openEMS environment. Only time-domain settings
differ. Compare the full XML spatial model to the short pulse before running.
The geometries come from the independent FDTD scripts, with no PCBPhys imports.
"""

from __future__ import annotations

import argparse
import json
import tempfile
from contextlib import chdir
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET

import CSXCAD
import loop_fdtd
import numpy as np
import openEMS
import slot_coupon_fdtd
import via_fdtd

REF = Path(__file__).resolve().parents[2] / "artifacts/loop/reference"
CASES = {
    "near2": via_fdtd,
    "skew2": via_fdtd,
    "double2": via_fdtd,
    "far2": via_fdtd,
    "base2_solid": loop_fdtd,
    "base2_slot": loop_fdtd,
    "thick2_solid": slot_coupon_fdtd,
    "thick2_slot": slot_coupon_fdtd,
}
CUTOFF = 900e6
MAX_TIME = 10e-9
END_CRITERIA = 1e-9
STEPS = 200000


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def build(name, driver):
    family = CASES[name]
    if family is via_fdtd:
        cs, meta = family.geometry(driver, name[:-1], 2)
    elif family is loop_fdtd:
        cs, meta = family.geometry("base2", name.endswith("_slot"), driver)
    else:
        cs, meta = family.geometry(driver, "thick2", name.endswith("_slot"))
    driver.SetGaussExcite(0, CUTOFF)
    return cs, meta


def compare_space(model, name):
    original = CASES[name].OUT / (name + ".xml")
    new = ET.parse(model).getroot()
    old = ET.parse(original).getroot()
    # Random material display colours have no role in the field equations.
    for root in (old, new):
        for tag in ("FillColor", "EdgeColor"):
            for color in root.iter(tag):
                color.attrib.clear()
    if any(
        ET.tostring(new.find(path)) != ET.tostring(old.find(path))
        for path in ("ContinuousStructure", "FDTD/BoundaryCond")
    ):
        raise ArithmeticError("Changed spatial model " + name)
    if float(new.find("FDTD/Excitation").attrib["fc"]) != CUTOFF:
        raise ArithmeticError("Excitation replacement failed")
    return digest(original)


def run(name, threads, dest):
    dest.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest, prefix="trial_") as folder:
        path = Path(folder).resolve()
        driver = openEMS.openEMS(
            NrTS=STEPS, EndCriteria=END_CRITERIA, MaxTime=MAX_TIME, OverSampling=200
        )
        cs, meta = build(name, driver)
        xml = path / "model.xml"
        driver.Write2XML(str(xml))
        reference = compare_space(xml, name)
        print("Starting", name, meta["cells"], flush=True)
        with chdir(path):
            rc = driver.Run(str(path), numThreads=threads, verbose=0, dump_statistics=True)
        if rc:
            raise RuntimeError(f"openEMS failed with {rc}")
        stats = [
            float(row.split("%")[0]) for row in (path / "openEMS_stats.txt").read_text().splitlines()
        ]
        if int(stats[0]) != np.prod(meta["cells"]) or stats[3] < 2e-9:
            raise ArithmeticError("Invalid mesh or incomplete pulse")
        result = {
            "format": "pcbphys.loop.slow-pulse/1",
            "case": name,
            "geometry": meta,
            "geometry_script_sha256": digest(CASES[name].__file__),
            "script_sha256": digest(__file__),
            "original_xml_sha256": reference,
            "xml_sha256": digest(xml),
            "openems": openEMS.__version__,
            "csxcad": CSXCAD.__version__,
            "time_step_s": stats[1],
            "iterations": int(stats[2]),
            "actual_time_s": stats[3],
            "end_criteria": END_CRITERIA,
            "time_limit_s": MAX_TIME,
            "cutoff_hz": CUTOFF,
            "probes": {},
        }
        for p in (1, 2) if CASES[name] is via_fdtd else (1,):
            for field in ("ut", "it"):
                key = f"port_{field}_{p}"
                values = np.loadtxt(path / key, comments="%")
                if not np.all(np.isfinite(values)) or np.max(abs(values[:, 1])) <= 0:
                    raise ArithmeticError("Invalid " + key)
                result["probes"][key] = values.tolist()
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
    cli.add_argument("--out", type=Path, default=REF / "slow-fdtd")
    args = cli.parse_args()
    if not 1 <= args.threads <= 64:
        cli.error("Use 1 to 64 threads")
    for case in args.cases or CASES:
        if case not in CASES:
            cli.error("Unknown control " + case)
        run(case, args.threads, args.out.resolve())
