"""Repeat the original stepped coupon with 8 cells per dielectric and either PEC thickness.

Run this stand-alone script from the same openEMS environment as slot_coupon_fdtd.
The original generator and all settings except spatial refinement are unchanged.
"""

from __future__ import annotations

import argparse
import json
from hashlib import sha256
from pathlib import Path

import slot_coupon_fdtd as fixture

CASES = {"thick8": (8, 0.035), "sheet8": (8, 0.0)}


def run(label, cut, threads, dest):
    fixture.CASES[label] = CASES[label]
    fixture.run(label, cut, threads, dest)
    path = dest / (label + ("_slot.json" if cut else "_solid.json"))
    result = json.loads(path.read_bytes())
    result["refinement_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
    path.write_text(json.dumps(result, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*", help="One or more of " + ", ".join(CASES))
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--out", type=Path, default=fixture.OUT)
    opt = parser.parse_args()
    if not 1 <= opt.threads <= 64:
        parser.error("Use 1 to 64 threads")
    for key in opt.cases or CASES:
        if key not in CASES:
            parser.error("Unknown scenario " + key)
        for aperture in (False, True):
            run(key, aperture, opt.threads, opt.out.resolve())
