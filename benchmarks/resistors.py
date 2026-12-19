"""Analytical balanced bridge, fresh boards and an intentionally incomplete shunt model."""

from __future__ import annotations

import csv
import json
from hashlib import sha256
from pathlib import Path

from pcbphys.contract import decode
from pcbphys.evaluate import solve
from pcbphys.tolerance import prepare_resistors, resistor_limits

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
TABLE = ROOT / "validation/results/kelvin.csv"


def analytic(ra, rb, amps):
    """Each leg has two lumped resistors, a uniform strip and a midpoint sense."""
    trace = 1.724e-8 / 35e-6 * 10 / 2
    bottom = 0.001
    a, b = ra + trace + bottom, rb + trace + bottom
    ia, ib = amps * b / (a + b), amps * a / (a + b)
    return [(bottom + trace / 2) * (ia - ib), ia * (ra - 0.001)]


def bridge(basis, spec):
    job = decode((EX / "bridge.json").read_bytes())
    bound = resistor_limits(basis, spec)
    values = [
        (row["resistance_ohm"]["RA"], row["resistance_ohm"]["RB"], row["targets"])
        for row in bound["corners"]
    ]
    values.extend((a, b, None) for a, b in [(0.001, 0.001), (0.000947, 0.001041), (0.001074, 0.000932)])
    checks = []
    for ra, rb, corner in values:
        job["resistors"][0]["resistance_ohm"] = ra
        job["resistors"][1]["resistance_ohm"] = rb
        report = solve(job).report
        if report["status"] != "ok":
            raise ArithmeticError("Fresh bridge extraction abstained")
        case = next(c for c in report["cases"] if c["id"] == "drive")
        actual = [case["observation_v"]["differential"], case["kelvin"]["arm_a"]["error_v"]]
        exact = analytic(ra, rb, 2.0)
        if max(abs(x - y) for x, y in zip(actual, exact)) > 1e-13:
            raise ArithmeticError("Fresh extraction disagrees with bridge law")
        if corner:
            for v, row in zip(exact, corner):
                low, high = row["worst_abs_interval_v"]
                if not low <= abs(v) <= high:
                    raise ArithmeticError("Closed form outside updated energy interval")
        checks.append(
            {
                "resistance_ohm": {"RA": ra, "RB": rb},
                "direct_result_sha256": report["result_sha256"],
                "direct_voltage_v": actual,
                "analytic_voltage_v": exact,
                "corner_intervals_v": [row["worst_abs_interval_v"] for row in corner]
                if corner
                else None,
            }
        )
    return checks


def device_control():
    # Deliberately ideal two-terminal device. Copper dimensions below affect
    # the drive voltage but NOT the voltage between ideal shunt ends.
    data = decode((EX / "kelvin.json").read_bytes())
    data["temperature_c"] = 25
    data["name"] = "ULRG3-2512-0M50-FLFSLT, ideal two-terminal null hypothesis only"
    data["probes"] = []
    data["observations"] = data["observations"][:1]
    data["observations"][0]["kelvin"]["reference_ohm"] = 0.0005
    data["resistors"] = data["resistors"][:1]
    data["resistors"][0].update(
        resistance_ohm=0.0005, source="ADI Analog Dialogue 46-06, Table 1 nominal"
    )
    data["cases"] = [{"id": "reference", "currents_a": {"drive": 20.0}}]
    spec = {
        "format": "pcbphys.dc.resistor-range/1",
        "source": "ADI Optimize High-Current Sensing Accuracy, ULRG3-2512-0M50-FLFSLT, 0.5 mOhm +/-1%. No pads or solder in device model.",
        "resistance_ohm": {"SHUNT": [0.000495, 0.000505]},
        "operating": {
            "format": "pcbphys.dc.range/1",
            "currents_a": {"drive": [20.0, 20.0]},
            "targets": [
                {"kind": "observation", "id": "terminal"},
                {"kind": "kelvin_error", "id": "terminal"},
            ],
        },
    }
    basis = prepare_resistors(data, spec)
    limits = resistor_limits(basis, spec)
    lo, hi = [x * 1e3 for x in limits["targets"][0]["signed_outer_interval_v"]]
    if lo > 9.9 or hi < 10.1 or hi - lo > 0.200001:
        raise ArithmeticError("Inconsistent two-terminal control")
    comparisons = []
    with TABLE.open("r", encoding="utf-8-sig", newline="") as src:
        for row in csv.DictReader(src):
            v = float(row["observed_mV"])
            comparisons.append(
                {
                    "footprint": row["footprint"],
                    "sense": row["sense"],
                    "published_mv": v,
                    "outside_ideal_range": not lo <= v <= hi,
                    "signed_distance_to_ideal_range_mv": v - min(hi, max(lo, v)),
                }
            )
    return {
        "scope": "Two-terminal device-only null hypothesis. No ADI layout reconstruction, fitting, measurement uncertainty or blind validation.",
        "paper": "https://www.analog.com/media/en/analog-dialogue/volume-46/number-2/articles/optimize-high-current-sensing-accuracy.pdf",
        "table_sha256": sha256(TABLE.read_bytes()).hexdigest(),
        "source_pdf_sha256": "f017781d6f3930cc1d52459849011d8d06829d5236112466d93346c4c3ae1413",
        "table": "Table 1, previously transcribed as validation/results/kelvin.csv",
        "task": data,
        "basis": basis,
        "limits": limits,
        "ideal_outer_interval_mv": [lo, hi],
        "readings": comparisons,
        "outside_count": sum(x["outside_ideal_range"] for x in comparisons),
    }


def run():
    job = decode((EX / "bridge.json").read_bytes())
    spec = decode((EX / "ranges/bridge.resistance").read_bytes())
    basis = prepare_resistors(job, spec)
    control = device_control()
    return {
        "bridge_basis": basis,
        "bridge_limits": resistor_limits(basis, spec),
        "resistor_check": {
            "code_sha256": basis["enclosure"]["provenance"]["code_sha256"],
            "bridge_targets": ["differential", "arm_a Kelvin error"],
            "bridge_fresh_solves": bridge(basis, spec),
            "device_only_control": control,
        },
    }


if __name__ == "__main__":
    results = run()
    dest = ROOT / "artifacts/bounds"
    dest.mkdir(parents=True, exist_ok=True)
    for label, data in results.items():
        (dest / (label + ".json")).write_text(
            json.dumps(data, sort_keys=True, allow_nan=False, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
    r = results["resistor_check"]
    print(
        "Fresh bridge solves",
        len(r["bridge_fresh_solves"]),
        "outside device-only interval",
        r["device_only_control"]["outside_count"],
        flush=True,
    )
