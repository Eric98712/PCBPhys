"""Check four DC plates with two unrelated discretizations and boundary drives."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from pcbphys.evaluate import solve

from .reference_fvm import FIXTURE_NAMES, get_fixture, solve_reference


def fixture_job(name: str, edge_mm: float, levels: int = 1) -> dict:
    """Construct JSON-compatible rectangles directly, leaving unions to the adapter."""
    f = get_fixture(name)
    sheet = {"layer": "Cu", "net": "plate"}
    length = f["length_mm"]
    return {
        "format": "pcbphys.dc/1",
        "name": name,
        "layers": [{"id": "Cu", "z_mm": 0, "thickness_um": f["thickness_um"]}],
        "material": {"rho20_ohm_m": f["rho_ohm_m"], "alpha_per_k": 0, "source": "Fixed reference sheet"},
        "copper": [
            {**sheet, "outline_mm": [[a, b], [c, b], [c, d], [a, d]]} for a, b, c, d in f["rects_mm"]
        ],
        "contacts": [
            {**sheet, "id": "F+", "edge_mm": [[0, 0], [0, 6]]},
            {**sheet, "id": "F-", "edge_mm": [[length, 0], [length, 6]]},
        ],
        "probes": [
            {**sheet, "id": label, "at_mm": xy} for label, xy in zip(["S+", "S-"], f["probes_mm"])
        ],
        "ports": [{"id": "drive", "positive": "F+", "negative": "F-"}],
        "observations": [{"id": "sense", "positive": "S+", "negative": "S-"}],
        "settings": {"max_edge_mm": edge_mm, "levels": levels},
    }


def run() -> dict:
    runs = {}
    for name in FIXTURE_NAMES:
        finite_element = []
        finite_volume = []
        for step in (0.5, 0.25, 0.125, 0.0625):
            analysis = solve(fixture_job(name, step))
            level = analysis.report["quality"]["levels"][0]
            if not level["checks"]["passed"]:
                raise ArithmeticError(f"FEM consistency check failed on {name}")
            finite_element.append(
                {
                    "max_edge_mm": step,
                    "nodes": level["mesh_nodes"],
                    "area_mm2": level["copper_area_mm2"],
                    "drive_ohm": analysis.report["z_ohm"][0][0],
                    "transfer_ohm": analysis.report["h_ohm"][0][0],
                    "max_kcl_a_per_unit_a": level["checks"]["max_kcl_a_per_unit_a"],
                    "power_mismatch": level["checks"]["max_power_mismatch_normalized"],
                    "drive_interval_ohm": analysis.report["cases"][0]["power_interval_w"],
                }
            )
        for step in (0.25, 0.125, 0.0625, 0.03125):
            fvm = solve_reference(name, step)
            if max(fvm["energy_error_rel"], fvm["current_error_rel"]) > 1e-7:
                raise ArithmeticError(f"FVM conservation failed on {name}")
            finite_volume.append(fvm)
        a, b = finite_element[-1], finite_volume[-1]
        if abs(a["area_mm2"] - b["area_mm2"]) > 1e-8:
            raise ArithmeticError(f"Different copper area on {name}")
        delta_pct = {key: 100 * (a[key] / b[key] - 1) for key in ("drive_ohm", "transfer_ohm")}
        runs[name] = {"fem": finite_element, "fvm": finite_volume, "fine_delta_percent": delta_pct}
        print(
            f"{name:13s}  FEM {a['drive_ohm'] * 1e3:.7f} / {a['transfer_ohm'] * 1e3:.7f} mOhm"
            f"   vs FVM {b['drive_ohm'] * 1e3:.7f} / {b['transfer_ohm'] * 1e3:.7f} mOhm"
            f"   {delta_pct['drive_ohm']:+.5f}%  {delta_pct['transfer_ohm']:+.5f}%",
            flush=True,
        )
    return {
        "scope": "Numerical cross-check only; neither method is hardware ground truth",
        "provenance": analysis.report["provenance"]["code_sha256"],
        "fixtures": runs,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--output", type=Path, default=Path("artifacts/crosscheck.json"))
    args = parser.parse_args()
    result = run()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    worst = max(
        abs(v) for case in result["fixtures"].values() for v in case["fine_delta_percent"].values()
    )
    if worst > 0.5:
        raise SystemExit("Fine-grid cross-method discrepancy exceeds 0.5% regression threshold.")


if __name__ == "__main__":
    main()
