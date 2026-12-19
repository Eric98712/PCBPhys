"""Build the offline, read-only review of five included EasyEDA Pro coupons."""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import subprocess
from copy import deepcopy
from pathlib import Path

from pcbphys.contract import digest
from pcbphys.jlceda import load_task, read_board, solve, solve_file
from pcbphys.jlceda.geometry import polygon
from pcbphys.jlceda.reader import mm
from pcbphys.pdn import impedance
from pcbphys.review import json_for_html
from pcbphys.review.stream import Reviewer, run

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "examples/jlceda"
TEMPLATE = ROOT / "tools/review_inspector.html"
CASES = ("step", "control", "plane", "pair", "slot")


def _pcb_geometry(board):
    def contour(path):
        return [list(x) for x in polygon(path).exterior.coords]

    return {
        "outline": next(contour(row["path"]) for _, row in board.rows("POLY") if row["layerId"] == 11),
        "planes": [
            {"layer": item["layerId"], "shape": contour(item["path"][0]), "net": item["netName"]}
            for _, item in board.rows("FILL")
        ],
        "lines": [
            {
                "uuid": uid,
                "net": row["netName"],
                "layer": row["layerId"],
                "start": [mm(row["startX"]), mm(row["startY"])],
                "end": [mm(row["endX"]), mm(row["endY"])],
                "width": mm(row["width"]),
            }
            for uid, row in board.rows("LINE")
        ],
    }


def _compact(name, report):
    board = read_board(SOURCE / "Probe/Probe.eprj3", name.title())
    if board.board_sha256 != report["board"]["board_sha256"]:
        raise ValueError("Source changed while recording the demo")
    summary = {
        "name": report["name"],
        "status": report["status"],
        "verdict": report["verdict"],
        "markers": report["markers"],
        "board": report["board"],
        "result_sha256": report["result_sha256"],
        "drawing": _pcb_geometry(board),
    }
    if name == "slot":
        if report.get("reason") != "reference_gap":
            raise ValueError("Expected an unsupported gap")
        summary["reason"] = report["reason"]
    elif name == "plane":
        summary.update(ports=report["task"]["ports"], shunts=report["task"]["shunts"])
    else:
        summary.update(
            metrics=report["metrics"],
            sections=report["sections"],
            checks=report["checks"],
            mode=report["mode"],
            timing={
                k: report["eye"][k]
                for k in ("rate_bps", "ui_ps", "edge_10_90_ps", "incident_swing_v", "advance_ps")
            },
        )
    return summary


def _eyes(report):
    eye = report["eye"]
    n = eye["samples_per_ui"]
    if n % 128:
        raise ValueError("The display requires a multiple of 128 samples per UI")
    # Display only. All measurements and limits use the original solver arrays.
    return {
        "bits": eye["bits"],
        "samples_per_ui": 128,
        "mv": [round(v * 1000, 3) for v in eye["waveform_v"][:: n // 128]],
    }


def _corners(nominal):
    """Vary the declared branch model in memory. No PCB edits, optimization or export."""
    task = load_task(SOURCE / "plane.jlc").model_dump()
    variants = []
    for esl in (0.2, 0.48, 1.2):
        for cap in (60, 100, 140):
            d = deepcopy(task)
            part = next(x for x in d["analysis"]["shunts"] if x["id"] == "C2")
            part.update(l_nh=esl, c_nf=cap)
            r = nominal if esl == 0.48 and cap == 100 else solve(d, base_dir=SOURCE)
            if r["board"]["board_sha256"] != nominal["board"]["board_sha256"] or r["status"] != "ok":
                raise ValueError(
                    "Expected the same board and valid solution for every component scenario"
                )
            z = impedance(r["task"], [13e6])
            if not z.accepted:
                raise ValueError("13 MHz check did not converge")
            ids = [p["id"] for p in r["task"]["ports"]]
            drive = ids.index("LOAD")
            diagnostic = []
            for item in r["probes"]:
                obs = ids.index(item["observe"])
                mag = float(abs(z.z_ohm[0, obs, drive]) * 1000)
                bound = float(z.truncation_ohm[0, obs, drive] * 1000)
                target = item["curve"]["target_mohm"][0]
                if not all(x == target for x in item["curve"]["target_mohm"]):
                    raise ValueError("This demo requires a constant target")
                guard = 1e-8 + 1e-9 * max(target, mag)
                state = (
                    "pass"
                    if mag + bound + guard < target
                    else "fail"
                    if mag - bound - guard > target
                    else "inconclusive"
                )
                diagnostic.append(
                    {
                        "observe": item["observe"],
                        "target_mohm": target,
                        "worst_ratio": item["worst_ratio"],
                        "worst_hz": item["worst_hz"],
                        "peak_mohm": item["peak_mohm"],
                        "at_13mhz_mohm": mag,
                        "at_13mhz_bound_mohm": bound,
                        "at_13mhz_verdict": state,
                        "band_verdict": item["verdict"],
                        "excess_bands": item["sampled_excess_bands"],
                        "curve_mohm": [round(v, 7) for v in item["curve"]["abs_mohm"]],
                    }
                )
            variants.append(
                {
                    "l_nh": esl,
                    "c_nf": cap,
                    "probes": diagnostic,
                    "markers": r["markers"],
                    "frequency_hz": [round(v, 6) for v in r["frequency_hz"]],
                    "task_sha256": r["task_sha256"],
                    "result_sha256": r["result_sha256"],
                }
            )
    return variants


def collect(executable=None):
    before = {p: p.read_bytes() for p in (SOURCE / "Probe").rglob("*") if p.is_file()}
    reports = {name: solve_file(SOURCE / (name + ".jlc")) for name in CASES}
    data = {
        "cases": {name: _compact(name, r) for name, r in reports.items()},
        "variants": _corners(reports["plane"]),
    }
    for name in ("step", "control", "pair"):
        data["cases"][name]["eye"] = _eyes(reports[name])
    stats = {
        "format": "pcbphys.review.examples/1",
        "scope": "Five synthetic saved EasyEDA Pro coupons. No hardware measurement.",
        "cases": {
            name: {k: v for k, v in row.items() if k not in {"eye", "drawing"}}
            for name, row in data["cases"].items()
        },
        "fixed_layout_variants": [
            {
                **{k: v for k, v in item.items() if k not in {"frequency_hz", "probes"}},
                "probes": [
                    {k: v for k, v in probe.items() if k != "curve_mohm"} for probe in item["probes"]
                ],
            }
            for item in data["variants"]
        ],
    }
    if executable:
        header = subprocess.run([executable, "--help"], timeout=30, capture_output=True, check=True)
        version = header.stdout.decode("utf-8-sig").strip().splitlines()[0]
        if not any(name in version.lower() for name in ("jlceda pro", "easyeda pro")):
            raise ValueError("Unexpected CLI help header")
        stats["native_format"] = {
            "version": version,
            "checks": {
                name: read_board(SOURCE / "Probe/Probe.eprj3", name.title()).validate(executable)
                for name in CASES
            },
        }
        data["native_format"] = stats["native_format"]
    out = io.BytesIO()
    totals = run(io.BytesIO((SOURCE / "review.jsonl").read_bytes()), out, Reviewer(SOURCE.parent))
    if totals != {"ok": 6, "abstain": 1, "invalid": 0, "fail": 3, "total": 7}:
        raise ValueError(f"Unexpected mixed review results: {totals}")
    if before != {p: p.read_bytes() for p in (SOURCE / "Probe").rglob("*") if p.is_file()}:
        raise ValueError("Project snapshot changed during read-only evaluation")
    view = TEMPLATE.read_text(encoding="utf8")
    if view.count("__REVIEW_DATA__") != 1:
        raise ValueError("Review template must contain one data slot")
    page = view.replace("__REVIEW_DATA__", json_for_html(data)).encode("utf8")
    stats.update(
        mixed_reviews=totals,
        board_bytes_unchanged=True,
        index_sha256=hashlib.sha256(page).hexdigest(),
        batch_sha256=hashlib.sha256(out.getvalue()).hexdigest(),
        generator_sha256=hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
        template_sha256=hashlib.sha256(TEMPLATE.read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
    )
    stats["result_sha256"] = digest(stats)
    return stats, out.getvalue(), page


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-with", help="Trusted lceda-pro or easyeda-pro executable")
    parser.add_argument("--out", type=Path, default=ROOT / "run" / "review")
    args = parser.parse_args()
    out = args.out.resolve()
    if out.is_relative_to(SOURCE.resolve()) or out.is_relative_to((ROOT / "src").resolve()):
        raise ValueError("Choose a detached report directory")
    dest = [out / name for name in ("index.html", "results.json", "review.jsonl")]
    if any(p.is_symlink() or (p.exists() and (not p.is_file() or p.stat().st_nlink > 1)) for p in dest):
        raise ValueError("Refusing link or non-file report paths")
    info, rows, page = collect(args.check_with)
    out.mkdir(parents=True, exist_ok=True)
    for path, data in zip(
        dest,
        (page, (json.dumps(info, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode(), rows),
        strict=True,
    ):
        path.write_bytes(data)
    print(dest[0])
    print(info["mixed_reviews"])


if __name__ == "__main__":
    main()
