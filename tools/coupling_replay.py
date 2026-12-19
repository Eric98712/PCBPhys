"""Regenerate public two-line examples, schemas, native checks, and numerical comparisons."""

from __future__ import annotations

import argparse
import shutil
import subprocess
import tempfile
from io import BytesIO
from pathlib import Path

import numpy as np
from benchmarks import coupling_multiport, coupling_reference, coupling_wave
from benchmarks.external import coupling_spice
from jsonschema import Draft202012Validator

from pcbphys.contract import decode
from pcbphys.coupling import CouplingTask, code_hash, solve
from pcbphys.coupling.export import accepted_arrays, write_touchstone
from pcbphys.coupling.report import RESULT
from pcbphys.stackup import inspect_board
from pcbphys.stream import Evaluator, result_schema
from pcbphys.stream.__main__ import run
from tools.multilayer_replay import ROOT, read, sha, signed, write

EX = ROOT / "examples/coupling"
OUT = ROOT / "artifacts/coupling"
REF = OUT / "reference"
REJECT = ("inner-6-gap", "partial-4-slot")
ACCEPT = (*coupling_spice.CASES, "intrinsic")
EXPECTED = {"ok": 8, "abstain": 2, "invalid": 0, "total": 10, "cache_hits": 0, "cache_misses": 10}


def tasks(folder=EX):
    return {p.stem: read(p) for p in sorted(folder.glob("*.json"))}


def solve_all(folder=EX):
    items = tasks(folder)
    if set(items) != set(ACCEPT + REJECT):
        raise ValueError("Changed public examples")
    reports = {}
    for key, task in items.items():
        r = solve(task, base_dir=folder)
        if key in REJECT:
            if r["status"] != "abstain" or r["quality"]["reasons"] != ["reference_gap"]:
                raise ValueError("A reference cut was not rejected " + key)
        elif r["status"] != "ok":
            raise ValueError((key, r["quality"]))
        RESULT.validate_python(r)
        reports[key] = r
    return reports


def stream(coated=False):
    out = BytesIO()
    source = EX / ("coating.jsonl" if coated else "tasks.jsonl")
    counts = run(BytesIO(source.read_bytes()), out, Evaluator(EX.parent, cache_size=0))
    expected = dict(EXPECTED, total=3, ok=2, abstain=1, cache_misses=3) if coated else EXPECTED
    if counts != expected:
        raise ValueError(counts)
    data = out.getvalue()
    check = Draft202012Validator(result_schema())
    for row in data.splitlines():
        check.validate(decode(row))
    return data


def _save_network(report, path):
    # Public exporter refuses to overwrite. Allow replacement only of a previous
    # generated example bearing the expected producer and format header.
    if path.exists() and (
        path.is_symlink() or not path.read_bytes().startswith(b"! PCBPhys lossless quasi-TEM,")
    ):
        raise FileExistsError(path)
    with tempfile.TemporaryDirectory(dir=OUT) as d:
        fresh = Path(d) / path.name
        write_touchstone(report, fresh)
        fresh.replace(path)


def regenerate(reports):
    OUT.mkdir(exist_ok=True, parents=True)
    REF.mkdir(exist_ok=True, parents=True)
    write(ROOT / "docs/coupling.task.schema.json", CouplingTask.model_json_schema())
    write(ROOT / "docs/coupling.result.schema.json", RESULT.json_schema())
    for name, r in reports.items():
        write(OUT / (name + ".json"), r)
        if r["sweep"]:
            _save_network(r, OUT / (name + ".s4p"))
        print(name, r["status"], flush=True)
    (OUT / "evaluations.jsonl").write_bytes(stream())
    (OUT / "coating.jsonl").write_bytes(stream(coated=True))


def touchstone(reports):
    import skrf

    rows = {}
    for name in coupling_spice.CASES:
        r = reports[name]
        path = OUT / (name + ".s4p")
        f, s = accepted_arrays(r)
        actual = skrf.Network(str(path))
        np.testing.assert_array_equal(actual.f, f)
        np.testing.assert_allclose(actual.s, s, rtol=0, atol=2e-15)
        np.testing.assert_allclose(actual.z0, r["reference_ohm"], rtol=0, atol=1e-12)
        rows[name] = {"points": len(f), "sha256": sha(path), "max_s_abs": float(abs(actual.s - s).max())}
    return signed({"format": "pcbphys.coupling.interchange/1", "skrf": skrf.__version__, "cases": rows})


def native_check(cli, reports):
    """Read, refill, DRC and save *disposable* copies, then compare the full complex grid."""
    boards = {}
    with tempfile.TemporaryDirectory(prefix="pcbphys coupling ") as d:
        folder = Path(d)
        dest = folder / "boards"
        shutil.copytree(
            EX / "boards", dest, ignore=shutil.ignore_patterns("*.lck", "*.kicad_prl", "__pycache__")
        )
        for src in sorted((EX / "boards").glob("*.kicad_pcb")):
            board = dest / src.name
            log = folder / (src.stem + ".drc.json")
            cmd = [
                str(cli),
                "pcb",
                "drc",
                "--severity-all",
                "--format",
                "json",
                "--exit-code-violations",
                "--refill-zones",
                "--save-board",
                "-o",
                str(log),
                str(board),
            ]
            subprocess.run(cmd, cwd=folder, check=True, stdout=subprocess.DEVNULL)
            m = read(log)
            a, b = inspect_board(src), inspect_board(board)
            if (
                m["violations"]
                or m["unconnected_items"]
                or any(a[k] != b[k] for k in ("gaps", "layers", "face_to_face_mm"))
            ):
                raise ValueError("KiCad round trip " + src.stem)
            r = reports[src.stem]
            updated = solve(read(EX / (src.stem + ".json")), base_dir=folder)
            if (
                updated["status"] != r["status"]
                or updated["quality"]["reasons"] != r["quality"]["reasons"]
            ):
                raise ValueError("Conversion changed the gate")
            delta = None
            if r["sweep"]:
                f, s = accepted_arrays(r)
                other_f, other_s = accepted_arrays(updated)
                np.testing.assert_array_equal(f, other_f)
                np.testing.assert_allclose(s, other_s, rtol=0, atol=1e-10)
                for k in ("integrated_cm_pf", "integrated_lm_nh", "max_k_c", "max_k_l"):
                    np.testing.assert_allclose(
                        updated["metrics"][k], r["metrics"][k], rtol=1e-9, atol=1e-13
                    )
                delta = float(abs(s - other_s).max())
            else:
                np.testing.assert_allclose(
                    updated["quality"]["coordinates_mm"], r["quality"]["coordinates_mm"], atol=1e-4
                )
            boards[src.stem] = {
                "version": m["kicad_version"],
                "before": sha(src),
                "after": sha(board),
                "copper_count": b["copper_count"],
                "violations": 0,
                "unconnected": 0,
                "original_result_sha256": r["result_sha256"],
                "status": updated["status"],
                "reasons": updated["quality"]["reasons"],
                "max_s_abs": delta,
            }
    return signed(
        {
            "format": "pcbphys.coupling.kicad/1",
            "code_sha256": code_hash(),
            "boards": boards,
            "scope": "KiCad refill and save, DRC, decisions and S samples. No hardware.",
        }
    )


def four_drives(reports):
    from tools import s4p_replay

    out = coupling_multiport.benchmark(reports)
    with tempfile.TemporaryDirectory(dir=REF) as tmp:
        folder = Path(tmp)
        for key in coupling_wave.CASES:
            path = folder / (key + "-fdtd.s4p")
            dest = REF / path.name
            if dest.is_symlink() or (
                dest.exists() and not dest.read_bytes().startswith(coupling_multiport.HEADER.encode())
            ):
                raise FileExistsError(dest)
            path.write_bytes(coupling_multiport.network_bytes(out, key))
        coupling_multiport.verify_files(out, folder)
        for key in coupling_wave.CASES:
            path = folder / (key + "-fdtd.s4p")
            path.replace(REF / path.name)
    write(REF / "multiport.json", out)
    print("S4P comparison", s4p_replay.generate(out, reports), flush=True)
    print("Four drives", out["summary"], flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kicad-cli", type=Path)
    p.add_argument(
        "--references", action="store_true", help="Check archived P2, ngspice and Touchstone records"
    )
    p.add_argument("--fullwave", action="store_true", help="Check the six port-1 openEMS launches")
    p.add_argument(
        "--multiport", action="store_true", help="Recover four ports from 24 archived openEMS launches"
    )
    p.add_argument("--feedback", action="store_true", help="Evaluate 2D spacing and overlap variations")
    p.add_argument("--timing", action="store_true", help="Benchmark changing requests in one process")
    args = p.parse_args()
    r = solve_all()
    regenerate(r)
    if args.kicad_cli:
        out = native_check(args.kicad_cli.resolve(strict=True), r)
        write(REF / "native.json", out)
        print("KiCad", len(out["boards"]), flush=True)
    if args.references:
        write(REF / "touchstone.json", touchstone(r))
        for name, out in (
            ("direct", coupling_reference.benchmark(read(REF / "p2.json"), r)),
            ("ngspice", coupling_spice.benchmark(r)),
        ):
            write(REF / (name + ".json"), out)
            print(name, out["summary"], flush=True)
        from benchmarks import coupling_extent, coupling_ranking, coupling_refinement, coupling_survey

        coupling_ranking.rebuild()
        survey = coupling_survey.benchmark()
        write(coupling_survey.RESULT, survey)
        print("Fixed transfer survey", survey["summary"], flush=True)
        retry = coupling_refinement.benchmark(survey)
        write(coupling_refinement.DEST, retry)
        print("Higher resolution on abstentions", retry["summary"], flush=True)
        expanded = coupling_extent.benchmark(survey)
        write(coupling_extent.DEST, expanded)
        print("Surface domain check", expanded["summary"], flush=True)
    if args.fullwave:
        out = coupling_wave.benchmark(r)
        write(REF / "fullwave.json", out)
        print("Full wave", out["summary"], flush=True)
    if args.multiport:
        four_drives(r)
    if args.feedback or args.timing:
        from benchmarks import coupling_feedback

        if args.feedback:
            write(OUT / "variations.json", coupling_feedback.variations())
        if args.timing:
            out = coupling_feedback.benchmark()
            write(OUT / "timing.json", out)
            print("Timing", out["summary"], flush=True)


if __name__ == "__main__":
    main()
