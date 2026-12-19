"""Rebuild multilayer evidence. Native tools run only if requested explicitly."""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import tempfile
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from time import perf_counter_ns

import numpy as np
from jsonschema import Draft202012Validator

from pcbphys import caprange, loops, si
from pcbphys.contract import decode, digest
from pcbphys.evaluate import solve_file as solve_dc
from pcbphys.si.analysis import _cached
from pcbphys.si.export import write_touchstone
from pcbphys.si.variants import compare
from pcbphys.stackup import inspect_board
from pcbphys.stream import Evaluator, result_schema, stream_code_hash
from pcbphys.stream.__main__ import run
from pcbphys.transition import RESULT, TransitionTask, screen
from tools.si_replay import ROOT, read, write

EX = ROOT / "examples/multilayer"
OUT = ROOT / "artifacts/multilayer"
REF = OUT / "reference"
REJECT = {
    "buried-6-gap": "reference_gap",
    "buried-6-mixed": "reference_net_mismatch",
    "surface-4-gap": "reference_gap",
    "transition-hop-6-mixed": "reference_net_change",
    "transition-buried-6": "reference_unresolved",
}
SI = ("buried-4", "buried-6", "buried-6-wide", "surface-4", "surface-6")
DC = ("supply-4", "supply-4-shell", "supply-6", "supply-6-shell")
RANGES = ("buried-6", "buried-6-wide")
CODE = "pcbphys.multilayer"


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def signed(body):
    return {**body, "result_sha256": digest(body)}


def compute(path):
    task = read(path)
    family = task["format"].split(".")[1].split("/")[0]
    if family == "dc":
        r = solve_dc(path).report
    elif family == "si":
        r = si.solve_file(path)
    elif family == "transition":
        r = screen(task, base_dir=path.parent)
    elif family == "loop":
        r = loops.solve_file(path, fields=True)
    else:
        raise ValueError("Unknown task family")
    reason = REJECT.get(path.stem)
    if r["status"] != ("abstain" if reason else "ok") or r["quality"]["reasons"] != (
        [reason] if reason else []
    ):
        raise ArithmeticError(f"Unexpected result {path.name} {r['quality']}")
    return family, r


def mixed(ex=EX):
    test = BytesIO((ex / "evaluations.jsonl").read_bytes())
    result = BytesIO()
    stats = run(test, result, Evaluator(ex))
    if stats["invalid"] or stats["total"] != 15 or stats["abstain"] != 4:
        raise ArithmeticError(stats)
    blob = result.getvalue()
    validator = Draft202012Validator(result_schema())
    for line in blob.splitlines():
        r = decode(line)
        validator.validate(r)
        if (r["id"] in REJECT) != (r["status"] == "abstain"):
            raise ValueError(r["id"])
    return stats, blob


def regenerate():
    OUT.mkdir(exist_ok=True, parents=True)
    REF.mkdir(exist_ok=True, parents=True)
    write(ROOT / "docs/transition.task.schema.json", TransitionTask.model_json_schema())
    write(ROOT / "docs/transition.result.schema.json", RESULT.json_schema())
    for n in (4, 6):
        write(OUT / f"stackup-{n}.json", inspect_board(EX / f"boards/buried-{n}.kicad_pcb"))
    for p in sorted(EX.glob("*.json")):
        family, r = compute(p)
        write(OUT / p.name, r)
        if family == "si" and r["status"] == "ok":
            write_touchstone(r, OUT / (p.stem + ".s4p"))
        print(p.stem, r["status"], flush=True)
    for name in RANGES:
        r = caprange.solve_file(EX / (name + ".range"))
        if r["status"] != "ok":
            raise ArithmeticError(name)
        write(OUT / ("caprange-" + name + ".json"), r)
    write(OUT / "compare.json", compare_cases())
    stats, blob = mixed()
    (OUT / "evaluations.jsonl").write_bytes(blob)
    print("JSON Lines", stats, flush=True)


def compare_cases():
    job = {"format": "pcbphys.si.compare/1", "metric": "loaded_far_peak_v", "margin": 1.0e-5}
    return compare(*(read(EX / (k + ".json")) for k in RANGES), job, base_dirs=(EX, EX))


def _native_vector(family, r):
    if r["status"] != "ok":
        return []
    if family == "dc":
        return np.r_[np.ravel(r["z_ohm"]), np.ravel(r["h_ohm"])].tolist()
    if family == "transition":
        return [
            r["metrics"][k] for k in ("count", "stub_count", "longest_stub_mm", "max_nearest_return_mm")
        ]
    if family == "loop":
        return [r["metrics"]["value_nh"], *sorted(r["metrics"]["return_fractions"].values())]
    return [r["metrics"][k] for k in sorted(r["metrics"])]


def native_check(cli):
    """Refill and save only temporary copies, then repeat all jobs using the current KiCad syntax."""
    with tempfile.TemporaryDirectory(prefix="pcbphys multilayer ") as tmp:
        dst = Path(tmp) / "examples"
        shutil.copytree(EX, dst, ignore=shutil.ignore_patterns("*.lck", "*.kicad_prl", "__pycache__"))
        checks = {}
        report = Path(tmp) / "report.json"
        for src in sorted((EX / "boards").glob("*.kicad_pcb")):
            copy = dst / "boards" / src.name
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
                str(report),
                str(copy),
            ]
            subprocess.run(cmd, cwd=dst, check=True, stdout=subprocess.DEVNULL)
            meta = read(report)
            before, after = inspect_board(src), inspect_board(copy)
            if (
                meta["violations"]
                or meta["unconnected_items"]
                or any(before[k] != after[k] for k in ("gaps", "layers", "face_to_face_mm"))
            ):
                raise ArithmeticError(f"KiCad roundtrip failed on {src.name}")
            checks[src.stem] = {
                "version": meta["kicad_version"],
                "before": sha(src),
                "after": sha(copy),
                "copper_count": after["copper_count"],
                "violations": 0,
                "unconnected": 0,
            }
            print("Native KiCad", src.stem, flush=True)
        rows = {}
        for path in sorted(EX.glob("*.json")):
            original = read(OUT / path.name)
            family, converted = compute(dst / path.name)
            a, b = (np.asarray(_native_vector(family, r)) for r in (original, converted))
            if a.shape != b.shape or not np.allclose(a, b, rtol=1e-7, atol=1e-11):
                raise ArithmeticError(f"Metrics changed on KiCad save {path.name} {a} {b}")
            rows[path.stem] = {
                "status": converted["status"],
                "input_sha256": sha(path),
                "original_result_sha256": original["result_sha256"],
                "reasons": converted["quality"]["reasons"],
                "original": a.tolist(),
                "resaved": b.tolist(),
            }
        body = {
            "format": CODE + ".native/1",
            "code_sha256": stream_code_hash(),
            "boards": checks,
            "tasks": rows,
            "scope": "KiCad refill + save of disposable copies only. Compare status, stack and selected numerical outputs. No hardware.",
        }
        return signed(body)


def timing(repeats=7):
    rows = {}
    for name in ("surface-4", "buried-6", "transition-hop-6", "barrel-6-near-2", "supply-6"):
        request = {"id": name, "path": name + ".json"}
        service = Evaluator(EX)
        times = {}
        for kind in ("cold_section", "reuse_field", "repeat_result"):
            if kind == "cold_section" and name not in SI:
                continue
            worker = service if kind == "repeat_result" else Evaluator(EX, cache_size=0)
            worker.evaluate(request)
            clock = []
            for _ in range(repeats if kind != "repeat_result" else 100):
                if kind == "cold_section":
                    _cached.cache_clear()
                start = perf_counter_ns()
                row = worker.evaluate(request)
                clock.append((perf_counter_ns() - start) * 1.0e-6)
                if row["status"] != "ok":
                    raise ArithmeticError(name)
            if kind == "repeat_result" and worker.hits != 100:
                raise ArithmeticError("Cache identity")
            times[kind] = {
                "n": len(clock),
                "median_ms": float(np.median(clock)),
                "p95_ms": float(np.percentile(clock, 95)),
                "min_ms": min(clock),
                "samples_ms": clock,
            }
        rows[name] = {
            "timings": times,
            "input_sha256": sha(EX / (name + ".json")),
            "evaluation_sha256": row["evaluation_sha256"],
        }
    return signed(
        {
            "format": CODE + ".timing/1",
            "code_sha256": stream_code_hash(),
            "tasks": rows,
            "versions": service.provenance,
            "threads": {
                key: os.environ.get(key)
                for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")
            },
            "scope": "In-process Evaluator including reading JSON and board bytes. Section and result reuse measured separately. Excludes process startup and serialization to stdout.",
        }
    )


def references():
    from benchmarks import multilayer_dc as copper
    from benchmarks import multilayer_launch as launch
    from benchmarks import multilayer_modes as modes
    from benchmarks import multilayer_reference as triangles
    from benchmarks import multilayer_sampling as sampling
    from benchmarks import multilayer_via as via
    from benchmarks import multilayer_wave as wave
    from benchmarks import multilayer_window_fields as window_fields
    from benchmarks.external import multilayer_spice as spice

    for name, module in [
        ("dc", copper),
        ("triangles", triangles),
        ("sampling", sampling),
        ("ngspice", spice),
        ("fullwave", wave),
        ("launch", launch),
        ("modes", modes),
        ("via", via),
        ("window-fields", window_fields),
    ]:
        result = module.benchmark()
        write(REF / (name + ".json"), result)
        print(name, result.get("summary", "ok"), flush=True)


def build_viewer():
    from tools.multilayer_view import assemble, render

    data = assemble()
    write(OUT / "summary.json", data)
    (OUT / "index.html").write_text(render(data), encoding="utf-8", newline="\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kicad-cli", type=Path)
    p.add_argument("--references", action="store_true")
    p.add_argument("--timing", action="store_true")
    p.add_argument("--viewer-only", action="store_true")
    p.add_argument("--reports-only", action="store_true")
    opt = p.parse_args()
    if opt.viewer_only and (opt.reports_only or opt.references or opt.timing or opt.kicad_cli):
        p.error("Use --viewer-only alone")
    if not opt.viewer_only:
        regenerate()
    if opt.kicad_cli:
        write(REF / "native.json", native_check(opt.kicad_cli.resolve(strict=True)))
    if opt.references:
        references()
    if opt.timing:
        write(OUT / "timing.json", timing())
    if not opt.reports_only:
        build_viewer()


if __name__ == "__main__":
    main()
