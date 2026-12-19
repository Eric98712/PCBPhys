"""Run repository checks and optionally repeat KiCad checks in a temporary copy."""

from __future__ import annotations

import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
from xml.etree import ElementTree

from pcbphys.caprange import code_hash as caprange_code_hash
from pcbphys.coupling import code_hash as coupling_code_hash
from pcbphys.evaluate import _code_hash
from pcbphys.eye.analysis import eye_code_hash
from pcbphys.feedback import code_hash as feedback_code_hash
from pcbphys.feedback.stream import code_hash as candidate_code_hash
from pcbphys.jlceda import _code_hash as jlceda_code_hash
from pcbphys.loads import code_hash as loads_code_hash
from pcbphys.loops.evaluate import loop_code_hash
from pcbphys.pdn.analysis import _code_hash as pdn_code_hash
from pcbphys.physics import code_hash as physics_code_hash
from pcbphys.review import code_hash as review_code_hash
from pcbphys.s4p import code_hash as s4p_code_hash
from pcbphys.si.analysis import si_code_hash
from pcbphys.stream import stream_code_hash

ROOT = Path(__file__).resolve().parents[1]


def command(*args, folder=ROOT):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONIOENCODING="utf-8")
    return subprocess.run(
        list(map(str, args)),
        check=True,
        cwd=folder,
        env=env,
        capture_output=True,
        encoding="utf-8",
        errors="replace",
    ).stdout


def run(kicad=None):
    paths = ["src", "tests", "tools", "benchmarks", "examples/compare_routes.py"]
    paths.extend(path.relative_to(ROOT) for path in (ROOT / "examples").rglob("generate.py"))
    with tempfile.TemporaryDirectory(prefix="pcbphys-qa-") as tmp:
        folder = Path(tmp)
        xml = folder / "tests.xml"
        pytest = command(sys.executable, "-m", "pytest", "-q", f"--junitxml={xml}")
        print(pytest.splitlines()[-1], flush=True)
        tests = list(ElementTree.parse(xml).getroot().iter("testcase"))
        if not tests or any(
            len(case) and any(n.tag in {"skipped", "error", "failure"} for n in case) for case in tests
        ):
            raise ArithmeticError("At least one skipped or failed release test")
        for options in (["check"], ["format", "--check"]):
            print(command(sys.executable, "-m", "ruff", *options, *paths).strip(), flush=True)
        print(command(sys.executable, "-m", "pip", "check").strip(), flush=True)
        boards = {}
        if kicad:
            for source in sorted((ROOT / "examples").rglob("*.kicad_pcb")):
                copy = folder / source.stem
                shutil.copytree(
                    source.parent, copy, ignore=shutil.ignore_patterns("*.kicad_prl", "*.lck")
                )
                report = copy / "quality.drc-report"
                command(
                    kicad,
                    "pcb",
                    "drc",
                    "--format",
                    "json",
                    "--severity-all",
                    "--exit-code-violations",
                    "-o",
                    report,
                    copy / source.name,
                    folder=copy,
                )
                d = json.loads(report.read_bytes())
                if d["violations"] or d["unconnected_items"]:
                    raise ArithmeticError("DRC findings on " + source.name)
                boards[source.name] = {
                    "version": d["kicad_version"],
                    "pcb_sha256": sha256(source.read_bytes()).hexdigest(),
                    "violations": 0,
                    "unconnected": 0,
                    "ignored_checks": [x["key"] for x in d["ignored_checks"]],
                }
                print(f"DRC OK {source.name}", flush=True)
    core = os.environ.get("PCBPHYS_TEST_CORE")
    return {
        **(
            {"core_backend": "cpp17/core1:" + sha256(Path(core).read_bytes()).hexdigest()}
            if core
            else {}
        ),
        "status": "ok",
        "code_sha256": _code_hash(),
        "si_code_sha256": si_code_hash(),
        "loop_code_sha256": loop_code_hash(),
        "stream_code_sha256": stream_code_hash(),
        "caprange_code_sha256": caprange_code_hash(),
        "coupling_code_sha256": coupling_code_hash(),
        "feedback_code_sha256": feedback_code_hash(),
        "candidate_code_sha256": candidate_code_hash(),
        "loads_code_sha256": loads_code_hash(),
        "s4p_code_sha256": s4p_code_hash(),
        "eye_code_sha256": eye_code_hash(),
        "pdn_code_sha256": pdn_code_hash(),
        "physics_code_sha256": physics_code_hash(),
        "jlceda_code_sha256": jlceda_code_hash(),
        "review_code_sha256": review_code_hash(),
        "python": platform.python_version(),
        "tools": {
            k: version(k)
            for k in ["pytest", "ruff", "pydantic", "numpy", "scipy", "shapely", "jsonschema"]
        },
        "pytest_passed": len(tests),
        "ruff_lint": True,
        "ruff_format": True,
        "requirements": True,
        "kicad_drc": boards,
        "scope": "Software tests and any listed native DRC checks. No hardware approval.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kicad-cli", type=Path)
    parser.add_argument("-o", type=Path)
    args = parser.parse_args()
    try:
        report = run(args.kicad_cli.resolve() if args.kicad_cli else None)
    except subprocess.CalledProcessError as error:
        print(error.stdout, error.stderr, file=sys.stderr)
        raise SystemExit(error.returncode) from error
    text = json.dumps(report, allow_nan=False, indent=2) + "\n"
    if args.o:
        args.o.write_text(text, encoding="utf-8")
    else:
        print(text)


if __name__ == "__main__":
    main()
