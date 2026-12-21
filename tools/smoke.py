"""Exercise an installed wheel outside the checkout with only runtime dependencies."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import platform
import subprocess
import sys
import sysconfig
import tempfile
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run(core=None) -> dict:
    python = sys.executable
    cli = Path(sysconfig.get_path("scripts")) / ("pcbphys.exe" if os.name == "nt" else "pcbphys")
    env = {k: v for k, v in os.environ.items() if k.upper() not in {"PYTHONPATH", "PYTHONHOME"}}
    env.update(PYTHONIOENCODING="utf-8", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    cases = {}
    with tempfile.TemporaryDirectory(prefix="pcbphys run ") as directory:
        work = Path(directory)

        def call(label, *args, expected=0, use_stdout=False):
            process = subprocess.run(
                list(map(str, args)),
                cwd=work,
                capture_output=True,
                encoding="utf-8",
                env=env,
                check=False,
            )
            if process.returncode != expected:
                raise RuntimeError(
                    f"{label} expected {expected}, got {process.returncode}. "
                    f"{process.stderr} {process.stdout[-800:]}"
                )
            cases[label] = process.returncode
            print(f"{label} [{expected}]", flush=True)
            return process.stderr if expected == 2 and not use_stdout else process.stdout

        def load(label, *args, expected=0):
            return json.loads(call(label, *args, expected=expected))

        def check(condition):
            if not condition:
                raise ValueError(f"Unexpected data for {list(cases)[-1]}")

        call("requirements", python, "-I", "-m", "pip", "check")
        site = Path(
            call(
                "installed_module", python, "-I", "-c", "import pcbphys;print(pcbphys.__file__)"
            ).strip()
        )
        check(site.is_relative_to(Path(sys.prefix)) and not site.is_relative_to(ROOT / "src"))
        check(call("version", cli, "--version").strip() == version("pcbphys"))
        check(load("schema", cli, "schema", "--result")["title"] == "PCBPhys DC result v1")
        examples = ROOT / "examples"
        demo = call("compare_routes", python, "-I", examples / "compare_routes.py")
        check(
            "8.225% -> 2.564%" in demo
            and "reference_gap on In1.Cu at (125, 76) mm" in demo
            and "load_reversal" in demo
        )
        eye_cli = (python, "-I", "-m", "pcbphys.eye")
        pdn_cli = (python, "-I", "-m", "pcbphys.pdn")
        jlc_cli = (python, "-I", "-m", "pcbphys.jlceda")
        review_cli = (python, "-I", "-m", "pcbphys.review")
        eye = load("eye_step", *eye_cli, "solve", examples / "eye/step.eye", "--summary")
        check(
            eye["status"] == "ok"
            and eye["verdict"] == "fail"
            and eye["eye"]["waveform_v"] is None
            and math.isclose(eye["metrics"]["height_v"], 0.92379, abs_tol=1e-4)
        )
        split = load("eye_split", *eye_cli, "solve", examples / "eye/split.eye", expected=3)
        check(split["status"] == "abstain" and split["metrics"] is None)
        for label, path, shape in (
            ("sections_step", "eye/step.eye", "3 1 50 0"),
            ("sections_inner", "eye/buried-6.eye", "1 2 50 0"),
            ("sections_jlc", "jlceda/step.jlc", "3 1 50 0"),
        ):
            rows = call(label, *eye_cli, "sections", examples / path).splitlines()
            check(rows[:2] == ["pcbphys.si.sections/1", shape])
            check(len(rows) == 4 + 3 * int(shape.split()[0]))
        check(not call("sections_gap", *eye_cli, "sections", examples / "jlceda/slot.jlc", expected=3))
        wrong = call(
            "eye_invalid_library",
            *eye_cli,
            "solve",
            examples / "eye/step.eye",
            "--native",
            examples / "eye/step.eye",
            expected=2,
        )
        check("trusted PCBPhys SI" in wrong)
        pdn = load("pdn_shared", *pdn_cli, "solve", examples / "pdn/shared.pdn", "--summary")
        check(
            pdn["verdict"] == "fail"
            and pdn["backend"] == "numpy"
            and 281.0 < pdn["probes"][1]["peak_mohm"] < 281.2
        )
        low = load("pdn_budget", *pdn_cli, "solve", examples / "pdn/budget.pdn", "--summary")
        check(low["verdict"] == "pass" and not low["markers"])
        jlc = examples / "jlceda"
        info = load("jlceda_inspect", *jlc_cli, "inspect", jlc / "Probe/Probe.eprj3", "--pcb", "Step")
        check(info["straight_copper"]["DATA"]["length_mm"] == 50.8)
        for name, verdict in [
            ("control", "pass"),
            ("step", "fail"),
            ("pair", "pass"),
            ("plane", "fail"),
            ("slot", "inconclusive"),
        ]:
            page = work / (name + ".html")
            report = load(
                "jlceda_" + name,
                *jlc_cli,
                "solve",
                jlc / (name + ".jlc"),
                "--html",
                page,
                expected=3 if name == "slot" else 0,
            )
            check(report["verdict"] == verdict and "PCBPhys" in page.read_text(encoding="utf-8"))
            if name == "step":
                check(
                    report["name"] == "四层板 · 中段线宽突变"
                    and report["board"]["board_sha256"] == info["board_sha256"]
                    and report["markers"][1]["locations"][0]["start_mm"] == [24.13, 24.13]
                )
            if name == "plane":
                check(report["markers"][1]["at_mm"] == [44.704, 38.608])
            if name == "slot":
                check(report["reason"] == "reference_gap")
        for kind in ("request", "result"):
            check(load("review_schema_" + kind, *review_cli, "--schema", kind)["type"] == "object")
        batch = call(
            "review_examples",
            *review_cli,
            "--root",
            examples,
            "--input",
            jlc / "review.jsonl",
            "--stats",
            expected=3,
        )
        reviews = [json.loads(line) for line in batch.splitlines()]
        check(
            len(reviews) == 7
            and sum(r["verdict"] == "fail" for r in reviews) == 3
            and reviews[-1]["status"] == "abstain"
            and reviews[-1]["metrics"] is None
            and reviews[1]["source"]["code_sha256"] == eye["provenance"]["code_sha256"]
            and reviews[3]["source"]["code_sha256"] == pdn["code_sha256"]
        )
        cap_cli = (python, "-I", "-m", "pcbphys.caprange")
        cap = load("caprange_narrow", *cap_cli, examples / "si/near100-pair.range")
        wide_cap = load("caprange_wide", *cap_cli, examples / "si/near100-wide.range")
        check(
            cap["status"] == wide_cap["status"] == "ok"
            and cap["metrics"]["worst_case_budget"] == "exceeded"
            and wide_cap["metrics"]["worst_case_budget"] == "within"
            and 2.7 < cap["metrics"]["peak_witness_pf"] < 2.9
            and cap["metrics"]["screened_floor_v"] > 1e-3 > wide_cap["metrics"]["screened_ceiling_v"]
            and cap["provenance"]["code_sha256"] == wide_cap["provenance"]["code_sha256"]
        )
        limited = cap["specification"]
        limited["max_intervals"] = 2
        limited["task"]["kicad"] = None
        limited["task"]["segments"] = [{"length_mm": 50, "width_mm": 0.4, "gap_mm": 0.3}]
        (work / "short.range").write_text(json.dumps(limited), encoding="utf-8")
        refused = load("caprange_abstain", *cap_cli, "short.range", expected=3)
        check(
            refused["quality"]["reasons"] == ["capacitance_subdivision_limit"]
            and refused["metrics"] is None
        )
        stream = (python, "-I", "-m", "pcbphys.stream")
        for kind in ("request", "result"):
            contract = load("stream_schema_" + kind, *stream, "--schema", kind)
            check(contract == json.loads((ROOT / f"docs/stream.{kind}.schema.json").read_bytes()))
        text = call(
            "stream_examples",
            *stream,
            "--root",
            examples,
            "--input",
            examples / "evaluations.jsonl",
            "--stats",
            expected=3,
        )
        rows = [json.loads(line) for line in text.splitlines()]
        check(len(rows) == 9 and sum(r["status"] == "ok" for r in rows) == 7)
        split_row = rows[4]
        check(
            split_row["status"] == "abstain"
            and split_row["metrics"] is None
            and split_row["quality"]["reasons"] == ["reference_gap"]
            and split_row["quality"]["coordinates_mm"] == [125, 76]
            and split_row["local_diagnostic"]["supplementary_only"]
            and 1.91 < split_row["local_diagnostic"]["metrics"]["value_nh"] < 1.93
            and rows[5]["evaluation_sha256"] == rows[-1]["evaluation_sha256"]
            and rows[7]["metrics"] is None
            and 0.047 < rows[3]["metrics"]["loaded_far_peak_v"] < 0.049
        )
        check(len({r["provenance"]["code_sha256"] for r in rows}) == 1)
        sampling = call(
            "stream_windows",
            *stream,
            "--root",
            examples,
            "--input",
            examples / "sampling-windows.jsonl",
        )
        voltage = [json.loads(line) for line in sampling.splitlines()]
        check(len(voltage) == 6 and all(r["status"] == "ok" for r in voltage))
        windows = [r["sampling"]["readings"][2] for r in voltage]
        check(
            [w["worst_case_budget"] for w in windows]
            == ["within", "within", "exceeded", "within", "within", "within"]
            and all(w["id"] == "late" for w in windows)
            and 1.59e-3 < windows[2]["worst_abs_v"] < 1.60e-3
            and 0.74e-3 < windows[5]["worst_abs_v"] < 0.75e-3
        )
        (work / "mixed.jsonl").write_bytes(
            b'bad-json\n{"id":"refused","path":"loop/via-missing.json"}\n'
            b'{"id":"recovered","path":"loop/via-ring.json"}\n'
        )
        mixed = call(
            "stream_recovery",
            *stream,
            "--root",
            examples,
            "--input",
            "mixed.jsonl",
            "--cache-size",
            "0",
            expected=2,
            use_stdout=True,
        )
        recovered = [json.loads(line) for line in mixed.splitlines()]
        check([r["status"] for r in recovered] == ["invalid", "abstain", "ok"])
        check(recovered[-1]["id"] == "recovered" and recovered[0]["metrics"] is None)
        coupling = examples / "coupling"
        for kind in ("task", "result"):
            flag = ["--result"] if kind == "result" else []
            schema = load("coupling_schema_" + kind, cli, "coupling-schema", *flag)
            check(schema == json.loads((ROOT / f"docs/coupling.{kind}.schema.json").read_bytes()))
        mutual = load("intrinsic", cli, "coupling", coupling / "intrinsic.json")
        check(
            mutual["reference_ohm"] is None
            and mutual["sweep"] is None
            and mutual["metrics"]["next"] is None
            and 0.090 < mutual["metrics"]["integrated_cm_pf"] < 0.091
        )
        four = load(
            "unequal_pair", cli, "coupling", coupling / "partial-4.json", "--touchstone", "staggered.s4p"
        )
        check(
            four["status"] == "ok"
            and four["metrics"]["line_lengths_mm"] == [12, 80]
            and 0.082 < four["metrics"]["next"]["peak_abs"] < 0.083
            and (work / "staggered.s4p").read_bytes().startswith(b"! PCBPhys lossless")
        )
        rejected = load("coupling_reject", cli, "coupling", coupling / "inner-6-gap.json", expected=3)
        check(rejected["metrics"] is None and rejected["quality"]["reasons"] == ["reference_gap"])
        comparison = (python, "-I", "-m", "pcbphys.feedback")
        options = ("--metric", "next", "--add-film", "0.015", "3.4", "Assumed 15 um")
        agreed = load(
            "spacing_agrees",
            *comparison,
            coupling / "partial-4.json",
            coupling / "partial-4-wide.json",
            *options,
        )
        check(agreed["status"] == "ok" and agreed["metrics"]["direction"] == "lower")
        reversal = load(
            "ordering_reverses",
            *comparison,
            coupling / "ranking/length-44.json",
            coupling / "ranking/length-46.json",
            *options,
            expected=3,
        )
        check(
            reversal["status"] == "abstain"
            and reversal["quality"]["reasons"] == ["scenario_reversal"]
            and reversal["metrics"] is None
            and reversal["code_sha256"] == agreed["code_sha256"]
        )
        proposals = (python, "-I", "-m", "pcbphys.feedback.stream")
        for kind in ("request", "result"):
            exported = load("proposal_schema_" + kind, *proposals, "--schema", kind)
            check(
                exported == json.loads((ROOT / f"docs/feedback.stream.{kind}.schema.json").read_bytes())
            )
        revs = coupling / "candidates"
        for label, base_name, source, arguments in (
            ("boards", "partial-4", "boards", options),
            (
                "boards-rc",
                "partial-4",
                "boards",
                ("--load", coupling / "loads/spacing.load", *options[2:]),
            ),
            (
                "boards-passive",
                "partial-4",
                "boards",
                ("--load", coupling / "loads/passive.load", *options[2:]),
            ),
            ("lengths", "ranking/length-44", "lengths", options),
            ("sections", "contiguous", "sections", ("--load", coupling / "loads/band.load")),
        ):
            directory_args = ("--boards", coupling / "boards") if source == "boards" else ()
            response = call(
                "proposals_" + label,
                *proposals,
                coupling / (base_name + ".json"),
                *arguments,
                *directory_args,
                "--input",
                revs / (source + ".jsonl"),
                "--stats",
                expected=3,
            )
            saved = ROOT / "artifacts/coupling/candidates" / (label + ".jsonl")
            actual_rows = [json.loads(line) for line in response.splitlines()]
            check(actual_rows == [json.loads(line) for line in saved.read_bytes().splitlines()])
        candidate_digest = actual_rows[0]["result"]["code_sha256"]
        check(actual_rows[1]["result"]["reasons"] == ["load_reversal"])
        bad_proposals = work / "recovery-proposals.jsonl"
        bad_proposals.write_bytes(b'{"id":"bad","sweep":{}}\n' + (revs / "sections.jsonl").read_bytes())
        tested = call(
            "proposal_recovery",
            *proposals,
            coupling / "contiguous.json",
            "--load",
            coupling / "loads/band.load",
            "--input",
            bad_proposals,
            expected=2,
            use_stdout=True,
        )
        check(
            [json.loads(line)["status"] for line in tested.splitlines()]
            == ["invalid", "ok", "abstain", "ok"]
        )
        receiver = (python, "-I", "-m", "pcbphys.loads")
        for kind, flag in (("task", ()), ("result", ("--result",))):
            schema = load("loads_schema_" + kind, *receiver, "--schema", *flag)
            check(schema == json.loads((ROOT / f"docs/loads.{kind}.schema.json").read_bytes()))
        disk = load(
            "passive_termination",
            *receiver,
            coupling / "partial-4.json",
            coupling / "loads/passive.load",
        )
        check(disk["status"] == "ok" and 0.031 < disk["metrics"]["worst"]["peak_v_per_v"] < 0.032)
        stable = load(
            "common_capacitor",
            *receiver,
            coupling / "partial-4.json",
            coupling / "loads/spacing.load",
            "--candidate",
            coupling / "partial-4-wide.json",
        )
        check(
            stable["metrics"]["direction"] == "lower"
            and stable["quality"]["diagnostics"]["unresolved_intervals"] == 0
        )
        changed = load(
            "load_reversal",
            *receiver,
            coupling / "contiguous.json",
            coupling / "loads/band.load",
            "--candidate",
            coupling / "separated.json",
            expected=3,
        )
        check(
            changed["quality"]["reasons"] == ["load_reversal"]
            and changed["metrics"] is None
            and 1.12 < changed["baseline"]["metrics"]["worst"]["c_pf"] < 1.13
        )
        no_ground = load(
            "load_gap",
            *receiver,
            coupling / "partial-4-slot.json",
            coupling / "loads/spacing.load",
            expected=3,
        )
        check(no_ground["metrics"] is None and "reference_gap" in no_ground["quality"]["reasons"])
        loads_digest = disk["code_sha256"]
        limit = load(
            "same_passive_termination",
            *receiver,
            coupling / "partial-4.json",
            coupling / "loads/passive.load",
            "--candidate",
            coupling / "partial-4-wide.json",
        )
        check(
            limit["metrics"]["direction"] == "never_higher"
            and 0.59 < limit["metrics"]["smaller_over_larger_max"] < 0.60
            and limit["code_sha256"] == loads_digest
        )
        check(all(x["code_sha256"] == loads_digest for x in (stable, changed, no_ground)))
        capture = (python, "-I", "-m", "pcbphys.s4p")
        for kind in ("request", "result"):
            schema = load("s4p_schema_" + kind, *capture, "--schema", kind)
            check(schema == json.loads((ROOT / f"docs/s4p.{kind}.schema.json").read_bytes()))
        evidence = ROOT / "artifacts/coupling"
        hashes = set()
        for metric in ("next", "fext"):
            saved = json.loads((evidence / f"reference/spacing-{metric}.json").read_bytes())
            observed = load(
                "observe_" + metric,
                *capture,
                evidence / "partial-4.json",
                evidence / "partial-4-wide.json",
                evidence / "reference/spacing.capture",
                "--metric",
                metric,
                expected=0 if saved["status"] == "ok" else 3,
            )
            check(
                observed == saved
                and observed["hardware_validation"] == "not_established"
                and observed["specification"]["provenance"] == "numerical"
                and not observed["provenance_verified"]
            )
            hashes.add(observed["code_sha256"])
        check(len(hashes) == 1)
        observation_digest = hashes.pop()
        for kind, flag in (("request", ()), ("result", ("--result",))):
            schema = load("resident_loads_" + kind, *receiver, "--stream", "--schema", *flag)
            check(schema == json.loads((ROOT / f"docs/loads.stream.{kind}.schema.json").read_bytes()))
        streamed = call(
            "resident_loads",
            *receiver,
            coupling / "partial-4.json",
            "--stream",
            "--candidate",
            coupling / "partial-4-wide.json",
            "--stats",
            "--input",
            coupling / "loads/requests.jsonl",
            expected=3,
        )
        rc, passive, declined, near = [json.loads(s) for s in streamed.splitlines()]
        check(
            rc["result"] == stable
            and passive["result"] == limit
            and declined["status"] == "abstain"
            and declined["result"]["metrics"] is None
            and near["status"] == "ok"
            and near["id"] == "近端对照"
            and near["result"]["metrics"]["direction"] == "never_higher"
        )
        mixed_loads = work / "mixed-loads.jsonl"
        mixed_loads.write_bytes(b"{\n" + (coupling / "loads/requests.jsonl").read_bytes())
        stream_recovery = call(
            "resident_loads_recovery",
            *receiver,
            coupling / "partial-4.json",
            "--stream",
            "--input",
            mixed_loads,
            expected=2,
            use_stdout=True,
        )
        check(
            [json.loads(x)["status"] for x in stream_recovery.splitlines()]
            == ["invalid", "ok", "ok", "abstain", "ok"]
        )
        batch_pairs = call(
            "stream_coupling",
            *stream,
            "--root",
            examples,
            "--input",
            coupling / "tasks.jsonl",
            expected=3,
        )
        pairs = [json.loads(line) for line in batch_pairs.splitlines()]
        check(
            len(pairs) == 10
            and sum(v["status"] == "ok" for v in pairs) == 8
            and all(v["family"] == "coupling" for v in pairs)
        )
        local_pairs = call(
            "stream_coupling_windows", *stream, "--input", ROOT / "artifacts/coupling/native-tasks.jsonl"
        )
        check(
            all(json.loads(line)["status"] == "ok" for line in local_pairs.splitlines())
            and len(local_pairs.splitlines()) == 7
        )
        coated = call(
            "coupling_coating",
            *stream,
            "--root",
            examples,
            "--input",
            coupling / "coating.jsonl",
            expected=3,
        )
        covered, spaced, buried = [json.loads(line) for line in coated.splitlines()]
        check(covered["metrics"]["integrated_cm_pf"] > 0.11 > spaced["metrics"]["integrated_cm_pf"])
        check(buried["quality"]["reasons"] == ["coating_requires_surface"] and buried["metrics"] is None)
        ml = examples / "multilayer"
        for kind in ("task", "result"):
            flag = ["--result"] if kind == "result" else []
            schema = load("transition_schema_" + kind, cli, "transition-schema", *flag)
            check(schema == json.loads((ROOT / f"docs/transition.{kind}.schema.json").read_bytes()))
        for layers, signal, differential in ((4, "In1.Cu", 79.40825), (6, "In2.Cu", 86.90874)):
            slug = f"buried-{layers}"
            stack = load("stack_" + slug, cli, "stackup", ml / f"boards/{slug}.kicad_pcb")
            check(
                stack["copper_count"] == layers
                and len(stack["gaps"]) == layers - 1
                and math.isclose(stack["face_to_face_mm"], 1.6, abs_tol=1e-8)
            )
            board = load("si_" + slug, cli, "si", ml / f"{slug}.json", "--touchstone", slug + ".s4p")
            check(
                board["geometry"]["signal_layer"] == signal
                and len(board["geometry"]["reference_layers"]) == 2
                and math.isclose(board["sections"][0]["differential_ohm"], differential, rel_tol=1e-6)
                and board["result_sha256"] in (work / (slug + ".s4p")).read_text("ascii")
            )
        hop = load("transition_6", cli, "transition", ml / "transition-hop-6.json")
        check(hop["metrics"]["count"] == 3 and hop["metrics"]["stub_count"] == 4)
        mid = hop["markers"][1]
        check(
            mid["layers"] == ["In1.Cu", "In3.Cu"]
            and [r["to_outer_face_mm"] for r in mid["stubs"]] == [0.2125, 0.8375]
            and math.isclose(mid["direct_returns"][0]["distance_mm"], 1.0)
        )
        missing = load(
            "transition_mixed", cli, "transition", ml / "transition-hop-6-mixed.json", expected=3
        )
        check(
            missing["quality"]["reasons"] == ["reference_net_change"]
            and missing["metrics"] is None
            and len(missing["markers"]) == 3
        )
        barrel = load("barrel_6", cli, "loop", ml / "barrel-6-near-2.json")
        check(
            barrel["geometry"]["layers"] == ["In2.Cu", "In3.Cu"]
            and 0.2090 < barrel["metrics"]["value_nh"] < 0.2091
        )
        supply = load("supply_6_shell", cli, "solve", ml / "supply-6-shell.json")
        check(0.005071 < supply["z_ohm"][0][0] < 0.005073 and len(supply["ports"]) == 5)
        quiet = load("caprange_buried", *cap_cli, ml / "buried-6.range")
        check(499.1e-6 < quiet["metrics"]["peak_upper_v"] < 499.3e-6)
        batch_ml = call(
            "stream_multilayer", *stream, "--root", ml, "--input", ml / "evaluations.jsonl", expected=3
        )
        outputs = [json.loads(line) for line in batch_ml.splitlines()]
        check(
            len(outputs) == 15
            and sum(r["status"] == "ok" for r in outputs) == 11
            and [r["id"] for r in outputs if r["status"] == "abstain" and r["metrics"] is None]
            == ["buried-6-gap", "buried-6-mixed", "transition-hop-6-mixed", "transition-buried-6"]
            and 423e-6 < outputs[5]["sampling"]["readings"][0]["worst_abs_v"] < 424e-6
        )
        helper = ROOT / "tools/line_windows.py"
        help_text = call("local_extractor_help", python, "-I", "-X", "utf8", helper, "--help")
        check("--inset-mm" in help_text and "--tasks-out" in help_text)
        tasks = ROOT / "artifacts/multilayer/native-tasks.jsonl"
        requests = [json.loads(s) for s in tasks.read_bytes().splitlines()]
        batch = call("stream_native_windows", *stream, "--input", tasks, "--stats")
        native_rows = [json.loads(line) for line in batch.splitlines()]
        check(
            len(native_rows) == len(requests) == 22
            and [x["id"] for x in native_rows] == [x["id"] for x in requests]
            and all(x["status"] == "ok" and x["provenance"]["board_sha256"] is None for x in native_rows)
            and sum(len(x["port_order"]) == 4 for x in native_rows) == 4
        )
        sample = work / "cm5.json"
        sample.write_text(json.dumps(requests[0]["task"]), encoding="utf8")
        extracted = load("local_s4p", cli, "si", sample, "--touchstone", work / "local.s4p")
        check(
            extracted["status"] == "ok"
            and math.isclose(extracted["sections"][0]["differential_ohm"], 104.69425, rel_tol=1e-5)
            and extracted["metrics"] == native_rows[0]["metrics"]
            and (work / "local.s4p").stat().st_size > 1000
        )
        local = examples / "loop"
        check(
            load("loop_schema", cli, "loop-schema", "result")["title"]
            == "PCBPhys local return result v1"
        )
        slot = load("loop_slot", cli, "loop", local / "slot.json")
        check(slot["status"] == "ok" and 1.91 < slot["metrics"]["value_nh"] < 1.93)
        via = load("loop_via", cli, "loop", local / "via-skew.json", "--fields")
        check(
            0.53 < via["metrics"]["value_nh"] < 0.54
            and len(via["fields"]["signed_current_per_rad"]) == 3
        )
        refused = load("loop_missing", cli, "loop", local / "via-missing.json", expected=3)
        check(refused["metrics"] is None and refused["quality"]["reasons"] == ["no_return_conductor"])
        family = load("loop_batch", cli, "loop-batch", local / "batch.json", expected=3)
        check(family["coverage"] == 0.75)
        for test, rc, verdict in [("via-add", 0, "right_lower"), ("via-uncertain", 3, "abstain")]:
            paired = load(
                "loop_" + test,
                cli,
                "loop-compare",
                local / "via-near.json",
                local / "via-double.json",
                local / (test + ".json"),
                expected=rc,
            )
            check(paired["decision"] == verdict)
        root = ROOT / "artifacts/loop"
        retries = json.loads((root / "reference/survey.json").read_bytes())["retries"]
        cases_to_retry = [
            {"id": name, "task": retries[name]["input"]} for name in ("via_001", "via_013")
        ]
        (work / "retry.json").write_text(
            json.dumps({"format": "pcbphys.loop.batch/1", "cases": cases_to_retry}),
            encoding="utf-8",
        )
        retried = load("loop_retry", cli, "loop-batch", "retry.json", expected=3)
        check(retried["accepted"] == 1 and retried["total"] == 2)
        for row in retried["rows"]:
            check(
                row["status"] == retries[row["id"]]["status"]
                and row["quality"]["refinement"]["final_order"] == 24
                and row["quality"]["reasons"] == retries[row["id"]]["reasons"]
            )
        picture = load(
            "loop_report",
            python,
            "-I",
            ROOT / "tools/loop_report.py",
            local / "via-skew.json",
            "-o",
            "case.html",
        )
        check(
            picture["result_sha256"] == via["result_sha256"]
            and picture["result_sha256"] in (work / "case.html").read_text(encoding="utf-8")
        )
        observation = load(
            "loop_observe",
            cli,
            "loop-observe",
            root / "slot-control.json",
            root / "observation/manifest.json",
        )
        check(
            observation["specification"]["provenance"] == "numerical"
            and 1.8 < observation["metrics"]["observed_delta_nh"] < 2.0
        )
        check(load("loop_invalid", cli, "loop", local / "batch.json", expected=2)["status"] == "invalid")
        lab = (python, "-I", ROOT / "tools/loop_lab.py")
        sealed = load(
            "loop_lab_prepare",
            *lab,
            "prepare",
            root / "slot-control.json",
            ROOT / "docs/loop-trial.example.json",
            "sealed",
        )
        schedule = json.loads((work / "sealed/operator/acquisition.json").read_bytes())
        incoming = work / "incoming"
        incoming.mkdir()
        for item in schedule["captures"]:
            label = "slot" if item["side"] == "A" else "solid"
            (incoming / item["file"]).write_bytes(
                (root / f"observation/two_port_{label}.s2p").read_bytes()
            )
        seal = sealed["seal_sha256"]
        trial = load(
            "loop_lab_analyze", *lab, "analyze", "sealed", "incoming", "--seal", seal, "-o", "analysis"
        )
        check(trial["provenance"] == "numerical" and trial["metrics"] == observation["metrics"])
        verified = load(
            "loop_lab_verify",
            *lab,
            "verify",
            "analysis",
            "--seal",
            seal,
            "--summary-sha256",
            trial["summary_sha256"],
        )
        check(verified["exact_replay"] and verified["verdict"] == "within_declared_tolerance")
        si = examples / "si"
        check(load("si_schema", cli, "si-schema", "result")["title"] == "PCBPhys SI result v1")
        pair = load("si_pair", cli, "si", si / "pair.json", "--touchstone", "pair.s4p")
        check(pair["status"] == "ok" and 0.042 < pair["metrics"]["fext_peak_v"] < 0.044)
        step = load("si_step", cli, "si", si / "step.json", "--touchstone", "step.s2p")
        check(step["status"] == "ok" and 0.375 < step["metrics"]["max_s11_abs"] < 0.377)
        for report, name in ((pair, "pair.s4p"), (step, "step.s2p")):
            check("! result_sha256 " + report["result_sha256"] in (work / name).read_text("ascii"))
        victim = load("si_sampling", cli, "si", si / "sampling.json")
        check(victim["status"] == "ok" and 0.047 < victim["metrics"]["loaded_far_peak_v"] < 0.049)
        split = load("si_gap", cli, "si", si / "split.json", "--touchstone", "split.s2p", expected=3)
        check(split["quality"]["reasons"] == ["reference_gap"] and not (work / "split.s2p").exists())
        for a, b, spec, verdict, rc in [
            ("pair", "wide", "compare", "right_lower", 0),
            ("uniform", "narrow", "reversal", "abstain", 3),
        ]:
            diff = load(
                "si_" + spec,
                cli,
                "si-compare",
                *(si / f"{k}.json" for k in [a, b, spec]),
                expected=rc,
            )
            check(diff["decision"] == verdict)
        grouped = load("si_batch", cli, "si-batch", si / "pair-wide.json", si / "batch.json")
        check(grouped["accepted"] == grouped["total"] == 5 and grouped["unique_responses"] == 4)
        bad = load("si_invalid", cli, "si", si / "compare.json", expected=2)
        check(bad["status"] == "invalid")
        call(
            "strip",
            cli,
            "solve",
            examples / "strip.json",
            "-o",
            "条形试算.json",
            "--fields",
            "fields.npz",
        )
        r = json.loads((work / "条形试算.json").read_bytes())
        check(math.isclose(r["z_ohm"][0][0], 1.724e-8 / 35e-6 * 20 / 6, rel_tol=1e-8))
        check((work / "fields.npz").stat().st_size > 100)
        call("shared", cli, "solve", examples / "shared_return.json", "-o", "shared.json")
        batch = load("batch", cli, "batch", "shared.json", examples / "batch.json")
        check(all(batch["accepted"]) and len(batch["currents_a"]) == 5)
        ranges = load("ranges", cli, "ranges", "shared.json", examples / "ranges/shared_return.range")
        check([t["budget"] for t in ranges["targets"]] == ["exceeded", "within"])
        coupon = load("kicad_shell", cli, "solve", examples / "coupon/four_wire_shell.json")
        check(math.isclose(coupon["h_ohm"][2][2], 0.009244673, rel_tol=1e-5))
        analog = load("kicad_signed", cli, "solve", examples / "return_coupon/return_coupon.json")
        check(analog["h_ohm"][1][0] < 0 < analog["h_ohm"][1][1])
        check(
            not next(c for c in analog["cases"] if c["id"] == "balanced")["observation_sign_resolved"][
                "local"
            ]
        )
        spec = examples / "ranges/return_coupon.range"
        call(
            "enclose", cli, "enclose", examples / "return_coupon/return_coupon.json", "-o", "energy.json"
        )
        tank = load("enclosed_batch", cli, "batch", "energy.json", examples / "batch.json")
        check(tank["voltage_sign"][1][-1] == -1 and tank["voltage_sign"][2][-1] == 1)
        bounds = load("limits", cli, "limits", "energy.json", spec)
        check([item["budget"] for item in bounds["targets"]] == ["exceeded", "within"])
        check(bounds["targets"][1]["worst_abs_interval_v"][1] < 9e-6)
        call(
            "adaptive",
            cli,
            "enclose",
            examples / "return_coupon/return_coupon.json",
            "--adaptive-steps",
            "8",
            "-o",
            "adaptive.json",
        )
        high = load("adaptive_limits", cli, "limits", "adaptive.json", spec)
        check(all(t["width_check"]["status"] == "within" for t in high["targets"]))
        check(high["targets"][1]["worst_abs_interval_v"][0] > 6e-6)
        (work / "c0.json").write_text(json.dumps(analog), encoding="utf-8")
        load(
            "adaptive_freeze",
            python,
            "-I",
            "-m",
            "pcbphys.blind",
            "freeze",
            "c0.json",
            "adaptive-dry",
            "--enclosure",
            "adaptive.json",
            "--port",
            "power",
            "--observation",
            "local",
            "--board-family",
            "C0",
            "--batch-id",
            "demo",
            "--specimen-id",
            "demo01",
            "--variant",
            "local",
            "--task-id",
            "power",
            "--role",
            "dry_run",
        )
        prediction = json.loads((work / "adaptive-dry/prediction.json").read_bytes())
        check(
            prediction["estimator"] == "energy_interval_midpoint"
            and prediction["width_within_tolerance"]
        )
        span = examples / "ranges/bridge.resistance"
        call(
            "resistor_basis", cli, "resistor-basis", examples / "bridge.json", span, "-o", "bridge.json"
        )
        corners = load("resistor_limits", cli, "resistor-limits", "bridge.json", span)
        check(corners["corner_count"] == 4 and corners["targets"][0]["budget"] == "exceeded")
        left, right = corners["targets"][0]["worst_abs_interval_v"]
        check(99.99e-6 < left < 1e-4 < right < 100.01e-6)
        comparison = ROOT / "artifacts/bounds"
        for margin, expected, verdict in [("1e-6", 3, "abstain"), ("5e-6", 0, "equivalent")]:
            compare = load(
                "compare_" + verdict,
                cli,
                "compare-limits",
                comparison / "c0_width_1.json",
                comparison / "c0_width_3.json",
                spec,
                "--margin-v",
                margin,
                expected=expected,
            )
            check([t["decision"] for t in compare["targets"]] == ["right_lower", verdict])
        refused = load("underresolved", cli, "solve", examples / "underresolved.json", expected=3)
        check(refused["status"] == "abstain")
        (work / "invalid.json").write_text('{"name":"A","name":"B"}', encoding="utf-8")
        invalid = load("invalid", cli, "solve", "invalid.json", expected=2)
        check(invalid["status"] == "invalid")
        comparison = ROOT / "artifacts/compare"
        for margin, expected, answer in [("1e-5", 0, "left_lower"), ("0.00208", 3, "abstain")]:
            item = load(
                "power_" + answer,
                python,
                "-I",
                "-m",
                "pcbphys.compare",
                comparison / "strip.json",
                comparison / "constriction.json",
                "--case",
                "drive",
                "--margin-w",
                margin,
                expected=expected,
            )
            check(item["decision"] == answer)
        frozen = load(
            "freeze_dry_run",
            python,
            "-I",
            "-m",
            "pcbphys.blind",
            "freeze",
            "条形试算.json",
            "dry_run",
            "--port",
            "drive",
            "--observation",
            "sense",
            "--board-family",
            "test",
            "--batch-id",
            "demo",
            "--specimen-id",
            "demo",
            "--variant",
            "example",
            "--task-id",
            "dc",
            "--role",
            "dry_run",
        )
        with (work / "dry_run/measurements.csv").open(encoding="utf-8", newline="") as stream:
            blank = next(csv.DictReader(stream))
        check(blank["prediction_sha256"] == frozen["prediction_sha256"])
        check(not blank["voltage_plus_uV"] and not blank["voltage_minus_uV"])

        def batch_physics(label, *options):
            output = call(
                label,
                python,
                "-I",
                "-m",
                "pcbphys.physics",
                "--root",
                examples,
                examples / "physics.jsonl",
                *options,
            )
            records = [json.loads(line) for line in output.splitlines()]
            check(len(records) == 8 and all(v["status"] == "ok" for v in records))
            check(len({v["physics_sha256"] for v in records}) == 1)
            items = {v["id"]: v["result"] for v in records}
            check(len(items["mixed"]["markers"]) == 7 and items["mixed"]["verdict"] == "fail")
            check(len(items["polygon"]["probes"]) == 2)
            check(len(items["sensitivity"]["sensitivity"]["variables"]) == 3)
            check(58 < items["heating"]["peak"]["temperature_c"] < 59)
            check(items["return"]["markers"][0]["port"] == "ADC.GND")
            check(items["radiation"]["compliance"] == "not_assessed")
            check(len(items["capacitor"]["variants"]) == 9)
            check(
                items["windings"]["holdout"]["specimens"] == 3
                and items["windings"]["verdict"] == "improved"
            )
            return records

        physics_rows = batch_physics("physics_batch")
        board_cli = (python, "-I", "-m", "pcbphys.board")
        magnetic_task = examples / "board/magnetic.json"
        magnetic = load("board_magnetic", *board_cli, magnetic_task, "--html", work / "magnetic.html")
        mode = magnetic["analyses"]["pair"]["result"]["mode_matrix"]
        check(
            magnetic["verdict"] == "pass"
            and math.isclose(mode["partial_nh"][2][2], 45.942926, rel_tol=1e-6)
            and "板上部分电感" in (work / "magnetic.html").read_text("utf-8")
        )
        whole = load(
            "single_board",
            *board_cli,
            examples / "board/mixed.json",
            "--html",
            work / "mixed.html",
            "--touchstone",
            work / "mixed.s2p",
        )
        check(whole["status"] == "ok" and len(whole["analyses"]) == 4)
        check((work / "mixed.html").is_file() and (work / "mixed.s2p").is_file())
        placed = examples / "board/assembly/placed.json"
        inventory = load("placed_inventory", *jlc_cli, "inspect", placed.with_name("Placed.epcb2"))
        check(inventory["placement"]["pads"]["J2.1"]["has_hole"])
        check(inventory["placement"]["ambiguous_pad_ids"]["J1.2"] == ["J1.2#e2", "J1.2#e3"])
        assembly = load("placed_board", *board_cli, placed)
        check(assembly["status"] == "ok" and assembly["verdict"] == "not_evaluated")
        check(assembly["analyses"]["section"]["mapping"]["scope"] == "local_straight_window")
        check(assembly["analyses"]["rail"]["mapping"]["plated_hole_ids"] == ["J2.1"])
        tree = load(
            "route_tree",
            *board_cli,
            placed.with_name("tree.json"),
            "--html",
            work / "tree.html",
            "--circuit",
            "--touchstone",
            work / "tree.s2p",
        )
        solved = tree["analyses"]["path"]["result"]
        check(solved["summary"]["windows_ok"] == 6 and solved["summary"]["branches"] == 1)
        check(
            solved["circuit"]["status"] == "ok"
            and solved["circuit"]["result_sha256"] in (work / "tree.s2p").read_text("ascii")
        )
        check("route-overview" in (work / "tree.html").read_text("utf-8"))
        six = load(
            "route_six",
            *board_cli,
            placed.with_name("via-route.json"),
            "--window",
            "W1",
            "--touchstone",
            work / "local.s2p",
        )
        check("LOCAL WINDOW W1" in (work / "local.s2p").read_text("ascii"))
        check(six["analyses"]["path"]["result"]["summary"]["barrels_ok"] == 1)
        combined = load(
            "route_review", *board_cli, examples / "board/mixed.json", "--route-review", expected=3
        )
        check(combined["analyses"]["channel"] == whole["analyses"]["channel"])
        check(combined["analyses"]["channel.route"]["mapping"]["route_summary"]["windows_ok"] == 3)
        model = load(
            "device_card",
            python,
            "-I",
            "-m",
            "pcbphys.devices.fit",
            examples / "devices/reference.s1p",
            "--identifier",
            "sample.fit",
            "--revision",
            "1",
            "--source",
            "Synthetic analytic impedance",
            "--origin",
            "illustrative",
            "--package",
            "sample",
            "--reference-plane",
            "mounted_port",
            "--temperature-c",
            "20",
            "--bias-v",
            "0",
        )
        check(model["holdout_max_relative_error"] < 1e-9)
        for family in ("board", "planes", "thermal", "bounce", "emi", "devices", "calibration"):
            schema = load(
                "physics_schema_" + family,
                python,
                "-I",
                "-m",
                "pcbphys." + family,
                "--schema",
                "request",
            )
            check(schema["properties"]["format"]["const"] == "pcbphys." + family + "/1")
        extra = {"physics_code_sha256": physics_rows[0]["physics_sha256"]}
        if core is not None:
            library = core.resolve(strict=True)
            identity = "cpp17/core1:" + sha256(library.read_bytes()).hexdigest()
            extra["core_backend"] = identity
            flags = ("--core", library)
            compiled_pair = load("core_board_magnetic", *board_cli, magnetic_task, *flags)
            native_mode = compiled_pair["analyses"]["pair"]["result"]["mode_matrix"]
            check(
                compiled_pair["verdict"] == "pass"
                and math.isclose(native_mode["partial_nh"][0][1], mode["partial_nh"][0][1], rel_tol=1e-6)
            )
            compiled = batch_physics("core_physics_batch", *flags)
            check(all(row["backend"] == identity for row in compiled if row["kind"] != "calibration"))
            check(
                [(x["status"], x["result"].get("verdict"), x["solver_sha256"]) for x in physics_rows]
                == [(x["status"], x["result"].get("verdict"), x["solver_sha256"]) for x in compiled]
            )
            board4 = load(
                "core_board_four_port",
                *board_cli,
                examples / "board/kicad.json",
                *flags,
                "--touchstone",
                work / "coupled.s4p",
            )
            check(board4["status"] == "ok" and (work / "coupled.s4p").is_file())
            assembled = load("core_placed_board", *board_cli, placed, *flags)
            check(assembled["status"] == "ok" and assembled["board"] == assembly["board"])
            native_tree = load("core_route_tree", *board_cli, placed.with_name("tree.json"), *flags)
            native_path = native_tree["analyses"]["path"]["result"]
            check(
                native_path["provenance"]["backend"] == identity
                and native_path["circuit"]["status"] == "ok"
            )
            check(
                math.isclose(
                    native_path["circuit"]["metrics"]["max_s11_abs"],
                    solved["circuit"]["metrics"]["max_s11_abs"],
                    rel_tol=1e-7,
                )
            )
            check(
                math.isclose(
                    assembled["analyses"]["rail"]["result"]["z_ohm"][0][0],
                    assembly["analyses"]["rail"]["result"]["z_ohm"][0][0],
                    rel_tol=1e-7,
                )
            )
            for label, module, source, status, count in (
                ("sampling", "stream", "sampling-windows.jsonl", 0, 6),
                ("mixed", "stream", "evaluations.jsonl", 3, 9),
                ("coupling", "stream", "coupling/tasks.jsonl", 3, 10),
                ("review", "review", "jlceda/review.jsonl", 3, 7),
            ):
                output = call(
                    "core_" + label,
                    python,
                    "-I",
                    "-m",
                    "pcbphys." + module,
                    *flags,
                    "--root",
                    examples,
                    "--input",
                    examples / source,
                    "--stats",
                    expected=status,
                )
                batch_rows = [json.loads(line) for line in output.splitlines()]
                check(len(batch_rows) == count and all(b["status"] != "invalid" for b in batch_rows))
                if label == "review":
                    check([b["verdict"] for b in batch_rows] == [b["verdict"] for b in reviews])
                    check(
                        all(
                            b["source"]["backend"] == identity for b in batch_rows if b["status"] == "ok"
                        )
                    )
                else:
                    signals = batch_rows[:5] if label == "mixed" else batch_rows
                    check(all(b["provenance"]["backend"] == identity for b in signals))
                    if label == "mixed":
                        check(batch_rows[4]["quality"]["coordinates_mm"] == [125, 76])
                        check(batch_rows[4]["metrics"] is None)
                    elif label == "sampling":
                        check(sum(len(b["sampling"]["readings"]) for b in signals) == 24)
            bounds = load("core_caprange", *cap_cli, examples / "si/near100-pair.range", *flags)
            check(bounds["provenance"]["backend"] == identity)
            check(bounds["metrics"]["worst_case_budget"] == "exceeded")
            load_result = load(
                "core_loads",
                *receiver,
                coupling / "partial-4.json",
                coupling / "loads/spacing.load",
                "--candidate",
                coupling / "partial-4-wide.json",
                *flags,
            )
            check(load_result["backend"] == identity)
            check(load_result["metrics"]["direction"] == "lower")
        return {
            **extra,
            "installed_versions": {
                p: version(p) for p in ("pcbphys", "numpy", "scipy", "shapely", "sexpdata", "pydantic")
            },
            "python": platform.python_version(),
            "cli_exit_codes": cases,
            "status": "ok",
            "code_sha256": r["provenance"]["code_sha256"],
            "si_code_sha256": pair["provenance"]["code_sha256"],
            "loop_code_sha256": slot["provenance"]["code_sha256"],
            "stream_code_sha256": split_row["provenance"]["code_sha256"],
            "caprange_code_sha256": cap["provenance"]["code_sha256"],
            "coupling_code_sha256": mutual["provenance"]["code_sha256"],
            "feedback_code_sha256": reversal["code_sha256"],
            "candidate_code_sha256": candidate_digest,
            "loads_code_sha256": loads_digest,
            "s4p_code_sha256": observation_digest,
            "eye_code_sha256": eye["provenance"]["code_sha256"],
            "pdn_code_sha256": pdn["code_sha256"],
            "jlceda_code_sha256": reviews[1]["source"]["adapter_sha256"],
            "review_code_sha256": reviews[1]["source"]["review_code_sha256"],
            "scope": "Installed package, external working directory, no measurements.",
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", type=Path)
    parser.add_argument("--core", type=Path, help="Also check this trusted C++17 library")
    opts = parser.parse_args()
    result = json.dumps(run(opts.core), ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    if opts.o:
        opts.o.write_text(result, encoding="utf-8")
    else:
        print(result)
