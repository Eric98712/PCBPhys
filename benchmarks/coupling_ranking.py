"""Test two paired layout decisions, including a conditional ordering reversal.

The reversal was selected from a geometry search, not a blind statistic.
Rebuild all three cross sections separately using P2 triangles and propagate
with physical-coordinate matrix exponentials instead of solver S blocks.
"""

from __future__ import annotations

import argparse
from copy import deepcopy
from pathlib import Path

import numpy as np
from scipy.constants import c
from tools.coupling_replay import EX, OUT, REF, read, sha, signed, write

from benchmarks import coupling_reference as reference
from benchmarks import coupling_windows as pair
from benchmarks import multilayer_window_fields as single
from pcbphys.contract import digest
from pcbphys.coupling import solve
from pcbphys.feedback import CouplingStudy, code_hash

LEVELS = (5, 9, 14)
GEOMETRIES = ("length-44", "length-46")
MATERIALS = ("bare", "coated")
FILM = {"model": "rectangular_conformal", "thickness_mm": 0.015, "er": 3.4, "source": "Assumed 15 um"}
FIELDS = REF / "ranking-fields.json"
RESULT = REF / "ranking.json"


def inputs():
    return [read(EX / "ranking" / (name + ".json")) for name in GEOMETRIES]


def cross_sections(jobs):
    a, b = jobs
    if (
        a["stackup"] != b["stackup"]
        or a["sweep"] != b["sweep"]
        or a["reference_ohm"] != b["reference_ohm"]
    ):
        raise ValueError("Inconsistent scenario inputs")
    stack = deepcopy(a["stackup"])
    if set(stack) != {"kind", "height_mm", "er", "thickness_mm"} or stack["kind"] != "microstrip":
        raise ValueError("This independent check expects one dielectric ply")
    stack["lower_plies"] = [{"height_mm": stack["height_mm"], "er": stack["er"]}]
    pitch = a["sections"][1]["gap_mm"]
    widths = a["sections"][1]["widths_mm"]
    for j in jobs:
        if (
            len(j["sections"]) != 3
            or [s["kind"] for s in j["sections"]] != ["separate", "pair", "separate"]
            or j["sections"][1]["gap_mm"] != pitch
            or any(r["widths_mm"] != widths for r in j["sections"])
        ):
            raise ValueError("Unexpected reversal geometry")
    return {"stackup": stack, "widths_mm": widths, "gap_mm": pitch}


def sources():
    return {Path(m.__file__).name: sha(Path(m.__file__)) for m in (pair, single, reference)}


def make_fields():
    import skfem

    assert (
        pair.COAT == single.COATING_MM == FILM["thickness_mm"]
        and pair.COAT_ER == single.COATING_ER == FILM["er"]
    )
    definition = cross_sections(inputs())
    stack = definition["stackup"]
    task = {"stackup": stack, "sections": [definition]}
    levels = []
    for n in LEVELS:
        together = pair.fields(task, n)
        leads = [
            single.solve_fields({"width_mm": w, "stackup": stack, "guard_mm": 1.5, "gap_mm": None}, n)
            for w in definition["widths_mm"]
        ]
        for item in leads:
            # Keep only the bare and coated isolated lines, with no lateral guards.
            item["plates"] = {k: item["plates"][k] for k in ("vacuum", *MATERIALS)}
        levels.append({"n": n, "pair": together, "isolated": leads})
        print("Independent ranking fields", n, together["dofs"], [v["dofs"] for v in leads], flush=True)
    return signed(
        {
            "format": "pcbphys.feedback.p2/1",
            "skfem": skfem.__version__,
            "script_sha256": sha(Path(__file__)),
            "dependencies": sources(),
            "input": definition,
            "film": FILM,
            "levels": levels,
        }
    )


def propagated(level, job, material, points):
    sweep = job["sweep"]
    fs = np.linspace(sweep["start_hz"], sweep["stop_hz"], points)

    def matrix(key, both):
        if both:
            q = np.asarray(level["pair"]["matrices"][key]["pf_per_m"])
        else:
            q = np.diag([r["plates"][key]["pf_per_m"][0][0] for r in level["isolated"]])
        if np.linalg.eigvalsh(q).min() <= 0:
            raise ValueError("Field matrix no longer positive")
        return q * 1e-12

    segments = []
    for spec in job["sections"]:
        both = spec["kind"] == "pair"
        segments.append(
            {
                "geometry": spec,
                "c_f_m": matrix(material, both),
                "l_h_m": np.linalg.inv(matrix("vacuum", both)) / c**2,
            }
        )
    wave = reference.direct(segments, job["reference_ohm"], fs)[:, 1, 0]
    index = int(np.argmax(abs(wave)))
    return {"peak_abs": float(abs(wave[index])), "frequency_hz": float(fs[index])}


def checks(jobs, record):
    if (
        record["input"] != cross_sections(jobs)
        or record["film"] != FILM
        or record["dependencies"] != sources()
        or record["script_sha256"] != sha(Path(__file__))
        or tuple(v["n"] for v in record["levels"]) != LEVELS
        or record["result_sha256"] != digest({k: v for k, v in record.items() if k != "result_sha256"})
    ):
        raise ValueError("Independent ranking fields do not match")
    traces = []
    for grade in record["levels"]:
        if (
            len(grade["isolated"]) != 2
            or not all(r["n"] == grade["n"] for r in [grade["pair"], *grade["isolated"]])
            or any(
                not 0 <= e["residual"] < 1e-7
                for group in [grade["pair"]["matrices"], *(r["plates"] for r in grade["isolated"])]
                for e in group.values()
            )
        ):
            raise ValueError("Unresolved independent field")
        trace = {"n": grade["n"], "points": 961}
        for mat in MATERIALS:
            a, b = (propagated(grade, job, mat, trace["points"]) for job in jobs)
            trace[mat] = {"baseline": a, "candidate": b, "delta": b["peak_abs"] - a["peak_abs"]}
        traces.append(trace)
    return traces


def benchmark(record):
    jobs = inputs()
    evidence = checks(jobs, record)
    trials = []
    for n, points in ((12, 61), (12, 961), (18, 961), (28, 3841)):
        u, v = deepcopy(jobs)
        for obj in (u, v):
            obj["settings"] = {"resolution": n}
            obj["sweep"]["points"] = points
        r = CouplingStudy(u, metric="next", additional_coatings=[FILM]).evaluate(v)
        if (
            r["status"] != "abstain"
            or r["quality"]["reasons"] != ["scenario_reversal"]
            or r["metrics"] is not None
        ):
            raise ValueError("Expected an ordering reversal")
        trials.append({"n": n, "points": points, "comparison": r})
    stable = CouplingStudy(
        read(EX / "partial-4.json"), base_dir=EX, metric="next", additional_coatings=[FILM]
    ).evaluate(read(EX / "partial-4-wide.json"))
    if stable["status"] != "ok" or stable["metrics"]["direction"] != "lower":
        raise ValueError("Spacing improvement is no longer consistent")
    delta = {}
    for i, material in enumerate(MATERIALS):
        nominal = trials[0]["comparison"]["scenarios"][i]
        fine = trials[-1]["comparison"]["scenarios"][i]
        delta[material] = {
            "default_delta": nominal["change"]["delta"],
            "refined_delta": fine["change"]["delta"],
            "independent_delta": evidence[-1][material]["delta"],
            "independent_last_change_abs": abs(
                evidence[-1][material]["delta"] - evidence[-2][material]["delta"]
            ),
            "default_vs_independent_max_peak_abs": max(
                abs(nominal[k]["readout"]["value"] - evidence[-1][material][k]["peak_abs"])
                for k in ("baseline", "candidate")
            ),
        }
    return signed(
        {
            "format": "pcbphys.feedback.reference/1",
            "hardware_validation": "not_established",
            "code_sha256": code_hash(),
            "fields_sha256": record["result_sha256"],
            "scope": "Two constructed 50 ohm comparisons. The 44/46 mm example was selected from a grid search, not a prevalence estimate or hardware validation. Independent P2 plus exponentials share the piecewise line approximation.",
            "spacing": stable,
            "reversal": trials,
            "p2_expm": evidence,
            "summary": delta,
        }
    )


def rebuild(*, fields=False):
    if fields:
        write(FIELDS, make_fields())
    for key, job in zip(GEOMETRIES, inputs(), strict=True):
        write(OUT / (key + ".json"), solve(job))
    y = benchmark(read(FIELDS))
    write(RESULT, y)
    print("Ranking", y["summary"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fields", action="store_true", help="Also recompute the independent field matrices"
    )
    rebuild(**vars(parser.parse_args()))
