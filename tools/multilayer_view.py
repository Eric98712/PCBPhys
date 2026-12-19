"""Render a portable multilayer explorer using only the saved, public coupons."""

from __future__ import annotations

import json
from hashlib import sha256

import numpy as np

from pcbphys import __version__
from pcbphys.contract import decode, digest
from pcbphys.si import solve
from pcbphys.stream import Evaluator, stream_code_hash
from tools.multilayer_replay import DC, EX, OUT, RANGES, REF, REJECT, ROOT, SI, read, signed


def _dc(report):
    result = {"z_mohm": report["z_ohm"][0][0] * 1000, "model": report["links"][0]["model"]}
    for case in report["cases"]:
        current = [case["currents_a"].get(row["id"], 0) for row in report["ports"]]
        posts = {}
        for v in report["links"]:
            posts.setdefault(v["id"], []).append(float(np.dot(current, v["a_per_a"])))
        result[case["id"]] = {
            "posts": posts,
            "port_mv": case["port_v"]["through"] * 1e3,
            "sense_mv": case["observation_v"]["sense"] * 1e3,
            "loss_mw": case["dissipated_w"] * 1e3,
            "tap_a": case["currents_a"].get("tap1", 0),
        }
    return result


def _signal(report):
    geo = report["geometry"]
    data = {
        "layer": geo["signal_layer"],
        "refs": geo["reference_layers"],
        "net": geo["reference_net"],
        "slices": geo["slices"],
        "inset": geo["port_inset_mm"],
        "affected": geo.get("affected_reference"),
        "resolved": geo["resolved_stackup"],
    }
    if report["status"] != "ok":
        return {
            **data,
            "reason": report["quality"]["reasons"][0],
            "xy": report["quality"]["coordinates_mm"],
        }
    section = report["sections"][0]
    td = report["time"]
    sweep = report["sweep"]
    reflected = np.hypot(np.array(sweep["s_real"])[:, 0, 0], np.array(sweep["s_imag"])[:, 0, 0])
    return {
        **data,
        **{
            key: section[key]
            for key in (
                "width_mm",
                "gap_mm",
                "length_mm",
                "z_quasistatic_ohm",
                "flight_ps",
                "differential_ohm",
                "common_ohm",
                "effective_er",
            )
        },
        "metrics": report["metrics"],
        "f_ghz": (np.array(sweep["frequency_hz"]) * 1e-9).round(6).tolist(),
        "reflection_db": (20 * np.log10(np.maximum(reflected, 1e-6))).round(4).tolist(),
        "tdr": [
            [x, round(y, 5)]
            for x, y in zip(td["time_ps"], td["tdr_ohm"], strict=True)
            if -400 <= x <= 2200
        ],
    }


def _sampling():
    engine = Evaluator(EX)
    data = {}
    for name in RANGES:
        request = read(EX / (name + ".range"))
        row = read(OUT / f"caprange-{name}.json")
        cap = row["metrics"]
        runs = {}
        for pf in (2, 5, 10):
            t = read(EX / (name + ".json"))
            t["victim"]["far"]["capacitance_pf"] = pf
            r = solve(t, base_dir=EX)
            window = engine.evaluate({"id": name, "task": t, "sampling_windows": [request["window"]]})
            if r["status"] != "ok" or window["status"] != "ok":
                raise ValueError("Rejected sampling trace")
            td = r["time"]
            probe = window["sampling"]["readings"][0]
            runs[str(pf)] = {
                "wave": [
                    [x, round(y * 1.0e6, 6)]
                    for x, y in zip(td["time_ps"], td["loaded_victim"]["far_v"], strict=True)
                    if -300 <= x <= 1800
                ],
                "worst_at_ps": probe["worst_at_ps"],
                "peak_uv": probe["worst_abs_v"] * 1e6,
                "change_uv": probe["observed_change_v"] * 1e6,
                "result_sha256": r["result_sha256"],
            }
        data[name] = {
            "runs": runs,
            "range": {
                k: cap[k]
                for k in (
                    "peak_lower_v",
                    "peak_upper_v",
                    "peak_witness_pf",
                    "screened_floor_v",
                    "screened_ceiling_v",
                    "worst_case_budget",
                )
            },
            "window": request["window"],
            "lo": request["min_pf"],
            "hi": request["max_pf"],
            "edge": request["task"]["edge"],
            "load": request["task"]["victim"],
        }
    return data


def _windows():
    demos = read(REF / "windows.json")
    fields = read(REF / "window-fields.json")
    if fields["windows_sha256"] != demos["result_sha256"]:
        raise ValueError("Rerun the extracted window field checks")
    values = {
        name: case["levels"][-1]["modes"]
        for case in fields["records"].values()
        for name in case["windows"]
    }
    names = {
        "CM5_MINIMA_3": "CM5 Minima",
        "kit-dev-coldfire-xilinx_5213": "Coldfire / Xilinx",
        "One-Air-Max": "One Air Max",
        "tinytapeout-demo": "Tiny Tapeout",
        "video": "Video",
    }
    times = REF / "window-timing.json"
    t = read(times) if times.is_file() else None
    if t is not None and t["windows_sha256"] != demos["result_sha256"]:
        t = None
    boards = []
    for key, label in names.items():
        report = demos["demos"][key]
        rows = []
        for idx, row in enumerate(report["windows"], 1):
            if row["status"] != "ok":
                continue
            rows.append(
                {
                    "number": idx,
                    "ports": [{k: p[k] for k in ("net", "start_mm", "end_mm")} for p in row["ports"]],
                    "layer": row["layer"],
                    "reference": row["reference_layers"][0],
                    **{
                        k: row[k]
                        for k in (
                            "width_mm",
                            "gap_mm",
                            "guard_mm",
                            "length_mm",
                            "excluded_ends_mm",
                            "common_overlap_mm",
                            "z_quasistatic_ohm",
                        )
                    },
                    "height_mm": row["stackup"]["height_mm"],
                    "thickness_mm": row["stackup"]["thickness_mm"],
                    "lower_plies": row["stackup"]["lower_plies"],
                    "modes": values[f"{key}#{idx}"],
                }
            )
        boards.append({"name": label, "copper_count": len(report["layers"]), "rows": rows})
        boards[-1]["font_notes"] = len(report["provenance"]["native_messages"])
        if key == "CM5_MINIMA_3":
            boards[-1]["inner"] = [
                {
                    "layer": x["input"]["layer"],
                    "er": x["input"]["side_er"],
                    "accepted": x["accepted"],
                    "blocked": x["blocked_candidates"],
                    "link": "reference/inner/" + p.name,
                }
                for n in (2, 3)
                for label in ("unknown", "4.45", "4.60")
                if (p := REF / f"inner/cm5-in{n}-{label}.json").is_file()
                if (x := read(p))["provenance"] == report["provenance"]
            ]
        if t:
            r = t["native"][key]
            boards[-1]["timing"] = {k: r[k]["median_ms"] for k in ("read", "search_and_solve", "total")}
    return {
        "boards": boards,
        "batch_ms": {k: r["median_ms"] for k, r in t["batch"].items()} if t else None,
        "summary": demos["summary"],
        "fields": fields["summary"],
        "coating_mm": fields["assumptions"]["coating_mm"],
        "coating_er": fields["assumptions"]["coating_er"],
    }


def _proof():
    proof = {}
    if (REF / "windows.json").is_file() and (REF / "window-fields.json").is_file():
        proof["windows"] = _windows()
    if (REF / "modes.json").is_file():
        data = read(REF / "modes.json")
        if "additional_boundary_checks" in data["summary"]:
            proof["modes"] = {
                "summary": data["summary"],
                "frequency_ghz": [
                    q["frequency_ghz"] for q in data["records"]["6-fine"]["modes"]["even"]
                ],
            }
    for key in ("dc", "triangles", "sampling", "ngspice", "native", "fullwave", "launch", "via"):
        path = REF / (key + ".json")
        if not path.is_file():
            continue
        data = read(path)
        if key == "triangles":
            proof["triangles"] = {
                name: np.max(abs(np.array(row["triangles"][-1]["relative"])), axis=0).tolist()
                for name, row in data["records"].items()
            }
        elif key == "sampling":
            proof[key] = {
                "summary": data["summary"],
                "pairs": data["pairs"],
                "samples": {
                    k: row["p2_quadrature"][-1]["peak_v"] * 1e6 for k, row in data["rows"].items()
                },
            }
        elif key == "dc":
            final = data["levels"][max(data["levels"], key=int)]
            proof[key] = {
                "summary": data["summary"],
                "through_mohm": {n: d["z_ohm"][0][0] * 1e3 for n, d in final["boards"].items()},
            }
        elif key == "launch":
            if data["frequency_hz"] != [f * 1e9 for f in proof["modes"]["frequency_ghz"]]:
                raise ValueError("Port and eigenmode probes must share the same frequency grid")
            proof[key] = {
                "summary": data["summary"],
                "dense": {
                    str(r["half_mm"]): {
                        probe: [x[1] for x in values] for probe, values in r["delta_by_probe"].items()
                    }
                    for r in data["records"].values()
                    if r["n"] == 6 and r["mesh"] == "dense"
                },
                "middle": {
                    str(r["half_mm"]): r["phase_delay_ranges_ps"]
                    for r in data["records"].values()
                    if r["n"] == 6 and r["mesh"] == "middle"
                },
            }
        elif key == "native":
            proof[key] = {
                "boards": len(data["boards"]),
                "tasks": len(data["tasks"]),
                "version": next(iter(data["boards"].values()))["version"],
            }
        elif key == "fullwave":
            proof[key] = {
                "summary": data["summary"],
                "frequency_hz": data["frequency_hz"],
                "cases": {
                    name: {"fast": r["fast"], "dense": r["runs"]["dense"]["values"]}
                    for name, r in data["records"].items()
                },
            }
        elif key == "via":
            proof[key] = {
                "summary": data["summary"],
                "levels": {
                    n: {key: d["nominal_nh"] for key, d in r["deltas"].items()}
                    for n, r in data["levels"].items()
                },
            }
        elif key == "ngspice":
            proof[key] = {
                **data["summary"],
                "count": len(data["manifest"]["records"]),
                "version": data["manifest"]["ngspice"],
            }
    return proof


def assemble():
    reports = {p.stem: read(OUT / p.name) for p in sorted(EX.glob("*.json"))}
    names = (*SI, *(x for x in REJECT if not x.startswith("transition")))
    stacks = {str(n): read(OUT / f"stackup-{n}.json") for n in (4, 6)}
    for name, r in reports.items():
        if digest({k: v for k, v in r.items() if k != "result_sha256"}) != r["result_sha256"]:
            raise ValueError("Corrupt " + name)
    blob = (OUT / "evaluations.jsonl").read_bytes()
    records = [decode(line) for line in blob.splitlines()]
    code = stream_code_hash()
    for r in records:
        if r["provenance"]["code_sha256"] != code:
            raise ValueError("Refresh multilayer reports")
    info = {
        "format": "pcbphys.multilayer.summary/1",
        "code_sha256": code,
        "version": __version__,
        "hardware_validation": "not_established",
        "tasks": len(reports),
        "accepted": sum(r["status"] == "ok" for r in reports.values()),
        "stream_sha256": sha256(blob).hexdigest(),
        "stack": stacks,
        "results": {k: v["result_sha256"] for k, v in reports.items()},
        "dc": {name: _dc(reports[name]) for name in DC},
        "si": {name: _signal(reports[name]) for name in names},
        "sampling": _sampling(),
        "comparison": read(OUT / "compare.json")["decision"],
        "transition": {
            k: {
                "markers": v["markers"],
                "reasons": v["quality"]["reasons"],
                "metrics": v["metrics"],
                "offset": v["specification"]["kicad"]["probe_offset_mm"],
            }
            for k, v in reports.items()
            if k.startswith("transition-")
        },
        "loop": {
            k: {
                "layers": v["geometry"]["layers"],
                "height": v["resolved"]["height_mm"],
                "frequency": v["specification"]["test_frequency_hz"],
                "nh": v["metrics"]["value_nh"],
                "fractions": v["metrics"]["return_fractions"],
            }
            for k, v in reports.items()
            if k.startswith("barrel-")
        },
        "reference": _proof(),
    }
    if (OUT / "timing.json").is_file():
        timing = read(OUT / "timing.json")
        if timing["code_sha256"] == code:
            info["timing"] = {
                name: {k: v["median_ms"] for k, v in row["timings"].items()}
                for name, row in timing["tasks"].items()
            }
    return signed(info)


def render(data):
    template = (ROOT / "tools/multilayer_viewer.template.html").read_text(encoding="utf8")
    if template.count("@@MULTILAYER@@") != 1:
        raise ValueError("Missing unique data insertion point")
    return template.replace(
        "@@MULTILAYER@@",
        json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":")).replace(
            "<", "\\u003c"
        ),
    )


if __name__ == "__main__":
    from tools.multilayer_replay import build_viewer

    build_viewer()
