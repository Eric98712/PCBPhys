"""Replay physical loads against LC ladders, including at the worst passive loads."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path

import numpy as np
from tools.multilayer_replay import sha, signed

from benchmarks.external import coupling_loads as source
from pcbphys.contract import decode
from pcbphys.coupling.export import accepted_arrays
from pcbphys.loads import LoadCase, code_hash
from pcbphys.loads.network import reduce_ports


def _fixed(load):
    return {"r_ohm": load[0], "c_pf": load[1]}


def predict(report, loads, k):
    f, s = accepted_arrays(report)
    s, f = s[f > 0], f[f > 0]
    z = report["reference_ohm"]
    rc = isinstance(loads[k], tuple)
    shunt = loads[k]
    hypothesis = (
        {"kind": "parallel_rc", "r_ohm": shunt[0], "min_pf": shunt[1], "max_pf": shunt[1]}
        if rc
        else {"kind": "passive_disk", "max_reflection": 1.0}
    )
    case = LoadCase(
        format="pcbphys.loads/1",
        source="LC ladder comparison",
        source_ohm=loads[0],
        receiver="near2" if k == 1 else "far2",
        far1=_fixed(loads[2]),
        other_victim=_fixed(loads[4 - k]),
        unknown=hypothesis,
        max_change_v_per_v=0.001,
    )
    net = reduce_ports(f, s, z, case)
    jw = 2j * np.pi * f
    y = z * (1 / shunt[0] + jw * 1e-12 * shunt[1]) if rc else z / (jw * shunt * 1e-9)
    v = 2 * net.beta / ((1 - net.alpha) + (1 + net.alpha) * y)
    return f, v


def benchmark(reports, path=source.OUT):
    rows = {}
    with np.load(path, allow_pickle=False) as db:
        info = decode(db["manifest"].tobytes())
        if info["format"] != "pcbphys.loads.spice/1" or info["sources"] != source.sources():
            raise ValueError("Stale ngspice data or driver")
        seen = set()
        for key, name, k, loads in source.trials():
            report = reports[name]
            freqs, volts = predict(report, loads, k)
            record = []
            for level in source.LEVELS:
                tag = f"{key}-{level}"
                seen.add(tag)
                values = {}
                for qty in ("hz", "deck", "volts"):
                    a = db[tag + "-" + qty]
                    if sha256(a.tobytes()).hexdigest() != info["records"][tag][qty]:
                        raise ValueError("Mismatched AC data")
                    values[qty] = a
                text, nodes, f = source.deck(report, level, loads)
                if (
                    values["deck"].tobytes() != text.encode("ascii")
                    or values["volts"].shape != (len(freqs), len(nodes))
                    or not np.isfinite(values["volts"]).all()
                ):
                    raise ValueError("Unexpected loaded network or terminal count")
                np.testing.assert_allclose(values["hz"], freqs, rtol=1e-12, atol=0)
                np.testing.assert_array_equal(f, freqs)
                actual = values["volts"][:, k]
                peak = int(abs(actual).argmax())
                record.append(
                    {
                        "cells_per_mm": level,
                        "frequency_hz": float(freqs[peak]),
                        "peak_v_per_v": float(abs(actual[peak])),
                        "complex_max_abs": float(abs(actual - volts).max()),
                        "peak_error_abs": float(abs(abs(actual).max() - abs(volts).max())),
                    }
                )
            rows[key] = {
                "case": name,
                "receiver": k + 1,
                "points": len(freqs),
                "model_peak_v_per_v": float(abs(volts).max()),
                "levels": record,
            }
        if set(info["records"]) != seen or set(db) != {
            "manifest",
            *(t + "-" + k for t in seen for k in ("deck", "hz", "volts")),
        }:
            raise ValueError("Wrong set of benchmark trials")
    summary = {
        k: max(r["levels"][-1][k] for r in rows.values()) for k in ("complex_max_abs", "peak_error_abs")
    }
    summary.update(trials=len(rows), runs=len(seen))
    return signed(
        {
            "format": "pcbphys.loads.ac/1",
            "hardware_validation": "not_established",
            "script_sha256": sha(Path(__file__)),
            "code_sha256": code_hash(),
            "ngspice": info["ngspice"],
            "archive_sha256": sha(path),
            "cases": rows,
            "summary": summary,
            "scope": "Loaded voltage normalized to an open-circuit Thevenin source. Same distributed L,C, explicit LC ladders. Selected C and inductive witnesses are checked at their physical values. No measurement.",
        }
    )
