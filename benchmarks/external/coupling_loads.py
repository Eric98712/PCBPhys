"""Loaded AC references. The circuit simulator receives no S matrices.

The two inductors and the 1.121244... pF capacitor replay analytically
selected witnesses, not fitted material properties. Preserve full complex
terminal voltages and all decks for independent inspection.
"""

from __future__ import annotations

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from benchmarks.external import coupling_spice as ladder

from pcbphys.contract import decode
from pcbphys.coupling import solve

OUT = ladder.OUT.with_name("loads.npz")
LEVELS = (1, 2, 4, 8)
WITNESS_PF = 1.1212442394272135
WITNESS_NH = {"partial-4": 15.863220828860783, "partial-4-wide": 16.23651749680561}


def trials():
    """All four terminal conditions, in the order near1, near2, far1, far2."""
    for name in ("contiguous", "separated", "partial-4", "partial-4-wide"):
        near = 50 if name.startswith("partial") else 300
        for c in (0.5, 2.0, 5.0, WITNESS_PF):
            yield f"{name}-C{c:.8g}", name, 3, [50, (near, 0), (50, 0), (1e6, c)]
        if name in WITNESS_NH:
            yield name + "-shuntL", name, 3, [50, (50, 0), (50, 0), WITNESS_NH[name]]
    for name in ("inner-6", "stepped-4"):
        yield name + "-near", name, 1, [32, (2600, 3.3), (82, 1.25), (68, 0.55)]


def deck(report, density, loads):
    raw, nodes = ladder.deck(report, density, 0)
    rows = raw.splitlines()
    cut = next(i for i, v in enumerate(rows) if v.startswith("Rp0 "))
    if not all(rows[cut + j].startswith(f"Rp{j} ") for j in range(4)):
        raise ValueError("Changed LC ladder interface")
    net = [
        "PCBPhys loaded AC ladder, 1 V Thevenin drive",
        ".option reltol=1e-9",
        "Vsrc src 0 ac 1",
        *rows[3:cut],
    ]
    net.append(f"Rsrc src {nodes[0]} {loads[0]:.17g}")
    for port, load in enumerate(loads[1:], 1):
        node = nodes[port]
        if isinstance(load, tuple):
            resistor, cap = load
            net.append(f"Rload{port} {node} 0 {resistor:.17g}")
            if cap:
                net.append(f"Cload{port} {node} 0 {cap * 1e-12:.17g}")
        else:
            net.append(f"Lload{port} {node} 0 {load * 1e-9:.17g}")
    f = np.asarray(report["sweep"]["frequency_hz"])
    f = f[f > 0]
    net.extend(
        [
            ".save " + " ".join("V(" + n + ")" for n in nodes),
            f".ac lin {len(f)} {f[0]:.17g} {f[-1]:.17g}",
            ".end",
        ]
    )
    return "\n".join(net) + "\n", nodes, f


def sources():
    return {
        k: sha256(Path(m).read_bytes()).hexdigest()
        for k, m in (("driver", __file__), ("ladder", ladder.__file__), ("ac", ladder.native.__file__))
    }


def generate(library, path):
    if path.exists():
        raise FileExistsError("Use a new output file")
    start = sources()
    engine = ladder.AC(library)
    reports = {
        k: solve(decode((ladder.EX / (k + ".json")).read_bytes()), base_dir=ladder.EX)
        for k in sorted({r[1] for r in trials()})
    }
    archive = {}
    records = {}
    for key, name, target, loads in trials():
        for density in LEVELS:
            tag = f"{key}-{density}"
            text, nodes, expected = deck(reports[name], density, loads)
            f, values = engine.ac(text, nodes)
            np.testing.assert_allclose(f, expected, rtol=1e-12, atol=0)
            if values.shape != (len(f), 4) or not abs(values[:, target]).max() > 1e-6:
                raise ValueError("Invalid receiver voltage")
            archive[tag + "-deck"] = np.frombuffer(text.encode("ascii"), dtype=np.uint8)
            archive[tag + "-hz"] = f
            archive[tag + "-volts"] = values
            records[tag] = {
                k: sha256(archive[tag + "-" + k].tobytes()).hexdigest() for k in ("deck", "hz", "volts")
            }
        print(key, len(f), flush=True)
    if sources() != start:
        raise RuntimeError("Circuit driver changed during run")
    meta = {
        "format": "pcbphys.loads.spice/1",
        "sources": start,
        "ngspice": engine.version,
        "library_sha256": engine.sha,
        "records": records,
    }
    archive["manifest"] = np.frombuffer(json.dumps(meta, sort_keys=True).encode("utf8"), dtype=np.uint8)
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("xb") as handle:
        np.savez_compressed(handle, **archive)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", required=True, type=Path)
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    generate(args.library, args.out)
