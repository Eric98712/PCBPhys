"""Matched four-port AC check in native ngspice from physical L and C alone.

No transmission-line, S-parameter or modal device. The driver is a 2 V
open-circuit AC source into the same R as all four port terminations.
"""

from __future__ import annotations

import argparse
import ctypes as ct
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from benchmarks.external import si_spice as native

from pcbphys.contract import decode, digest
from pcbphys.coupling import solve

ROOT = Path(__file__).resolve().parents[2]
EX = ROOT / "examples/coupling"
OUT = ROOT / "artifacts/coupling/reference/ngspice.npz"
LEVELS = (1, 2, 4)
CASES = ("partial-4", "partial-4-wide", "stepped-4", "varying", "contiguous", "separated", "inner-6")


class AC(native.Engine):
    def _complex(self, key):
        handle = self.lib.ngGet_Vec_Info(key.encode("ascii"))
        if not handle or not handle.contents.complex or handle.contents.length < 2:
            raise RuntimeError("Missing complex AC output " + key)
        v = handle.contents
        raw = ct.cast(v.complex, ct.POINTER(ct.c_double))
        return np.ctypeslib.as_array(raw, shape=(2 * v.length,)).copy().view(np.complex128)

    def ac(self, text, ports):
        self._messages.clear()
        lines = [line.encode("ascii") for line in text.splitlines()]
        raw = (ct.c_char_p * (len(lines) + 1))(*lines, None)
        self._check(self.lib.ngSpice_Circ(raw))
        self._check(self.lib.ngSpice_Command(b"run"))
        freq = self._complex("frequency").real
        u = np.column_stack([self._complex("v(" + p + ")") for p in ports])
        self._check(self.lib.ngSpice_Command(b"destroy all"))
        self._check(self.lib.ngSpice_Command(b"remcirc"))
        if not np.all(np.isfinite(u)) or not np.all(np.diff(freq) > 0):
            raise ArithmeticError("Invalid AC data")
        return freq, u


def grid(report):
    f = np.asarray(report["sweep"]["frequency_hz"])
    skip = 8 if f.size == 161 else 3
    if (f.size - 1) % skip:
        raise ValueError("Unaligned frequency list")
    return np.arange(skip if f[0] == 0 else 0, len(f), skip, dtype=int)


def deck(report, density, source):
    ref = report["reference_ohm"]
    frequencies = np.asarray(report["sweep"]["frequency_hz"])[grid(report)]
    lines = ["PCBPhys physical LC ladder - unit incident wave", ".option reltol=1e-9", "Vsrc src 0 ac 2"]
    nodes = ["a0", "b0"]
    counter = 0
    for section in report["sections"]:
        geo = section["geometry"]
        pair = geo["kind"] == "pair"
        lengths = np.asarray([geo["length_mm"]] * 2 if pair else geo["lengths_mm"])
        cells = max(1, int(np.ceil(density * max(lengths))))
        l = np.asarray(section["l_h_m"]) * lengths * 1e-3 / cells
        c = np.asarray(section["c_f_m"]) * lengths * 1e-3 / (2 * cells)
        for _ in range(cells):
            counter += 1
            n = counter
            old = nodes.copy()
            for k, label in enumerate(("a", "b")):
                if not lengths[k]:
                    continue
                nodes[k] = f"{label}{n}"
                lines.append(f"L{label}{n} {old[k]} {nodes[k]} {l[k, k]:.17g}")
                cap = c[k].sum()
                if not cap > 0:
                    raise ArithmeticError("Nonpositive capacitance to reference")
                lines.extend(
                    [f"C{label}{n}l {old[k]} 0 {cap:.17g}", f"C{label}{n}r {nodes[k]} 0 {cap:.17g}"]
                )
            if pair:
                kappa = l[0, 1] / np.sqrt(l[0, 0] * l[1, 1])
                if not 0 < kappa < 1 or not c[0, 1] < 0:
                    raise ArithmeticError("No resolved mutual branch")
                lines.extend(
                    [
                        f"K{n} La{n} Lb{n} {kappa:.17g}",
                        f"Cm{n}l {old[0]} {old[1]} {-c[0, 1]:.17g}",
                        f"Cm{n}r {nodes[0]} {nodes[1]} {-c[0, 1]:.17g}",
                    ]
                )
    ports = ["a0", "b0", *nodes]
    for i, port in enumerate(ports):
        supply = "src" if source == i else "0"
        lines.append(f"Rp{i} {port} {supply} {ref:.17g}")
    lines.extend(
        [
            ".save " + " ".join("V(" + p + ")" for p in ports),
            f".ac lin {len(frequencies)} {frequencies[0]:.17g} {frequencies[-1]:.17g}",
            ".end",
        ]
    )
    return "\n".join(lines) + "\n", ports


def generate(library, dest=OUT):
    engine = AC(library)
    archive = {}
    records = {}
    for name in CASES:
        report = solve(decode((EX / (name + ".json")).read_bytes()), base_dir=EX)
        if report["status"] != "ok":
            raise ArithmeticError(report["quality"])
        for level in LEVELS:
            key = f"{name}-{level}"
            hashes = []
            s = []
            for port in range(4):
                netlist, nodes = deck(report, level, port)
                f, v = engine.ac(netlist, nodes)
                data = netlist.encode("ascii")
                archive[f"{key}-source{port + 1}"] = np.frombuffer(data, dtype=np.uint8)
                hashes.append(sha256(data).hexdigest())
                v[:, port] -= 1.0
                s.append(v)
                np.testing.assert_allclose(
                    f, np.asarray(report["sweep"]["frequency_hz"])[grid(report)], rtol=1e-12
                )
            response = np.stack(s, axis=2)
            archive[key + "-s"] = response
            archive[key + "-f"] = f
            records[key] = {
                "decks_sha256": hashes,
                "s_sha256": sha256(response.tobytes()).hexdigest(),
                "points": len(f),
            }
            print(key, len(f), "points", flush=True)
    meta = {
        "format": "pcbphys.coupling.spice/1",
        "ngspice": engine.version,
        "library_sha256": engine.sha,
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "helper_sha256": sha256(Path(native.__file__).read_bytes()).hexdigest(),
        "records": records,
    }
    archive["manifest"] = np.frombuffer(json.dumps(meta, sort_keys=True).encode("utf8"), dtype=np.uint8)
    dest.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(dest, **archive)


def benchmark(reports, path=OUT):
    rows = {}
    with np.load(path, allow_pickle=False) as raw:
        meta = decode(raw["manifest"].tobytes())
        if (
            sha256(Path(__file__).read_bytes()).hexdigest() != meta["script_sha256"]
            or sha256(Path(native.__file__).read_bytes()).hexdigest() != meta["helper_sha256"]
        ):
            raise ValueError("Refresh the external AC simulation")
        for name in CASES:
            records = []
            report = reports[name]
            data = report["sweep"]
            idx = grid(report)
            ref = (np.array(data["s_real"]) + 1j * np.array(data["s_imag"]))[idx]
            for level in LEVELS:
                key = f"{name}-{level}"
                record = meta["records"][key]
                for p in range(4):
                    stored = raw[f"{key}-source{p + 1}"].tobytes()
                    if (
                        stored != deck(report, level, p)[0].encode("ascii")
                        or record["decks_sha256"][p] != sha256(stored).hexdigest()
                    ):
                        raise ValueError("AC deck or L/C source mismatch")
                s = raw[key + "-s"]
                if s.shape != ref.shape or sha256(s.tobytes()).hexdigest() != record["s_sha256"]:
                    raise ValueError("Invalid response")
                np.testing.assert_allclose(
                    raw[key + "-f"], np.array(data["frequency_hz"])[idx], rtol=1e-12
                )
                err = abs(ref - s)
                records.append(
                    {
                        "cells_per_mm": level,
                        "points": len(s),
                        "max_s_abs": float(err.max()),
                        "max_next_abs": float(err[:, 1, 0].max()),
                        "max_fext_abs": float(err[:, 3, 0].max()),
                    }
                )
            rows[name] = records
    body = {
        "format": "pcbphys.coupling.ac-check/1",
        "ngspice": meta["ngspice"],
        "record_sha256": sha256(path.read_bytes()).hexdigest(),
        "cases": rows,
        "summary": {
            k: max(t[-1][k] for t in rows.values())
            for k in ("max_s_abs", "max_next_abs", "max_fext_abs")
        },
        "scope": "Physical-basis lumped LC ladders driven one port at a time. Shared L,C, no independent field validation or measurements.",
    }
    return {**body, "result_sha256": digest(body)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--library", required=True, type=Path)
    p.add_argument("--out", type=Path, default=OUT)
    opt = p.parse_args()
    generate(opt.library, opt.out)
    reports = {s: solve(decode((EX / (s + ".json")).read_bytes()), base_dir=EX) for s in CASES}
    print(benchmark(reports, opt.out)["summary"])
