"""Independent voltage/current boundary equations on high-order triangle fields.

Use no port-wave reduction. Solve the four linear terminal equations directly
for each frequency and common capacitor. The individual load witnesses are
checked against ngspice separately.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.constants import c
from scipy.linalg import expm
from tools.multilayer_replay import read, sha, signed

from benchmarks import coupling_reference as ref
from benchmarks.external.coupling_loads import WITNESS_PF

STUDIES = ("contiguous", "separated", "partial-4", "partial-4-wide")
CAPS = (0.5, WITNESS_PF, 2.0, 5.0)


def _independent(report, single, pair):
    """Physical sections. Match every width and dielectric before using archived P2."""
    stack = report["resolved_stackup"]
    a = single["input"]
    if (
        stack["kind"] != "microstrip"
        or stack["er"] != 4.2
        or stack["height_mm"] != 0.2
        or stack["thickness_mm"] != 0.035
        or report["context"]["coating"] is not None
        or a["widths_mm"] != [0.4, 0.24]
        or a["stackup"]["lower_plies"] != [{"height_mm": 0.2, "er": 4.2}]
        or a["stackup"]["thickness_mm"] != 0.035
    ):
        raise ValueError("Unmatched material or conductor")
    separate = dict(zip(a["widths_mm"], single["levels"][-1]["isolated"], strict=True))
    segments = []
    for piece in report["sections"]:
        g = piece["geometry"]
        if g["kind"] == "pair":
            item = pair["cases"][{0.27: "short", 0.67: "wide"}[g["gap_mm"]]]
            if item["case"] != [*g["widths_mm"], g["gap_mm"], 0.035, [[0.2, 4.2]], [], 1.0]:
                raise ValueError("P2 geometry mismatch")
            cap = np.asarray(item["levels"][-1]["c_f_m"])
            vacuum = np.asarray(item["levels"][-1]["vacuum_f_m"])
        else:
            plates = [separate[w]["plates"] for w in g["widths_mm"]]
            cap, vacuum = (
                np.diag([p[k]["pf_per_m"][0][0] for p in plates]) * 1e-12 for k in ("bare", "vacuum")
            )
        segments.append({"geometry": g, "c_f_m": cap, "l_h_m": np.linalg.inv(vacuum) / c**2})
    return segments


def _transfer(segments, z, hz):
    mat = np.broadcast_to(np.eye(4), (len(hz), 4, 4))
    for seg in segments:
        block = ref._blocks(seg, z)
        # scipy.linalg.expm supports stacks. Physical state [V1,V2,Z I1,Z I2].
        mat = expm((-2j * np.pi * hz[:, None, None]) * block) @ mat
    return mat


def boundary(mat, hz, z, near, caps):
    """1 V open-circuit, 50 ohm source and far1, near2 resistor, far2 shunt RC."""
    caps = np.asarray(caps)
    rhs = np.array([1.0, 0.0, 0.0, 0.0])
    fixed = np.empty_like(mat)
    fixed[:, 0] = [1, 0, 50 / z, 0]
    fixed[:, 1] = [0, z / near, 0, 1]
    fixed[:, 2] = mat[:, 2] - z / 50 * mat[:, 0]
    fixed[:, 3] = mat[:, 3] - z / 1e6 * mat[:, 1]
    out = []
    for i in range(0, len(caps), 32):
        values = caps[i : i + 32]
        system = np.broadcast_to(fixed, (len(values), *fixed.shape)).copy()
        system[:, :, 3] -= (2j * np.pi * z * 1e-12 * values[:, None, None] * hz[None, :, None]) * mat[
            None, :, 1
        ]
        state = np.linalg.solve(system, rhs)
        error = abs((system @ state[..., None])[..., 0] - rhs).max()
        if not error < 1e-9:
            raise ArithmeticError("V/I boundary equation failed")
        out.append((mat[None, :, 1] * state).sum(axis=-1))
    return np.concatenate(out)


def benchmark(reports):
    single = read(ref.DEST / "ranking-fields.json")
    pair = read(ref.DEST / "p2.json")
    records = {}
    curves = []
    caps = np.linspace(0.5, 5, 181)
    for k in STUDIES:
        r = reports[k]
        sweep = r["specification"]["sweep"]
        hz = np.linspace(sweep["start_hz"], sweep["stop_hz"], (sweep["points"] - 1) * 16 + 1)
        seg = _independent(r, single, pair)
        m = _transfer(seg, 50, hz)
        near = 50 if k.startswith("partial") else 300
        volt = boundary(m, hz, 50, near, np.r_[CAPS, caps])
        idx = abs(volt).argmax(axis=1)
        peak = abs(volt).max(axis=1)
        values = [
            {"c_pf": v, "peak_v_per_v": float(peak[i]), "frequency_hz": float(hz[idx[i]])}
            for i, v in enumerate(CAPS)
        ]
        curve = peak[len(CAPS) :]
        curves.append(curve)
        records[k] = {
            "report_sha256": r["result_sha256"],
            "points": len(hz),
            "near2_ohm": near,
            "checks": values,
            "peaks_v_per_v": curve.tolist(),
            "max_at_pf": float(caps[curve.argmax()]),
            "maximum_v_per_v": float(curve.max()),
        }
    phase = curves[1] - curves[0]
    spacing = curves[3] - curves[2]
    return signed(
        {
            "format": "pcbphys.loads.direct/1",
            "script_sha256": sha(Path(__file__)),
            "helper_sha256": sha(Path(ref.__file__)),
            "pair_sha256": pair["result_sha256"],
            "isolated_sha256": single["result_sha256"],
            "hardware_validation": "not_established",
            "scope": "Independent P2 fields. Transfer matrices in V and I with 1 V Thevenin, 50 ohm source and far1, far2 receiver 1 Mohm parallel C. Discrete C and frequency comparisons only.",
            "caps_pf": caps.tolist(),
            "cases": records,
            "summary": {
                "phase_delta_min": float(phase.min()),
                "phase_delta_max": float(phase.max()),
                "spacing_delta_max": float(spacing.max()),
                "spacing_delta_min": float(spacing.min()),
            },
        }
    )
