"""Independent time-domain RL circuit and analytic free-space field comparisons."""

from __future__ import annotations

import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
from benchmarks.external.si_spice import Engine
from scipy.integrate import quad

from pcbphys import bounce, emi
from pcbphys.contract import decode, digest
from pcbphys.review import check_outputs, emit

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "examples/bounce/shared.json"
FIELD = ROOT / "examples/emi/return.json"


def deck(step_ps):
    # Voltages are taken at local returns to the remote SPICE zero. No
    # PCBPhys interpolation, derivative or voltage samples drive this deck.
    return f"""Two independent drivers with one shared return
.option method=gear maxord=2 reltol=1e-8 abstol=1e-12 vntol=1e-9
.func clip(x) {{min(max(x,0),1)}}
.func edge(x) {{clip(x)*clip(x)*(3-2*clip(x))}}
.func pulse01(t) {{edge((t-2n)/1n)-edge((t-6n)/1n)}}
B1 0 io1 I={{.12*pulse01(time)}}
B2 0 io2 I={{.08*pulse01(time)}}
R1 io1 p1 8m
L1 p1 mid .25n
R2 io2 p2 10m
L2 p2 mid .40n
R3 adc p3 5m
L3 p3 mid .15n
R4 mid ret 4m
L4 ret 0 .35n
.save v(io1) v(io2) v(adc)
.tran {step_ps}p 10n 0 {step_ps}p
.end
"""


def _check(engine, report, step_ps):
    netlist = deck(step_ps)
    t, y = engine.run(netlist, ["io1", "io2", "adc"])
    time = t * 1e-3
    trace = report["waveform"]
    knots = np.array(trace["knots_ns"])
    j = np.clip(np.searchsorted(knots, time, side="right") - 1, 0, len(knots) - 2)
    u = (time - knots[j]) / np.diff(knots)[j]
    powers = u[:, None] ** np.arange(4)
    pred = np.einsum("ink,ik->ni", np.array(trace["voltage_mv"])[j], powers)
    peaks = [p["maximum"]["mv"] for p in report["probes"]]
    troughs = [p["minimum"]["mv"] for p in report["probes"]]
    if time[-1] < 9.999 or np.max(np.diff(t)) > step_ps * 1.001:
        raise ArithmeticError("ngspice time coverage failed")
    return {
        "step_ps": step_ps,
        "samples": len(time),
        "deck_sha256": sha256(netlist.encode()).hexdigest(),
        "max_waveform_error_mv": float(np.max(abs(pred - y * 1000))),
        "rms_waveform_error_mv": float(np.sqrt(np.mean((pred - y * 1000) ** 2))),
        "max_peak_error_mv": float(np.max(abs(y.max(axis=1) * 1000 - peaks))),
        "max_trough_error_mv": float(np.max(abs(y.min(axis=1) * 1000 - troughs))),
    }


def _field():
    task = decode(FIELD.read_bytes())
    result = emi.solve(task)
    if result["status"] != "ok":
        raise ArithmeticError("Expected accepted field screen")
    # Boresight is perpendicular to the short vertical element. For a
    # rectangular horizontal loop viewed along x, the two y-directed sides
    # differ in phase by k*width. Integrate the current with quadrature.
    task["emitters"] = task["emitters"][:1]
    task["observers"] = task["observers"][:1]
    loop = emi.solve(task)["peaks"][0]["spectrum"]

    def current(t):
        if t < 2 or t > 7:
            return 0.0
        u = min(t - 2, 7 - t, 1)
        return 0.12 * (3 - 2 * u) * u * u

    f = np.array(task["frequencies_hz"])
    k = (2 * np.pi / 299792458.0) * f
    amps = np.array(
        [
            np.sqrt(2.0)
            * 0.1
            * quad(
                lambda t, h=h: current(t) * np.exp(-2j * np.pi * h * t * 1e-9),
                0.0,
                10.0,
                points=[2, 3, 6, 7],
                complex_func=True,
                epsabs=1e-13,
            )[0]
            for h in f
        ]
    )
    # Closed form with vacuum mu0 = 4*pi*1e-7, SI-2019 correction below 1e-9.
    r = 10.0
    exact = (
        1e6 * 1e-7 * 2 * np.pi * f / r * amps * 2 * 0.005 * np.sin(k * 0.025 / 2) * np.exp(-1j * k * r)
    )
    expected = np.zeros((len(f), 3), complex)
    expected[:, 1] = exact
    calculated = np.array(loop["real_uv_m"]) + 1j * np.array(loop["imag_uv_m"])
    error = float(np.max(abs(calculated - expected) / abs(exact[:, None])))
    task["emitters"] = [decode(FIELD.read_bytes())["emitters"][1]]
    task["observers"][0]["at_mm"] = [10040, 10, 9]
    wire = emi.solve(task)["peaks"][0]["spectrum"]
    phasors = np.array([5e-5, 2e-5j, 1e-5 * np.exp(-1j * np.pi / 4)])
    exact = -1j * 1e6 * 1e-7 * 2 * np.pi * f / r * phasors * 0.018 * np.exp(-1j * k * r)
    calculated = np.array(wire["real_uv_m"]) + 1j * np.array(wire["imag_uv_m"])
    expected[:, 1] = 0
    expected[:, 2] = exact
    wire_error = float(np.max(abs(calculated - expected) / abs(exact[:, None])))
    return {
        "loop_max_relative_error": error,
        "element_max_relative_error": wire_error,
        "observers": len(result["peaks"]),
        "frequencies_hz": f.tolist(),
        "max_screened_uv_m": max(p["screened_uv_m"] for p in result["peaks"]),
    }


def run(library):
    engine = Engine(library)
    report = bounce.solve(decode(SOURCE.read_bytes()))
    result = {
        "format": "pcbphys.return.reference/1",
        "hardware_validation": "not_established",
        "driver_sha256": sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
        "ngspice": engine.version,
        "bounce_code_sha256": bounce.code_hash(),
        "emi_code_sha256": emi.code_hash(),
        "backend": report["backend"],
        "return_source_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "field_source_sha256": sha256(FIELD.read_bytes()).hexdigest(),
        "adc_peak_mv": report["probes"][-1]["maximum"]["mv"],
        "transient": [_check(engine, report, step) for step in (5, 2, 1)],
        "field": _field(),
    }
    result["result_sha256"] = digest(result)
    return result


def main():
    from pcbphys.core import run_cli

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("-o", "--out", type=Path)

    def execute(args, parser):
        check_outputs(inputs=[SOURCE, FIELD, args.library], out=args.out, html=None)
        emit(run(args.library), args.out)
        return 0

    return run_cli(parser, None, execute)


if __name__ == "__main__":
    raise SystemExit(main())
