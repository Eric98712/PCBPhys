"""Detached two- and four-port exports. Never substitute a local window for a circuit."""

from __future__ import annotations

from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

from ..contract import digest
from ..si.export import accepted_arrays
from ..si.network import inspect_network
from .route_network import SCOPE
from .route_pair_network import PORTS
from .route_pair_network import SCOPE as PAIR_SCOPE
from .route_schema import RouteRequest
from .schema import BoardResult


def _signed(d):
    if not isinstance(d, dict) or d.get("result_sha256") != digest(
        {k: v for k, v in d.items() if k != "result_sha256"}
    ):
        raise ValueError("Report digest mismatch")


def _circuit_arrays(raw, req):
    n = 4 if req.nets else 2
    if (
        not req.circuit
        or raw.get("format") != "pcbphys.route.circuit/1"
        or raw.get("scope") != (PAIR_SCOPE if req.nets else SCOPE)
        or raw.get("specification") != req.model_dump()
        or raw.get("port_order") != req.circuit.ports
        or raw.get("reference_ohm") != req.reference_ohm
    ):
        raise ValueError("Inconsistent circuit specification")
    z = raw["sweep"]
    f = np.asarray(z["frequency_hz"], float)
    a, b = (np.asarray(z[k], float) for k in ("s_real", "s_imag"))
    if (
        a.shape != b.shape
        or a.shape != (req.sweep.points, n, n)
        or not np.array_equal(f, np.linspace(req.sweep.start_hz, req.sweep.stop_hz, req.sweep.points))
    ):
        raise ValueError("Inconsistent circuit grid")
    s = a + 1j * b
    if not np.isfinite(s).all():
        raise ValueError("Non-finite circuit waves")
    q = inspect_network(s, False)
    if q["reciprocity_max_abs"] > 1e-9 or q["max_singular_value"] > 1 + 1e-8:
        raise ValueError("Circuit is not passive and reciprocal")
    return f, s


def write_route_touchstone(report, path, *, analysis, window=None, circuit=False):
    """Require a local window ID or an explicitly requested conditional circuit."""
    BoardResult.model_validate(report)
    _signed(report)
    item = report["analyses"].get(analysis)
    if (
        not item
        or item["kind"] != "route"
        or not item["result"]
        or type(circuit) is not bool
        or (window is not None) == circuit
    ):
        raise ValueError("Select one route and either a window ID or its circuit")
    result = item["result"]
    _signed(result)
    if result.get("basis") == "conditional_nominal_stackup":
        raise ValueError("Resolve the nominal stackup mismatch before Touchstone export")
    if result["summary"].get("reference_conditions"):
        raise ValueError("Resolve the reference conflicts before Touchstone export")
    sha = report["board"]["board_sha256"]
    req = RouteRequest.model_validate(result["specification"])
    if req.nets and not circuit:
        raise ValueError("Differential routes require an accepted four-port circuit")
    if (
        result.get("format") != "pcbphys.route.result/1"
        or item["board_sha256"] != sha
        or result["board_sha256"] != sha
        or result["provenance"]["input_sha256"] != digest(req.model_dump())
    ):
        raise ValueError("Route, task or board mismatch")
    if circuit:
        r = result.get("circuit")
        if not req.circuit or not r or r["status"] != "ok" or r["quality"]["passed"] is not True:
            raise ValueError("Circuit unavailable")
        _signed(r)
        if r["board_sha256"] != sha:
            raise ValueError("Circuit source mismatch")
        if req.nets:
            if (
                item["status"] != "ok"
                or result["status"] != "ok"
                or r["provenance"].get("port_roles") != PORTS
                or (result["transitions"] and req.sweep.stop_hz >= 1e9)
            ):
                raise ValueError("Inconsistent differential circuit")
            label = f"Scope {PAIR_SCOPE} - ideal pads and bends, coupling on accepted windows only"
            net = " / ".join(req.nets)
        else:
            label = (
                "CONDITIONAL CIRCUIT - ideal junctions, supplied loads, explicit or automatic via models"
            )
            net = req.net
            series = result["summary"].get("series_resistor")
            if series != r["provenance"].get("series_resistor"):
                raise ValueError("Inconsistent series resistor")
            if series:
                if series["nets"][0] != req.net:
                    raise ValueError("Inconsistent series resistor")
                net = " / ".join(series["nets"])
                label += f", {series['reference']} series {series['series_ohm']:g} ohm"
            if r["provenance"].get("disturbances_by_run"):
                label += ", local corridor-edge disturbances omitted"
        ports = ", ".join(req.circuit.ports)
        f, waves = _circuit_arrays(r, req)
    else:
        parts = [(run, w) for run in result["runs"] for w in run["windows"] if w["id"] == window]
        if len(parts) != 1:
            raise ValueError("Missing or ambiguous route window")
        run, w = parts[0]
        r = w["result"]
        geo = r["geometry"]
        spec = r["specification"]
        net = run.get("net", req.net)
        segment = {"length_mm": w["length_mm"], "width_mm": run["width_mm"], "gap_mm": None}
        if w.get("basis") == "grounded_coplanar":
            rails = w.get("geometry", {})
            gaps = rails.get("coplanar_gap_mm", [])
            if (
                len(gaps) != 2
                or gaps[0] != gaps[1]
                or geo.get("section") != rails
                or geo.get("basis") != w["basis"]
                or rails.get("grounding") != "ideal_reference_net"
            ):
                raise ValueError("Coplanar window geometry mismatch")
            segment["coplanar_gap_mm"] = gaps[0]
        if (
            w["status"] != "ok"
            or geo["scope"] != "local_straight_window"
            or geo["board_sha256"] != sha
            or geo["signal_layer"] != run["layer"]
            or geo["reference_layers"] != run["reference_layers"]
            or geo["reference_net"] != req.reference_net
            or geo["line_ids"] != run["line_ids"]
            or geo["clearance_mm"] != req.clearance_mm
            or net not in result["summary"].get("series_resistor", {}).get("nets", [req.net])
            or geo["net_names"] != [net]
            or geo["start_mm"] != w["start_mm"]
            or geo["end_mm"] != w["end_mm"]
            or req.reference_ohm != r["reference_ohm"]
            or spec["sweep"] != req.sweep.model_dump()
            or spec["settings"] != req.settings.model_dump()
            or spec["loss"] != req.loss.model_dump()
            or spec["segments"] != [segment]
        ):
            raise ValueError("Window source mismatch")
        f, waves = accepted_arrays(r)
        label = f"LOCAL WINDOW {window} - no end-to-end SI. Layer {run['layer']}"
        if "coplanar_gap_mm" in segment:
            label += f", CPWG ideal ground each side at {segment['coplanar_gap_mm']:g} mm"
        if geo.get("disturbances"):
            label += ", local corridor-edge disturbances omitted"
        ports = f"{w['start_mm']} to {w['end_mm']} mm"
    out = Path(path)
    suffix = ".s4p" if req.nets else ".s2p"
    if (
        out.suffix.lower() != suffix
        or ":" in out.name
        or any(p.suffix.lower() == ".eprj3" for p in out.resolve().parents)
        or out.is_symlink()
        or (out.exists() and (not out.is_file() or out.stat().st_nlink != 1))
    ):
        raise ValueError(f"Use a detached regular {suffix}")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with NamedTemporaryFile(
            mode="w", encoding="ascii", errors="backslashreplace", delete=False, dir=out.parent
        ) as stream:
            tmp = Path(stream.name)
            for line in (
                label,
                "Ports " + ports,
                "Net " + net,
                "board_sha256 " + sha,
                "result_sha256 " + r["result_sha256"],
                "Numerical model only. No hardware validation.",
            ):
                stream.write("! PCBPhys " + " ".join(line.splitlines()) + "\n")
            if req.nets:
                stream.write("! Ports: near1, near2, far1, far2\n")
                stream.write("! PCBPhys Port order " + ", ".join(PORTS) + "\n")
                stream.write(f"! PCBPhys Single-ended reference {req.reference_ohm:.17g} ohm per port\n")
                stream.write("! PCBPhys Provenance " + " ".join(req.circuit.source.splitlines()) + "\n")
                if result["transitions"]:
                    stream.write(
                        "! PCBPhys Symmetric quasi-static via pi pairs <1 GHz, mutual coupling omitted.\n"
                    )
            elif circuit and any(
                l["kind"] == "via" and l["model"].get("scope") == "automatic_quasistatic_via_pi"
                for l in r["links"].values()
            ):
                stream.write(
                    "! Automatic quasi-static via pi estimate <= 1 GHz; uncalibrated empirical capacitance.\n"
                )
            stream.write(f"# Hz S RI R {req.reference_ohm:.17g}\n")
            for hz, m in zip(f, waves, strict=True):
                # Only two-port files use the 11,21,12,22 exception to row order.
                for i, row in enumerate(m if req.nets else m.T.reshape(1, 4)):
                    prefix = f"{hz:.17g} " if i == 0 else "  "
                    stream.write(prefix + " ".join(f"{x.real:.17g} {x.imag:.17g}" for x in row) + "\n")
        tmp.replace(out)
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)
