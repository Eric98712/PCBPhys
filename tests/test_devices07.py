"""Source, topology, mounting and sampled-band controls for equivalent devices."""

from pathlib import Path

import numpy as np
import pytest

from pcbphys import devices
from pcbphys.contract import decode
from pcbphys.devices.fit import fit_series_rlc

ROOT = Path(__file__).resolve().parents[1] / "examples"


def load(name="devices/decap.json"):
    return decode((ROOT / name).read_bytes())


def fit(data=None, **opts):
    return fit_series_rlc(
        data if data is not None else (ROOT / "devices/reference.s1p").read_bytes(),
        identifier="fit",
        revision="1",
        origin="illustrative",
        source="synthetic",
        package="test",
        reference_plane="mounted_port",
        temperature_c=20,
        bias_v=0,
        **opts,
    )


def test_decap_scenarios_resonance_and_independent_objects():
    data = load()
    report = devices.solve(data)
    devices.verify(report)
    assert report["status"] == "ok" and len(report["variants"]) == 9
    row = report["variants"][0]
    assert row["effective_parameters"] == pytest.approx({"r_mohm": 10, "l_nh": 0.48, "c_nf": 100})
    assert row["series_resonance_hz"] == pytest.approx(1 / (2 * np.pi * np.sqrt(0.48e-9 * 100e-9)))
    assert row["z_imag_ohm"][0] < 0 < row["z_imag_ohm"][-1]
    assert all(x == pytest.approx(0.01) for x in row["z_real_ohm"])
    report["model"]["parameters"]["c_nf"]["high"] = 1
    with pytest.raises(ValueError):
        devices.verify(report)
    assert devices.lookup(data["model"]).parameters["c_nf"].high == 110


@pytest.mark.parametrize(
    "change",
    [
        {"temperature_c": 71},
        {"bias_v": 3.5},
        {"frequencies_hz": [1e9]},
        {"frequencies_hz": [0.0]},
    ],
)
def test_outside_domain(change):
    r = devices.solve({**load(), **change})
    assert r["status"] == "abstain" and not r["variants"] and r["reasons"]


@pytest.mark.parametrize(
    "change",
    [
        {"model": "unknown"},
        {"mounting": None},
        {"model": "example.bulk.10u"},
        {"mounting": {"l_nh": -0.1, "r_mohm": 5, "source": "bad"}},
        {"frequencies_hz": [1e6, 1e6]},
        {"frequencies_hz": [float("nan")]},
    ],
)
def test_no_implicit_assumptions(change):
    with pytest.raises(ValueError):
        devices.solve({**load(), **change})


def test_dc_card_has_no_unreported_inductance():
    task = load("devices/shunt.json")
    result = devices.solve(task)
    assert result["model"]["origin"] == "published_nominal"
    assert result["variants"][0]["z_real_ohm"] == [0.0005]
    assert devices.solve({**task, "frequencies_hz": [1.0]})["status"] == "abstain"
    original = load("kelvin.json")
    job = devices.apply(original, "SHUNT", task["model"], temperature_c=20, bias_v=0)
    assert job["resistors"][0]["resistance_ohm"] == 0.0005
    assert original["resistors"][0]["resistance_ohm"] == 0.001
    from pcbphys.evaluate import solve

    assert solve(job).report["status"] == "ok"
    with pytest.raises(ValueError, match="actual temperature"):
        devices.apply(original, "SHUNT", task["model"], temperature_c=21, bias_v=0)


def test_pdn_adapter_matches_original_example():
    from pcbphys.pdn import solve

    task = load()
    original = load("pdn/shared.pdn")
    copy = devices.apply(
        original, "C2", task["model"], temperature_c=20, bias_v=1.8, mounting=task["mounting"]
    )
    result = solve(copy)
    assert result["status"] == "ok"
    assert [x["peak_mohm"] for x in solve(original)["probes"]] == pytest.approx(
        [x["peak_mohm"] for x in result["probes"]]
    )
    with pytest.raises(ValueError, match="topology"):
        devices.apply(original, "C2", "example.vrm.off", temperature_c=20, bias_v=0)
    with pytest.raises(ValueError, match="Unknown circuit"):
        devices.apply(original, "C3", "example.bulk.10u", temperature_c=20, bias_v=0)


def test_si_adapter_checks_actual_edge_band():
    original = load("si/sampling.json")
    copy = devices.apply(original, "far", "example.sense.input", temperature_c=20, bias_v=1.8)
    assert copy["victim"]["far"]["capacitance_pf"] == 3
    from pcbphys.si import solve

    assert solve(copy, base_dir=ROOT / "si")["status"] == "ok"
    original["edge"]["rise_ps"] = 5.0
    with pytest.raises(ValueError, match="frequency"):
        devices.apply(original, "near", "example.termination.50", temperature_c=20, bias_v=0)


@pytest.mark.parametrize("path", ["planes/sensitivity.json", "planes/polygon.json"])
def test_planar_device_preserves_topology(path):
    from pcbphys.planes import PlanesTask

    job = load(path)
    card = load()
    copy = devices.apply(
        job, "C2", card["model"], temperature_c=20, bias_v=1.8, mounting=card["mounting"]
    )
    parsed = PlanesTask.model_validate(copy)
    assert parsed.pdn.format == job["pdn"]["format"]
    assert next(x for x in parsed.pdn.shunts if x.id == "C2").l_nh == pytest.approx(0.48)


@pytest.mark.parametrize("index", range(6))
def test_all_cards_native_reference(index, native_core):
    card = devices.catalog()["models"][index]
    band = card["domain"]
    task = {
        **load(),
        "model": card,
        "bias_v": 0,
        "frequencies_hz": sorted({band["min_hz"], band["max_hz"]}),
    }
    if card["id"] != "example.mlcc.100n":
        del task["mounting"]
    ref = devices.solve(task)
    with native_core.activate():
        result = devices.solve(task)
    assert result["backend"] == native_core.identity and result["variants"]
    for left, right in zip(ref["variants"], result["variants"], strict=True):
        np.testing.assert_allclose(left["z_real_ohm"], right["z_real_ohm"], rtol=1e-11)
        np.testing.assert_allclose(left["z_imag_ohm"], right["z_imag_ohm"], rtol=1e-11)
    assert devices.lookup(card["id"]).model_dump() == card


def test_local_card_provenance_and_reserved_ids():
    card = devices.lookup("example.bulk.10u").model_dump()
    card["origin"] = "vendor_data"
    with pytest.raises(ValueError, match="SHA-256"):
        devices.lookup(card)
    card["data_sha256"] = "a" * 64
    with pytest.raises(ValueError, match="distinct ID"):
        devices.lookup(card)
    card["id"] = "local.part"
    assert devices.lookup(card).origin == "vendor_data"
    card["parameters"]["q"] = {"nominal": 1, "low": 1, "high": 1}
    with pytest.raises(ValueError, match="exactly"):
        devices.lookup(card)


def test_s1p_fit_and_injection():
    result = fit()
    assert result["holdout_max_relative_error"] < 1e-10
    assert result["fit_points"] + len(result["holdout_hz"]) == 16
    card = result["model"]
    assert {k: v["nominal"] for k, v in card["parameters"].items()} == pytest.approx(
        {"r_mohm": 25, "l_nh": 1.5, "c_nf": 1000}
    )
    data = load("pdn/shared.pdn")
    with pytest.raises(ValueError, match="frequency"):
        devices.apply(data, "C2", card, temperature_c=20, bias_v=0)
    data["sweep"].update(start_hz=1e5, stop_hz=2e7)
    updated = devices.apply(data, "C2", card, temperature_c=20, bias_v=0)
    assert updated["shunts"][-1]["c_nf"] == pytest.approx(1000)


@pytest.mark.parametrize(
    "sample", [b"", b"garbage", b"# Hz S RI R 50\n1 0 1", b"# MHz S DB R 50\n0 -30 -5"]
)
def test_invalid_s1p(sample):
    with pytest.raises(ValueError):
        fit(sample)


@pytest.mark.parametrize("encoding", ["RI", "DB", "MA"])
def test_reject_non_series_capture_and_outlying_holdout(encoding):
    raw = (ROOT / "devices/reference.s1p").read_text(encoding="ascii").splitlines()[2:]

    def encode(rows):
        lines = [f"# MHz S {encoding} R 50"]
        for i, (f, re, im) in enumerate(rows):
            s = complex(re, im)
            a, b = {
                "RI": (s.real, s.imag),
                "MA": (abs(s), np.angle(s, deg=True)),
                "DB": (20 * np.log10(abs(s)), np.angle(s, deg=True)),
            }[encoding]
            lines.append(f"{f} {a} {b}")
        return "\n".join(lines).encode()

    rows = [list(map(float, line.split())) for line in raw]
    assert fit(encode(rows))["holdout_max_relative_error"] < 1e-9
    rows[1][1] = -0.972
    with pytest.raises(ValueError, match="ceiling"):
        fit(encode(rows))
    rows[1][1] = -1.2
    with pytest.raises(ValueError, match="dissipative"):
        fit(encode(rows))
