"""A finite tail can contribute to a first moment with little peak voltage."""

from __future__ import annotations

from xml.etree import ElementTree as ET

import numpy as np
import pytest
from benchmarks import loop_tail as tail


def example():
    t = np.arange(0, 30, 0.005)
    i = np.exp(-((t - 1.5) ** 2))
    u = 0.5 * (4 + 2.3 * (-2 * (t - 1.5))) * i
    return {"port_ut_1": (t * 1e-9, u, 5e-12), "port_it_1": (t * 1e-9, i, 5e-12)}


@pytest.mark.parametrize("offset", [0, 1e-5, -1e-5])
@pytest.mark.parametrize("start", [12, 21])
def test_late_contribution_identity(offset, start):
    p = example()
    original = tail.pulse.moment(p, 10e-9)["series_nh"]
    t, u, _ = p["port_ut_1"]
    u[t >= start * 1e-9] += offset
    r = tail.contributions(p, 30e-9, 10e-9)
    assert r["full_nh"] == pytest.approx(r["early_voltage_nh"] + r["late_voltage_nh"])
    assert r["early_voltage_nh"] == pytest.approx(original, abs=1e-11)
    assert abs(r["late_voltage_nh"]) < 1e-25 if offset == 0 else offset * r["late_voltage_nh"] < 0
    assert r["late_peak_relative_to_peak"] < 1e-5


def test_drifting_voltage_is_weighed_by_time():
    p, q = example(), example()
    p["port_ut_1"][1][2400:2500] += 1e-5
    q["port_ut_1"][1][4400:4500] += 1e-5
    r, s = [tail.contributions(a, 30e-9, 10e-9) for a in (p, q)]
    assert abs(s["late_voltage_nh"]) > 1.8 * abs(r["late_voltage_nh"])
    assert tail.estimate(p, q, 10e-9)["moment_nh"] == pytest.approx(0, abs=1e-12)
    assert tail.estimate(p, q, 30e-9)["moment_nh"] < 0


@pytest.mark.parametrize("cut", [0, 30e-9, 40e-9])
def test_invalid_cut(cut):
    with pytest.raises(ArithmeticError):
        tail.contributions(example(), 30e-9, cut)


def test_xml_must_match_beyond_time_and_display_color(tmp_path):
    old = tail.pulse.OUT / "base2_slot.xml"
    new = tmp_path / "slot.xml"
    tree = ET.parse(old)
    root = tree.getroot()
    root.find("FDTD").set("MaxTime", str(tail.CAP))
    next(root.iter("FillColor")).set("R", "12")
    # Preserve the serialized whitespace inside the original data model.
    tree.write(new)
    assert tail.model(old, tail.CUT) == tail.model(new, tail.CAP)
    with pytest.raises(ArithmeticError):
        tail.model(new, tail.CUT)
    root.find("FDTD/Excitation").set("fc", "1e9")
    tree.write(new)
    assert tail.model(old, tail.CUT) != tail.model(new, tail.CAP)


@pytest.mark.parametrize(
    "alter,reason",
    [
        ("source", "record source"),
        ("xml", "record source"),
        ("excitation", "spatial or excitation"),
        ("parent", "record source"),
        ("clock", "tail clocks"),
        ("missing", "length or probe names"),
        ("duration", "length or probe names"),
    ],
)
def test_long_run_rejects_unmatched_data(alter, reason, tmp_path):
    import json
    from shutil import copyfile

    name = "base2_solid"
    xml = tmp_path / (name + ".xml")
    path = tmp_path / (name + ".json")
    copyfile(tail.OUT / xml.name, xml)
    raw = json.loads((tail.OUT / path.name).read_bytes())
    if alter == "source":
        raw["script_sha256"] = "0" * 64
    elif alter == "parent":
        raw["parent_json_sha256"] = "0" * 64
    elif alter == "xml":
        xml.write_bytes(xml.read_bytes() + b"\n")
    elif alter == "excitation":
        tree = ET.parse(xml)
        tree.getroot().find("FDTD/Excitation").set("fc", "2e9")
        tree.write(xml)
        raw["xml_sha256"] = tail.fw.sha(xml)
    elif alter == "clock":
        raw["probes"]["port_it_1"][550][0] += 3e-15
    elif alter == "missing":
        raw["probes"].pop("port_ut_1")
    elif alter == "duration":
        raw["actual_time_s"] = tail.CUT
    path.write_text(json.dumps(raw), encoding="utf-8")
    with pytest.raises(ArithmeticError, match=reason):
        tail.load(name, tmp_path)
