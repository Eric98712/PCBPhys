"""Four-port comparison: port identity, numerical provenance and honest abstention."""

from __future__ import annotations

import json
from copy import deepcopy
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest
from jsonschema import Draft202012Validator

from pcbphys.contract import digest
from pcbphys.coupling.export import accepted_arrays
from pcbphys.coupling.solve import PORTS
from pcbphys.s4p import Observation, check_pair, code_hash
from pcbphys.s4p.__main__ import main
from pcbphys.s4p.reader import read_s4p
from pcbphys.s4p.schema import RESULT, Capture

ROOT = Path(__file__).resolve().parents[1] / "artifacts/coupling"
FILES = [ROOT / (name + ".json") for name in ("partial-4", "partial-4-wide")]
REPORTS = [json.loads(p.read_bytes()) for p in FILES]
ORDER = ["near1", "far1", "near2", "far2"]


def file_bytes(f, s, order, units="Hz", encoding="RI", z=50):
    lines = ["! Generated numeric test", "! Ports: " + ", ".join(order), f"# {units} S {encoding} R {z}"]
    scale = {"Hz": 1, "GHz": 1e9, "MHz": 1e6, "kHz": 1e3}[units]
    for hz, matrix in zip(f, s, strict=True):
        indices = [PORTS.index(v) for v in order]
        for i, r in enumerate(matrix[indices, :][:, indices]):
            prefix = f"{hz / scale:.17g} " if i == 0 else "\t"
            if encoding == "RI":
                pairs = zip(r.real, r.imag, strict=True)
            else:
                values = abs(r)
                if encoding == "DB":
                    values = 20 * np.log10(values)
                pairs = zip(values, np.angle(r, deg=True), strict=True)
            lines.append(prefix + " ".join(f"{a:.17g} {b:.17g}" for a, b in pairs) + " ! row")
    return ("\n".join(lines) + "\n").encode()


def save(folder, name, data, index, order=ORDER):
    p = folder / name
    p.write_bytes(data)
    return {
        "path": name,
        "sha256": sha256(data).hexdigest(),
        "port_order": list(order),
        "prediction_sha256": REPORTS[index]["result_sha256"],
        "absolute_error": 0.0005,
    }


def write_pair(folder, mode="consistent"):
    captures = []
    for index, rep in enumerate(REPORTS):
        f, s = accepted_arrays(REPORTS[1 - index] if mode == "contradicted" else rep)
        factor = 1.0 if mode == "reused" else 0.91
        if mode == "passive" and index == 1:
            factor = 1.03
        if mode == "nonreciprocal" and index == 0:
            s[:, 0, 1] = 0
        if mode == "missing" and index == 0:
            f, s = np.delete(f, 45), np.delete(s, 45, axis=0)
        if mode == "duplicate" and index == 1:
            f, s = accepted_arrays(REPORTS[0])
        if mode == "phase":
            s = s * np.exp(0.3j)
        ports = ORDER if index else PORTS
        data = file_bytes(f, factor * s, ports, z=51 if mode == "z" and index else 50)
        captures.append(save(folder, f"线路{index}.s4p", data, index, ports))
    return {
        "format": "pcbphys.s4p/1",
        "source": "Numerical transformations for software test only",
        "provenance": "numerical",
        "calibration": "Synthetic",
        "reference_planes": "At designated ports",
        "uncertainty_source": "Synthetic test thresholds",
        "reference_ohm": 50,
        "min_hz": 250e6,
        "max_hz": 2e9,
        "max_reciprocity_abs": 0.002,
        "max_passivity_excess": 0.01,
        "baseline": captures[0],
        "candidate": captures[1],
    }


def verify(out):
    RESULT.validate_python(out)
    Draft202012Validator(RESULT.json_schema()).validate(out)
    assert out["hardware_validation"] == "not_established" and out["provenance_verified"] is False
    assert out["code_sha256"] == code_hash()
    assert out["result_sha256"] == digest({k: v for k, v in out.items() if k != "result_sha256"})
    assert bool(out["metrics"]) == (out["status"] == "ok") == (not out["reasons"])


@pytest.mark.parametrize("units", ["Hz", "kHz", "MHz", "GHz"])
@pytest.mark.parametrize("encoding", ["RI", "MA", "DB"])
def test_permuted_nonreciprocal_files_with_known_phases(tmp_path, units, encoding):
    rng = np.random.default_rng(24)
    s = (rng.normal(size=(3, 4, 4)) + 1j * rng.normal(size=(3, 4, 4))) / 10
    f = np.array([1.2e6, 2.5e8, 2e9])
    blob = file_bytes(f, s, ORDER, units, encoding, 75)
    cap = Capture.model_validate(save(tmp_path, "numeric.s4p", blob, 0))
    actual, raw, z = read_s4p(tmp_path, cap, "numerical")
    np.testing.assert_allclose(f, actual, rtol=1e-15)
    np.testing.assert_allclose(s, raw, rtol=1e-14)
    assert z == 75


def test_independent_nonreciprocal_reader(tmp_path):
    rf = pytest.importorskip("skrf")
    f = np.array([100e6, 500e6])
    data = np.arange(1, 33).reshape(2, 4, 4) * (0.005 + 0.002j)
    blob = file_bytes(f, data, ORDER, "MHz", "DB")
    cap = Capture.model_validate(save(tmp_path, "numeric.s4p", blob, 0))
    _, raw, _ = read_s4p(tmp_path, cap, "numerical")
    ref = rf.Network(str(tmp_path / "numeric.s4p"))
    permutation = [ORDER.index(k) for k in PORTS]
    np.testing.assert_allclose(ref.s[:, permutation, :][:, :, permutation], raw, atol=1e-14)


@pytest.mark.parametrize("mode", ["consistent", "contradicted", "phase"])
@pytest.mark.parametrize("metric", ["next", "fext"])
def test_comparable_can_contradict_prediction(tmp_path, mode, metric):
    spec = write_pair(tmp_path, mode)
    Draft202012Validator(Observation.model_json_schema()).validate(spec)
    r = check_pair(*REPORTS, spec, metric=metric, base_dir=tmp_path)
    verify(r)
    d = r["diagnostics"]
    assert len(r["frequency_hz"]) == 141 and d["predicted_delta"] < 0
    assert r["metrics"]["comparison"] == ("contradicted" if mode == "contradicted" else "consistent")
    assert d["observed_delta"] == pytest.approx(
        (-0.91 if mode == "contradicted" else 0.91) * d["predicted_delta"]
    )
    assert d["observed_interval"] == pytest.approx(
        [d["observed_delta"] - 0.001, d["observed_delta"] + 0.001]
    )
    assert (
        d[
            "nominal_opposite_direction_samples"
            if mode == "contradicted"
            else "nominal_same_direction_samples"
        ]
        == 141
    )
    if mode == "phase":
        assert (
            d["baseline"]["max_complex_difference_abs"] > d["baseline"]["max_magnitude_difference_abs"]
        )


@pytest.mark.parametrize(
    "mode,reason",
    [
        ("duplicate", "indistinguishable_captures"),
        ("reused", "baseline_indistinguishable_from_prediction"),
        ("passive", "candidate_passivity"),
        ("nonreciprocal", "baseline_reciprocity"),
        ("unknown", "observation_error_unknown"),
        ("wide", "observation_direction_unresolved"),
    ],
)
def test_insufficient_or_unreliable_data(tmp_path, mode, reason):
    spec = write_pair(tmp_path, mode)
    if mode in ("unknown", "wide"):
        spec["baseline"]["absolute_error"] = None if mode == "unknown" else 0.1
    r = check_pair(*REPORTS, spec, metric="next", base_dir=tmp_path)
    verify(r)
    assert r["metrics"] is None and reason in r["reasons"]
    assert r["diagnostics"]["baseline"]["observed"]["magnitude"] > 0
    if mode == "unknown":
        assert r["diagnostics"]["observed_interval"] is None


@pytest.mark.parametrize(
    "mode",
    [
        "missing",
        "z",
        "edge",
        "bad_id",
        "orientation",
        "copy",
        "sweep",
        "reference",
        "wrong_metric",
        "altered",
        "truncated",
        "range",
        "stale",
        "refused",
        "self_measured",
    ],
)
def test_unmatched_data_must_not_be_interpolated_or_substituted(tmp_path, mode):
    spec = write_pair(tmp_path, mode)
    a, b = deepcopy(REPORTS)
    entry = spec["candidate"]
    if mode == "edge":
        spec["min_hz"] += 1
    if mode == "bad_id":
        entry["prediction_sha256"] = "0" * 64
    if mode == "orientation":
        entry["port_order"] = list(PORTS)
    if mode == "copy":
        entry["sha256"] = spec["baseline"]["sha256"]
    if mode == "sweep":
        b = json.loads((ROOT / "contiguous.json").read_bytes())
    if mode == "reference":
        spec["reference_ohm"] = 60
    if mode == "altered":
        a["sweep"]["s_real"][1][0][1] += 0.01
    if mode == "truncated":
        (tmp_path / entry["path"]).write_bytes(b"truncated\n")
    if mode == "range":
        spec["max_hz"] = spec["min_hz"]
    if mode == "stale":
        b["provenance"]["code_sha256"] = "a" * 64
        entry["prediction_sha256"] = b["result_sha256"] = digest(
            {k: v for k, v in b.items() if k != "result_sha256"}
        )
    if mode == "refused":
        a = json.loads((ROOT / "partial-4-slot.json").read_bytes())
    if mode == "self_measured":
        spec["provenance"] = "measured"
        raw = (ROOT / "partial-4-wide.s4p").read_bytes()
        spec["candidate"] = save(tmp_path, "copy.s4p", raw, 1, PORTS)
    with pytest.raises(ValueError):
        check_pair(a, b, spec, metric="other" if mode == "wrong_metric" else "next", base_dir=tmp_path)


@pytest.mark.parametrize(
    "path",
    [
        "../f.s4p",
        "..\\f.s4p",
        "/f.s4p",
        "C:\\f.s4p",
        "a.s4p:stream.s4p",
        "a.s2p",
        "f/./a.s4p",
        "~/../a.s4p",
        "a\x00.s4p",
    ],
)
def test_relative_four_port_files_only(tmp_path, path):
    spec = write_pair(tmp_path)
    spec["candidate"]["path"] = path
    with pytest.raises(ValueError):
        Observation.model_validate(spec)


@pytest.mark.parametrize(
    "fault",
    [
        "no_header",
        "repeated",
        "z_param",
        "2.0",
        "mixed",
        "impedance",
        "missing_entry",
        "short",
        "time",
        "nan",
        "inf",
        "value",
        "negative",
        "duplicate_port",
    ],
)
def test_reader_rejects_ambiguous_data(tmp_path, fault):
    raw = file_bytes(np.array([1, 2]), np.ones((2, 4, 4), complex), ORDER).decode()
    if fault == "no_header":
        raw = raw.replace("# Hz S RI R 50", "")
    if fault == "repeated":
        raw = "# Hz S RI R 50\n" + raw
    if fault == "z_param":
        raw = raw.replace(" S RI", " Z RI")
    if fault == "2.0":
        raw = "[Version] 2.0\n" + raw
    if fault == "mixed":
        raw = "! mixed-mode data\n" + raw
    if fault == "impedance":
        raw += "! Port Impedance 50 0\n"
    if fault == "missing_entry":
        raw = raw.replace("1 0 1 0", "1 0", 1)
    if fault == "short":
        raw = "\n".join(raw.splitlines()[:-1])
    if fault == "time":
        raw = raw.replace("\n2 1 0", "\n1 1 0")
    if fault in ("nan", "inf", "value"):
        raw = raw.replace(
            "1 0 1 0", {"nan": "NaN", "inf": "1e999", "value": "10_0"}[fault] + " 0 1 0", 1
        )
    if fault == "negative":
        raw = raw.replace(" RI ", " MA ").replace("1 0 1 0", "-1 0 1 0", 1)
    record = save(tmp_path, "bad.s4p", raw.encode(), 0)
    if fault == "duplicate_port":
        record["port_order"] = ["near1"] * 4
    with pytest.raises(ValueError):
        read_s4p(tmp_path, Capture.model_validate(record), "numerical")


def test_cli_keeps_existing_output_and_invalid_observation_is_distinct(tmp_path):
    spec = write_pair(tmp_path)
    p = tmp_path / "example.capture"
    out = tmp_path / "output.json"
    p.write_text(json.dumps(spec), encoding="utf-8")
    args = [str(i) for i in (*FILES, p, "--metric", "fext", "-o", out)]
    assert main(args) == 0
    old = out.read_bytes()
    verify(json.loads(old))
    assert main(args) == 2 and out.read_bytes() == old
    spec["candidate"]["absolute_error"] = None
    p.write_text(json.dumps(spec), encoding="utf-8")
    assert main([*args[:-1], str(tmp_path / "new.json")]) == 3
    p.write_text('{"metric":"next","metric":"bad"}', encoding="utf-8")
    assert main(args[:-2]) == 2
    for kind, schema in (("request", Observation.model_json_schema()), ("result", RESULT.json_schema())):
        target = tmp_path / kind
        assert main(["--schema", kind, "-o", str(target)]) == 0
        Draft202012Validator.check_schema(schema)
        assert json.loads(target.read_bytes()) == schema
