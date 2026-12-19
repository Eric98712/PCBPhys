"""Analytic and invariant tests for the plane-pair network and its acceptance rules."""

from __future__ import annotations

from pathlib import Path

import jsonschema
import numpy as np
import pytest
from scipy.constants import epsilon_0, mu_0

from pcbphys.contract import decode, digest
from pcbphys.pdn import PdnTask, impedance, load_task, render_html, schema_for, solve, solve_file, verify
from pcbphys.pdn.__main__ import main
from pcbphys.pdn.analysis import _bands
from pcbphys.pdn.cavity import Unsupported, _expand, prepare, sheet, terminations
from pcbphys.pdn.network import _terminate
from pcbphys.pdn.sweep import target

EX = Path(__file__).resolve().parents[1] / "examples/pdn"


def data(name="shared"):
    return decode((EX / (name + ".pdn")).read_bytes())


@pytest.mark.parametrize("name", ["budget", "shared", "cavity"])
def test_public_examples(name):
    task = data(name)
    schema = schema_for("task")
    jsonschema.Draft202012Validator.check_schema(schema)
    jsonschema.validate(task, schema)
    report = solve_file(EX / (name + ".pdn"))
    verify(report)
    result = schema_for("result")
    jsonschema.Draft202012Validator.check_schema(result)
    jsonschema.validate(report, result)
    summary = solve(task, include_curves=False)
    jsonschema.validate(summary, result)
    assert summary["verdict"] == report["verdict"] == ("pass" if name == "budget" else "fail")
    assert "frequency_hz" not in summary
    assert all("curve" not in p for p in summary["probes"])
    assert report["status"] == "ok"
    assert report["scope"] == "sampled_passive_plane_pair"
    assert report["hardware_validation"] == "not_established"
    assert report["quality"]["continuous_band_proof"] is False
    assert report["quality"]["max_scaled_residual"] < 1e-11
    f = np.array(report["frequency_hz"])
    assert f[0] == task["sweep"]["start_hz"] and f[-1] == task["sweep"]["stop_hz"]
    assert np.all(np.diff(f) > 0)
    assert len(f) == report["quality"]["points"]
    assert len(f) > report["quality"]["base_points"]
    for p in report["probes"]:
        z = p["curve"]
        mag = np.hypot(z["real_mohm"], z["imag_mohm"])
        np.testing.assert_allclose(z["abs_mohm"], mag)
        assert p["peak_mohm"] == pytest.approx(mag.max())
        assert p["worst_ratio"] == pytest.approx(np.max(mag / z["target_mohm"]))
    assert summary["markers"] == report["markers"]
    assert bool(report["markers"]) == (name != "budget")


def test_self_and_transfer_markers_are_witnesses_only():
    report = solve(data())
    load, sense = report["probes"]
    assert (load["kind"], sense["kind"]) == ("self", "transfer")
    assert load["at_worst_target_mohm"] == 50
    assert sense["at_worst_target_mohm"] == 25
    assert sense["worst_hz"] == pytest.approx(13.084e6, rel=2e-4)
    assert sense["worst_ratio"] == pytest.approx(11.244, rel=1e-4)
    assert len(load["sampled_excess_bands"]) == 2
    first, second = load["sampled_excess_bands"]
    assert first["previous_in_limit_hz"] < first["first_sample_hz"] < first["peak_ratio_hz"]
    assert first["next_in_limit_hz"] > first["last_sample_hz"]
    assert second["next_in_limit_hz"] is None
    first, second = report["markers"]
    assert first["at_mm"] == first["drive_mm"] == second["drive_mm"]
    assert second["at_mm"] == [52, 46]
    for m in report["markers"]:
        assert m["role"] == "observation" and m["root_cause"] is None
        assert m["target_mohm"] + m["spatial_bound_mohm"] + m["numeric_guard_mohm"] < m["magnitude_mohm"]


@pytest.mark.parametrize("load", [True, False])
def test_uniform_full_plane_port_is_exact_capacitor_with_parallel_loads(load):
    d = data()
    d["ports"] = [{"id": "A", "at_mm": [42, 32], "size_mm": [64, 44]}]
    d["probes"] = [{"id": "z", "drive": "A", "observe": "A", "target_mohm": 100}]
    d["sweep"]["start_hz"] = 1
    d["shunts"] = [dict(x, port="A") for x in d["shunts"]] if load else []
    f = np.geomspace(1, 3e7, 128)
    w = 2 * np.pi * f
    y = w * (1j + 0.016) * epsilon_0 * 4.1 * 0.064 * 0.044 / 0.00015
    if load:
        y += 1 / (0.008 + 1j * w * 1.8e-9)
        y += 1 / (0.016 + 1j * w * 1.1e-9 + 1 / (1j * w * 1e-5))
        y += 1 / (0.010 + 1j * w * 0.48e-9 + 1 / (1j * w * 1e-7))
    result = impedance(d, f)
    assert result.accepted
    np.testing.assert_allclose(result.z_ohm[:, 0, 0], 1 / y, rtol=5e-13, atol=1e-12)


def test_sheet_low_frequency_skin_effect_and_lowest_mode():
    job = load_task(EX / "shared.pdn")
    f = np.array([1.0, 1e9])
    z, _ = sheet(job.plane, f)
    rho = job.plane.rho_ohm_m
    assert z[0].real == pytest.approx(2 * rho / 35e-6, rel=1e-9)
    assert z[0].imag / (2 * np.pi) == pytest.approx(mu_0 * (0.00015 + 2 * 35e-6 / 3), rel=1e-9)
    assert z[1].real == pytest.approx(2 * np.sqrt(np.pi * f[1] * mu_0 * rho), rel=1e-10)


def test_resonance_refinement_and_limits():
    d = data("cavity")
    d["sweep"]["points_per_decade"] = 16
    r = solve(d)
    assert r["probes"][0]["peak_hz"] == pytest.approx(744.9e6, rel=3e-4)
    assert r["probes"][0]["peak_mohm"] == pytest.approx(17768.7, rel=3e-4)
    assert r["quality"]["largest_ratio_increase_over_base"] > 0.2
    assert 6e8 in r["frequency_hz"]  # include all interior target knots
    # A steeply rising budget can move the worst *ratio* far away from the
    # largest impedance. A shallow one can put both on the same sampled bin.
    d["probes"][0]["target_mohm"][0]["mohm"] = 0.1
    p = solve(d)["probes"][0]
    assert p["worst_hz"] == 1e8 and p["peak_hz"] > 7e8


@pytest.mark.parametrize("ppd", [16, 17, 21, 64])
@pytest.mark.parametrize("use_eigen_seeds", [False, True])
def test_extreme_lc_pole_between_sparse_bins(ppd, use_eigen_seeds, monkeypatch):
    """A previously missed 6.096536 MHz pole gave a false pass at 17 points/decade."""
    from pcbphys.pdn import sweep as grid

    if not use_eigen_seeds:
        monkeypatch.setattr(grid, "_uniform_resonances", lambda *args: [])
    d = data()
    d["plane"]["tan_delta"] = 0
    d["ports"] = [{"id": "A", "at_mm": [42, 32], "size_mm": [64, 44]}]
    d["shunts"] = [
        {
            "id": "v",
            "port": "A",
            "kind": "source",
            "r_mohm": 0.0001,
            "l_nh": 1000,
            "source": "Synthetic limit",
        }
    ]
    d["probes"] = [{"id": "z", "drive": "A", "observe": "A", "target_mohm": 1e9}]
    d["sweep"] = {"start_hz": 1e6, "stop_hz": 3e7, "points_per_decade": ppd}
    cap = epsilon_0 * 4.1 * 0.064 * 0.044 / 0.00015
    frequency = 1 / (2 * np.pi * np.sqrt(1e-6 * cap))
    peak_mohm = 1e3 * 1e-6 / (1e-7 * cap)
    r = solve(d)
    p = r["probes"][0]
    assert r["verdict"] == "fail" and p["peak_stable"]
    assert p["peak_hz"] == pytest.approx(frequency, rel=2e-10)
    assert p["peak_mohm"] == pytest.approx(peak_mohm, rel=2e-5)
    assert r["quality"]["peak_adjacent_drop_relative"] < r["quality"]["peak_rtol"]
    assert np.all(np.diff(r["frequency_hz"]) > 0)


def test_log_log_targets_and_isolated_excess():
    p = PdnTask.model_validate(data("budget")).probes[1]
    g = target(p, np.array([1e4, 1e5, 1e6]))
    np.testing.assert_allclose(g, [15, np.sqrt(15 * 18), 18])
    f = np.arange(1.0, 6.0)
    ratio = np.array([2, 1, 1.2, 1.1, 1])
    spans = _bands(f, ratio, ratio > 1.15)
    assert len(spans) == 2
    assert spans[0]["previous_in_limit_hz"] is None
    assert spans[0]["last_sample_hz"] == spans[0]["first_sample_hz"] == 1
    assert spans[1]["over_samples"] == 2 and spans[1]["confirmed_samples"] == 1


@pytest.mark.parametrize("name", ["shared", "cavity"])
def test_loaded_spatial_bound_covers_tighter_reference(name):
    task = data(name)
    f = np.geomspace(task["sweep"]["start_hz"], task["sweep"]["stop_hz"], 128)
    loose = impedance(dict(task, settings={"modes": 72}), f)
    fine = impedance(dict(task, settings={"modes": 640}), f)
    diff = np.abs(loose.z_ohm - fine.z_ohm)
    assert np.all(diff <= loose.truncation_ohm + fine.truncation_ohm + 1e-11)
    assert np.median(fine.truncation_ohm) < np.median(loose.truncation_ohm) / 50
    assert np.all(np.real(np.diagonal(loose.z_ohm, axis1=1, axis2=2)) >= 0)


@pytest.mark.parametrize("name", ["shared", "cavity"])
def test_spatial_matrix_symmetries(name):
    d = data(name)
    f = np.geomspace(d["sweep"]["start_hz"], d["sweep"]["stop_hz"], 9)
    base = impedance(d, f)
    d["plane"]["origin_mm"].reverse()
    d["plane"]["size_mm"].reverse()
    for p in d["ports"]:
        p["at_mm"].reverse()
        p["size_mm"].reverse()
    d["ports"].reverse()
    swapped = impedance(d, f)
    assert base.accepted and swapped.accepted
    np.testing.assert_allclose(swapped.z_ohm[:, ::-1, ::-1], base.z_ohm, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(base.z_ohm, base.z_ohm.transpose((0, 2, 1)), rtol=1e-10, atol=1e-12)


def test_augmented_network_matches_independent_schur_elimination():
    d = data()
    job = PdnTask.model_validate(d)
    f = np.array([1e6, 8e6, 13e6, 2e7])
    bare = impedance(dict(d, shunts=[]), f).z_ohm
    admittance = terminations(job, f)
    z = impedance(job, f).z_ohm
    loaded = np.linalg.solve(np.eye(5) + bare * admittance[:, None, :], bare)
    np.testing.assert_allclose(z, loaded, rtol=1e-8, atol=2e-11)


def test_unresolved_at_numeric_threshold_no_spurious_marker():
    d = data("budget")
    probe = d["probes"][0]
    d["probes"] = [{"id": "same", "drive": probe["drive"], "observe": probe["drive"], "target_mohm": 20}]
    d["probes"][0]["target_mohm"] = solve(d)["probes"][0]["peak_mohm"]
    r = solve(d)
    assert r["status"] == "abstain" and r["verdict"] == "inconclusive"
    assert r["reason"] == "unresolved_threshold_or_peak"
    assert r["probes"][0]["ambiguous_samples"] >= 1
    assert r["markers"] == []


def test_geometry_memoization_excludes_terminations_and_budgets():
    _expand.cache_clear()
    d = data()
    a = prepare(PdnTask.model_validate(d))
    d["shunts"][0]["r_mohm"] *= 1.3
    d["probes"][0]["step_a"] = 0.5
    b = prepare(PdnTask.model_validate(d))
    assert a is b
    d["ports"][0]["at_mm"][0] += 1
    assert a is not prepare(PdnTask.model_validate(d))


@pytest.mark.parametrize("field", ["residual", "reciprocity", "passivity", "nonfinite", "singular"])
def test_bad_backend_abstains_instead_of_inventing_markers(field):
    def backend(s, y, common):
        if field == "singular":
            raise np.linalg.LinAlgError()
        z, res = _terminate(s, y, common)
        if field == "residual":
            res = 0.01
        elif field == "passivity":
            z[0, 0, 0] = -1
        elif field == "reciprocity":
            z[0, 0, 1] += 0.1
        else:
            z[0, 0, 0] = float("nan")
        return z, res

    r = solve(data(), solver=backend)
    assert r["status"] == "abstain" and not r["markers"]
    assert r["reason"] in {"passivity_or_residual", "network_failure"}


@pytest.mark.parametrize(
    ("group", "field", "value"),
    [
        ("plane", "power_net", "GND"),
        ("plane", "layers", ["L1", "L1"]),
        ("plane", "er", float("nan")),
        ("plane", "rho_ohm_m", 0),
        ("plane", "size_mm", [0, 20]),
        ("plane", "shape", "slot"),
        ("plane", "source", ""),
        ("sweep", "start_hz", 0),
        ("sweep", "stop_hz", 9),
        ("sweep", "points_per_decade", True),
        ("ports", "at_mm", [9, 30]),
        ("ports", "at_mm", [58, 25]),
        ("ports", "id", "SENSE"),
        ("shunts", "port", "lol"),
        ("shunts", "r_mohm", -5),
        ("shunts", "kind", "decap"),
        ("shunts", "c_nf", 10),
        ("shunts", "l_nh", -1),
        ("shunts", "source", None),
        ("probes", "drive", "L"),
        ("probes", "step_a", None),
        ("probes", "target_mohm", 1.0),
        ("probes", "observe", "MISSING"),
        ("probes", "budget_mv", -1),
    ],
)
def test_strict_physical_contract(group, field, value):
    d = data()
    obj = d[group]
    if isinstance(obj, list):
        obj = obj[0]
    obj[field] = value
    with pytest.raises(ValueError):
        solve(d)


@pytest.mark.parametrize(
    "curve",
    [
        [],
        [{"hz": 9e3, "mohm": 1}],
        [{"hz": 1e4, "mohm": 1}, {"hz": 2e6, "mohm": 3}],
        [{"hz": 3e4, "mohm": 1}, {"hz": 3e7, "mohm": 3}],
        [{"hz": 3e7, "mohm": 1}, {"hz": 1e4, "mohm": 3}],
    ],
)
def test_target_requires_coverage(curve):
    d = data()
    d["probes"][1]["target_mohm"] = curve
    with pytest.raises(ValueError):
        solve(d)


@pytest.mark.parametrize("grid", [[], [True], [1], [1e4, float("inf")], [[1e4]], ["10000"], [3e9]])
def test_public_matrix_grid_rejected(grid):
    with pytest.raises(ValueError):
        impedance(data(), grid)


def test_invalid_domain_is_not_a_physical_violation():
    d = data()
    d["plane"]["dielectric_mm"] = 2.0
    r = solve(d)
    assert r["status"] == "abstain" and r["reason"] == "thin_gap"
    assert not r["markers"] and "frequency_hz" not in r
    assert "评测已停止" in render_html(r)
    jsonschema.validate(r, schema_for("result"))
    with pytest.raises(Unsupported):
        impedance(d, [1e5])


def test_digests_and_safe_html():
    d = data()
    text = '</script><img src=x onerror=alert("x")>'
    d["name"] = text
    r = solve(d)
    html = render_html(r)
    assert text not in html and "application/json" in html
    assert decode(html.split('id="report">')[1].split("</script>")[0]) == r
    r["verdict"] = "pass"
    with pytest.raises(ValueError, match="digest"):
        render_html(r)
    r["frequency_hz"].pop()
    r["result_sha256"] = digest({k: v for k, v in r.items() if k != "result_sha256"})
    with pytest.raises(ValueError, match="lengths"):
        verify(r)


def test_cli_paths_and_link_guard(tmp_path):
    job = tmp_path / "board.pdn"
    job.write_bytes((EX / "shared.pdn").read_bytes())
    out, page = tmp_path / "a" / "r.json", tmp_path / "r.html"
    assert main(["solve", str(job), "--out", str(out), "--html", str(page)]) == 0
    raw = decode(out.read_bytes())
    verify(raw)
    assert raw["verdict"] == "fail" and page.is_file()
    linked = tmp_path / "linked.json"
    linked.hardlink_to(job)
    assert main(["solve", str(job), "-o", str(linked)]) == 2
    assert main(["solve", str(job), "-o", str(tmp_path / "project.epcb2")]) == 2
    assert main(["solve", str(job), "--html", str(page), "--summary"]) == 2
    assert job.read_bytes() == (EX / "shared.pdn").read_bytes()
    assert main(["schema", "result", "-o", str(out)]) == 0
    assert decode(out.read_bytes()) == schema_for("result")


def test_cli_rejects_bad_json(tmp_path):
    file = tmp_path / "bad.pdn"
    file.write_text('{"a":0,"a":2}', encoding="utf8")
    assert main(["solve", str(file)]) == 2
    file.write_text('{"a":NaN}', encoding="utf8")
    assert main(["solve", str(file)]) == 2
