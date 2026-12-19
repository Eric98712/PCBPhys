"""Field invariants, board extraction, abstention and loaded-line reuse."""

import json
from pathlib import Path

import numpy as np
import pytest
from jsonschema import Draft202012Validator
from pydantic import ValidationError
from scipy.constants import c

from pcbphys.caprange import evaluate
from pcbphys.contract import digest
from pcbphys.si import solve
from pcbphys.si.analysis import geometry, prepare
from pcbphys.si.export import accepted_arrays
from pcbphys.si.schema import SiTask, Stackup, schema_for
from pcbphys.si.section import extract
from pcbphys.si.variants import batch, compare
from pcbphys.stream import Evaluator
from pcbphys.stream.result import RESULT

EX = Path(__file__).resolve().parents[1] / "examples/multilayer"


def task(name="buried-6"):
    return json.loads((EX / (name + ".json")).read_bytes())


def solve_changed(tmp_path, before, after, base="buried-6", *, all_matches=False):
    job = task(base)
    original = (EX / job["kicad"]["path"]).read_text(encoding="utf8")
    assert before in original
    job["kicad"]["path"] = "mutant.kicad_pcb"
    (tmp_path / "mutant.kicad_pcb").write_text(
        original.replace(before, after, -1 if all_matches else 1), encoding="utf8"
    )
    return solve(job, base_dir=tmp_path)


def section(lower, upper, side, *, gap=0.76, thickness=0.035):
    return extract(
        kind="stripline" if upper else "microstrip",
        width_mm=0.24,
        gap_mm=gap,
        lower_plies=lower,
        upper_plies=upper,
        side_er=side,
        height_mm=sum(h for h, _ in lower),
        er=lower[0][1],
        thickness_mm=thickness,
    )


@pytest.mark.parametrize("gap", [None, 0.055, 0.76])
@pytest.mark.parametrize("t", [0.0, 0.035])
def test_vertical_reflection_invariance_and_positive_energy(gap, t):
    a = ((0.1, 3.6), (0.08, 4.1))
    b = ((0.30, 4.4),)
    x = section(a, b, 3.7, gap=gap, thickness=t)
    y = section(b, a, 3.7, gap=gap, thickness=t)
    for key in ("c0_f_m", "c_f_m", "csub_f_m"):
        left, right = getattr(x, key), getattr(y, key)
        np.testing.assert_allclose(left, right, rtol=2e-8, atol=1e-18)
        assert np.linalg.eigvalsh(left).min() > 0
    assert np.linalg.eigvalsh(x.c_f_m - x.c0_f_m).min() > 0
    np.testing.assert_array_equal(x.csub_f_m, x.c_f_m)


@pytest.mark.parametrize("surface", [False, True])
@pytest.mark.parametrize("gap", [None, 0.76])
def test_split_same_material_and_homogeneous_limit(surface, gap):
    a = ((0.2, 4.2),)
    split = ((0.08, 4.2), (0.06, 4.2), (0.06, 4.2))
    top = () if surface else a
    side = None if surface else 4.2
    one = section(a, top, side, gap=gap)
    several = section(split, top, side, gap=gap)
    for key in ("c0_f_m", "c_f_m", "csub_f_m"):
        np.testing.assert_allclose(getattr(one, key), getattr(several, key), rtol=2e-8, atol=1e-18)
    if not surface:
        np.testing.assert_allclose(several.c_f_m, 4.2 * several.c0_f_m, rtol=2e-8, atol=1e-18)


def test_vertical_order_and_wall_matter_but_do_not_change_vacuum():
    lo = ((0.15, 3.2), (0.15, 4.6))
    hi = ((0.18, 3.7),)
    a = section(lo, hi, 3.7)
    b = section(lo[::-1], hi, 3.7)
    d = section(lo, hi, 5.0)
    np.testing.assert_array_equal(a.c0_f_m, b.c0_f_m)
    np.testing.assert_array_equal(a.c0_f_m, d.c0_f_m)
    assert np.min(np.linalg.eigvalsh(d.c_f_m - a.c_f_m)) > 0
    assert abs(a.c_f_m[0, 0] / b.c_f_m[0, 0] - 1) > 0.01
    assert a.diagnostics["method"] == "graded_p2_laminated_dtn"


@pytest.mark.parametrize(
    ("name", "signal", "refs", "z", "flight"),
    [
        ("buried-4", "In1.Cu", ["F.Cu", "In2.Cu"], [39.83017, 39.70412], 50e9 * 4.2**0.5 / c),
        ("buried-6", "In2.Cu", ["In1.Cu", "In3.Cu"], [43.77391, 43.45437], 332.44894),
        ("surface-4", "F.Cu", ["In1.Cu"], [49.53707, 45.48620], 300.6602),
        ("surface-6", "B.Cu", ["In4.Cu"], [43.0904, 40.3931], 299.026),
    ],
)
def test_board_modes(name, signal, refs, z, flight):
    job = task(name)
    report = solve(job, base_dir=EX)
    Draft202012Validator(schema_for("result")).validate(report)
    assert report["status"] == "ok"
    assert report["specification"]["stackup"] == "from_board"
    f, network = accepted_arrays(report)
    assert network.shape == (len(f), 4, 4)
    assert report["provenance"]["input_sha256"] == digest(SiTask.model_validate(job).model_dump())
    info = report["geometry"]
    assert info["signal_layer"] == signal and info["reference_layers"] == refs
    assert info["reference_vias_mm"]
    assert len(report["sections"]) == 1
    section = report["sections"][0]
    assert section["length_mm"] == pytest.approx(50.0)
    np.testing.assert_allclose(section["z_quasistatic_ohm"], z, rtol=5e-6)
    assert max(section["flight_ps"]) == pytest.approx(flight, rel=4e-6)
    assert section["differential_ohm"] == pytest.approx(z[1] * 2, rel=5e-6)
    assert report["quality"]["max_singular_value"] <= 1 + 1e-9


def test_buried_auto_equals_exact_explicit_model():
    job = SiTask.model_validate(task())
    geo = geometry(job, EX)
    model = prepare(job, geo)
    assert model.job.stackup.upper == ((0.18, 3.7),)
    assert model.job.stackup.lower == ((0.3, 4.4),)
    assert model.job.stackup.wall_er == 3.7
    assert job.stackup == "from_board"
    explicit = SiTask.model_validate(model.job.model_dump())
    assert not explicit.kicad
    assert solve(explicit)["metrics"] == solve(job, base_dir=EX)["metrics"]
    assert model.job.stackup.max_height == 0.3
    assert model.job.stackup.min_height == 0.18


@pytest.mark.parametrize(
    ("case", "reason", "layer"),
    [
        ("buried-6-gap", "reference_gap", "In1.Cu"),
        ("surface-4-gap", "reference_gap", "In1.Cu"),
        ("buried-6-mixed", "reference_net_mismatch", "In3.Cu"),
    ],
)
def test_reference_gates_and_trace_coordinates(case, reason, layer):
    report = solve(task(case), base_dir=EX)
    assert report["status"] == "abstain" and report["metrics"] is None
    assert report["quality"]["reasons"] == [reason]
    assert report["geometry"]["affected_reference"] == layer
    if reason == "reference_gap":
        x, y = report["quality"]["coordinates_mm"]
        assert 124 < x < 126 and y in (76.0, 77.0)
    assert "sweep" not in report
    Draft202012Validator(schema_for("result")).validate(report)


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ({"signal_layer": None}, "multiple_signal_layers"),
        ({"port_inset_mm": 0}, "multiple_signal_layers"),
        ({"port_inset_mm": 0.5}, "via_near_trace"),
        ({"port_inset_mm": 28}, "port_inset"),
        ({"signal_layer": "In1.Cu"}, "missing_signal_layer"),
        ({"side_er": None}, "unknown_side_dielectric"),
        ({"clearance_mm": 1.4}, "insufficient_reference_clearance"),
    ],
)
def test_incomplete_window_no_score(change, reason):
    job = task()
    job["kicad"].update(change)
    r = solve(job, base_dir=EX)
    assert r["status"] == "abstain"
    assert reason in r["quality"]["reasons"]
    item = Evaluator(EX).evaluate({"id": "x", "task": job})
    assert item["status"] == "abstain" and item["metrics"] is None
    assert reason in item["quality"]["reasons"]
    RESULT.validate_python(item)


def test_no_reference_connection_or_unknown_permittivity(tmp_path):
    bad = solve_changed(tmp_path, "(epsilon_r 3.7)", "")
    assert bad["quality"]["reasons"] == ["missing_permittivity"]
    inner = solve_changed(tmp_path, "(thickness 1.6)", "(thickness 1.65)")
    assert inner["quality"]["reasons"] == ["stackup_thickness"]
    text = (EX / "boards/buried-6.kicad_pcb").read_text(encoding="utf8")
    removed = "\n".join(
        line for line in text.splitlines() if not ("(via " in line and "(net 3)" in line)
    )
    r = solve_changed(tmp_path, text, removed)
    assert r["quality"]["reasons"] == ["unlinked_references"]


def test_gap_between_traces_is_margin_not_crossing(tmp_path):
    hole = "(polygon (pts (xy 124 76.4) (xy 124 76.6) (xy 126 76.6) (xy 126 76.4)))"
    # Saved copper and design disagree. A newer keepout cannot be ignored.
    r = solve_changed(tmp_path, "(filled_polygon", hole + " (filled_polygon")
    assert r["quality"]["reasons"] == ["reference_margin"]


def test_plies_follow_the_trace_outward_on_upper_side(tmp_path):
    r = solve_changed(
        tmp_path,
        '(thickness 0.18) (material "FR4") (epsilon_r 3.7)',
        "(thickness 0.13) (epsilon_r 4.1) addsublayer (thickness 0.05) (epsilon_r 3.7)",
    )
    assert r["status"] == "ok"
    assert Stackup.model_validate(r["geometry"]["resolved_stackup"]).upper == ((0.05, 3.7), (0.13, 4.1))


def test_passive_loss_and_explicit_scenario_limits():
    job = task()
    job["loss"] = json.loads((EX.parent / "si/lossy.json").read_bytes())["loss"]
    job["loss"]["faces"] = 2
    report = solve(job, base_dir=EX)
    assert report["status"] == "ok" and report["quality"]["max_singular_value"] <= 1 + 1e-9
    assert any("fractional loss" in v for v in report["geometry"]["warnings"])
    cfg = {"format": "pcbphys.si.compare/1", "metric": "max_next_abs", "margin": 1e-7}
    with pytest.raises(ValueError, match="separate physical stack"):
        compare(job, job, {**cfg, "scenarios": [{"id": "s", "er": 4.2}]}, base_dirs=(EX, EX))
    with pytest.raises(ValueError, match="matching resolved"):
        compare(task(), task("buried-4"), cfg, base_dirs=(EX, EX))
    with pytest.raises(ValueError, match="matching resolved"):
        changed = task()
        changed["kicad"]["side_er"] = 4.4
        compare(task(), changed, cfg, base_dirs=(EX, EX))


def test_wider_gap_scored_in_batch_and_comparison():
    cfg = {"format": "pcbphys.si.compare/1", "metric": "loaded_far_peak_v", "margin": 1e-5}
    r = compare(task(), task("buried-6-wide"), cfg, base_dirs=(EX, EX))
    assert r["decision"] == "right_lower"
    r = compare(task(), task("buried-6-gap"), cfg, base_dirs=(EX, EX))
    assert r["decision"] == "abstain"
    r = batch(
        task(),
        {"format": "pcbphys.si.batch/1", "variants": [{"id": "x"}, {"id": "y", "reference_ohm": 45}]},
        base_dir=EX,
    )
    assert r["status"] == "ok"


def test_capacitance_range_and_sampling_share_model():
    peaks = []
    for name in ("buried-6", "buried-6-wide"):
        request = json.loads((EX / (name + ".range")).read_bytes())
        assert request["task"] == task(name)
        r = evaluate(request, base_dir=EX)
        assert r["status"] == "ok"
        w = request["window"]
        stream = Evaluator(EX)
        row = stream.evaluate({"id": "a", "task": task(name), "sampling_windows": [w]})
        RESULT.validate_python(row)
        sample = row["sampling"]["readings"][0]["worst_abs_v"]
        assert 0 < sample <= r["metrics"]["peak_upper_v"]
        peaks.append(sample)
        second = stream.evaluate(
            {"id": "b", "task": task(name), "sampling_windows": [{**w, "start_ps": 400}]}
        )
        assert second["status"] == "ok" and stream.waveform_hits == 1
    assert peaks[0] > 9 * peaks[1]


@pytest.mark.parametrize(
    "spec",
    [
        {"kind": "stripline", "upper_plies": [{"height_mm": 0.15, "er": 3.9}]},
        {"kind": "microstrip", "upper_plies": [{"height_mm": 0.2, "er": 4.2}]},
        {"kind": "microstrip", "side_er": 3.9},
        {"kind": "stripline", "lower_plies": [{"height_mm": 0.18, "er": 4.2}]},
        {"kind": "stripline", "upper_plies": [{"height_mm": 8.0, "er": 4.2}]},
    ],
)
def test_unsupported_stack_is_not_silently_homogenised(spec):
    with pytest.raises(ValidationError):
        Stackup.model_validate({"height_mm": 0.2, "er": 4.2, "thickness_mm": 0.035, **spec})
