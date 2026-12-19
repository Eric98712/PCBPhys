"""Physics and mesh checks for the independent finite-volume benchmark."""

import pytest
from benchmarks.reference_fvm import get_fixture, solve_reference

SHEET_OHM = 1.724e-8 / 35e-6


@pytest.mark.parametrize("step", [0.5, 0.125, 0.0625])
def test_strip_has_exact_linear_solution(step):
    result = solve_reference("strip", step)
    drive = SHEET_OHM * 20 / 6
    assert result["cells"] == 120 / step**2
    assert result["drive_ohm"] == pytest.approx(drive, rel=1e-10)
    assert result["transfer_ohm"] == pytest.approx(SHEET_OHM * 14 / 6, rel=1e-10)
    assert result["probe_volts"] == pytest.approx([0.85, 0.15], rel=1e-10)
    assert result["source_current_a"] == pytest.approx(1 / drive, rel=1e-10)
    assert result["power_w"] == pytest.approx(1 / drive, rel=1e-10)


@pytest.mark.parametrize(
    "name,area,span,width",
    [("constriction", 100, 4, 1), ("side_notch", 108, 3, 2), ("slot", 102, 6, 3)],
)
def test_nonuniform_sheets_conserve_charge_and_converge(name, area, span, width):
    # Perfect transverse equilibration gives a lower bound. Removing all
    # copper except the straight through-channel(s) gives an upper bound.
    lower = SHEET_OHM * ((20 - span) / 6 + span / width)
    upper = SHEET_OHM * 20 / width
    series = [solve_reference(name, step) for step in (0.25, 0.125, 0.0625)]
    for result in series:
        assert result["area_mm2"] == area
        assert lower < result["drive_ohm"] < upper
        assert 0 < result["transfer_ohm"] < result["drive_ohm"]
        assert result["energy_error_rel"] < 1e-9
        assert result["current_error_rel"] < 1e-9
        assert result["max_cell_imbalance_rel"] < 1e-10

    for key in ("drive_ohm", "transfer_ohm"):
        coarse, medium, fine = (row[key] for row in series)
        assert 0 < abs(medium - fine) < abs(coarse - medium)


def test_notch_probe_detects_current_crowding_on_lower_side():
    result = solve_reference("side_notch", 0.25)
    # In the straight input region the cross-sectional average is linear.
    # The lower probe sees a larger drop because current bends downwards.
    mean_at_3mm = 1 - result["source_current_a"] * SHEET_OHM * 3 / 6
    assert result["probe_volts"][0] < mean_at_3mm


@pytest.mark.parametrize("step", [0.0, -0.25, float("inf"), float("nan"), 0.2])
def test_step_must_be_positive_and_align_every_edge(step):
    with pytest.raises(ValueError, match="step_mm"):
        solve_reference("constriction", step)


def test_fixtures_cannot_be_redefined_by_mutating_a_copy():
    fixture = get_fixture("strip")
    fixture["rects_mm"][0][0] = 2
    fixture["probes_mm"][0][0] = 10
    assert get_fixture("strip")["rects_mm"] == [[0, 0, 20, 6]]
    assert get_fixture("strip")["probes_mm"] == [[3, 2], [17, 4]]
    with pytest.raises(ValueError, match="Unknown fixture"):
        get_fixture("missing")
