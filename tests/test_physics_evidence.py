"""Archived 0.7 numerical regressions must also fail when relabelled and rehashed."""

from pathlib import Path

import pytest
from tools import physics_audit, physics_replay, release

from pcbphys.contract import decode, digest

ROOT = Path(__file__).resolve().parents[1]


def test_physics_inventory_and_scopes():
    result = physics_audit.audit_physics()["physics"]
    assert len(set(result["features"])) == 13 and result["batch"] == 8
    assert result["hardware_scope"] == "published_kit_and_windings_only"
    assert {"examples/" + s for s in physics_replay.SAMPLES} <= release.PHYSICS_FILES
    assert {"artifacts/physics/" + s for s in physics_replay.FILES} <= release.PHYSICS_FILES
    for name in release.PHYSICS_FILES:
        path = ROOT / name
        assert path.is_file() and not path.is_symlink(), name
        assert path.suffix not in {".dll", ".zip", ".so", ".exe"}


@pytest.mark.parametrize(
    "change,reason",
    [
        (lambda d: d["fingerprints"].update(native="a" * 64), "sources or inputs"),
        (lambda d: d.update(backend="different"), "shared core"),
        (lambda d: d["outputs"].update({"mixed.s2p": "b" * 64}), "detached outputs"),
        (lambda d: d["planes"].update(uniform_frequency_log_slope_l=0.5), "analytic peak slope"),
        (lambda d: d["magnetic"]["integrals"].update(max_relative_error=0.3), "magnetic integral"),
        (
            lambda d: d["magnetic"]["cpp17"]["magnetic"]["partial_nh"][0].__setitem__(1, -36),
            "magnetic matrix",
        ),
        (lambda d: d["thermal"]["cpp17"].update(strip_error_k=10.0), "fixed point"),
        (lambda d: d["thermal"]["cpp17"]["kicad_regression"][2].update(peak_c=0.0), "thermal parity"),
        (lambda d: d["board"]["reference"].update(hardware_validation="measured"), "board scope"),
        (lambda d: d["selected_frequencies"]["cpp17"].update(median_ms=1e-12), "timings"),
        (lambda d: d["transients"]["transient"][-1].update(max_peak_error_mv=10.0), "ngspice transient"),
        (lambda d: d["devices"].update(holdout_max_relative_error=0.1), "one-port fit"),
        (lambda d: d["hardware"]["vna"].update(fit_line_mm=[0.0, 10.0, 15.0, 50.0]), "VNA split"),
        (lambda d: d["hardware"]["windings"].update(automatic_application=True), "winding holdout"),
    ],
)
def test_reject_rehashed_bad_physics(change, reason):
    data = decode((physics_replay.DEST / "reference.json").read_bytes())
    change(data)
    for item in [data[k] for k in ("devices", "transients", "hardware")] + [data]:
        item.pop("result_sha256")
        item["result_sha256"] = digest(item)
    with pytest.raises(ValueError, match=reason):
        physics_audit.verify(data)
