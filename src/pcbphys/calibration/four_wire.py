"""Join frozen pcbphys.blind predictions and signed current-reversal CSV data."""

from __future__ import annotations

import math
from pathlib import Path

from ..blind import compare
from ..contract import decode
from . import freeze
from .schema import CalibrationTask, Protocol


def assemble(trials, *, name, protocol, method, max_temp_change_c):
    """Read one (prediction.json, measurements.csv, numeric features) tuple per specimen.

    Roles are read from the frozen predictions. A design variant is the split
    unit. Recontacts and repeated readings remain together in one record.
    """
    spec = Protocol.model_validate(protocol)
    if spec.quantity != "transfer_uohm" or spec.evidence == "published":
        raise ValueError("Use the local or synthetic signed four-wire protocol in microohms")
    if not math.isfinite(max_temp_change_c) or max_temp_change_c < 0:
        raise ValueError("Supply the maximum permitted copper temperature change")
    specimens, measurements, identities = [], [], set()
    for prediction, sheet, features in trials:
        data = compare(prediction, sheet)
        fixed = data["fixed"]
        if fixed["board_family"] != spec.board_family:
            raise ValueError("Unexpected board family")
        version = decode(Path(prediction).read_bytes())["version"]
        if version != spec.model_revision:
            raise ValueError("Unexpected solver revision")
        identities.add(
            (
                fixed["protocol_sha256"],
                data["port_id"],
                data["observation_id"],
                *(fixed[k] for k in ("force_pos", "force_neg", "sense_pos", "sense_neg")),
                data.get("estimator"),
                data.get("method"),
            )
        )
        if len(identities) > 1:
            raise ValueError("Mixed electrical protocols, estimators or terminal mappings")
        if data.get("width_within_tolerance") is False:
            raise ValueError("Unresolved prediction enclosure")
        role = {"fit": "fit", "blind": "holdout", "holdout": "holdout"}.get(fixed["role"])
        if not role:
            raise ValueError("Freeze each role as fit, holdout or blind")
        key = f"{fixed['batch_id']}/{fixed['specimen_id']}"
        specimens.append(
            {
                "id": key,
                "group": fixed["variant"],
                "role": role,
                "features": features,
                "predicted": data["prediction_uOhm"],
                "geometry_sha256": fixed["geometry_sha256"],
                "prediction_sha256": data["prediction_sha256"],
            }
        )
        for row in data["rows"]:
            if row["instrument_id"] != spec.instrument or row["calibration_id"] != spec.calibration:
                raise ValueError("Unexpected instrument or calibration")
            if abs(row["copper_temp_change_C"]) > max_temp_change_c:
                raise ValueError("Copper drift exceeds the measurement protocol")
        uncertainties = [row["measurement_uncertainty_uOhm"] for row in data["rows"]]
        measurements.append(
            {
                "specimen": key,
                "raw_sha256": data["measurements_sha256"],
                "readings": [r["measured_uOhm"] for r in data["rows"]],
                "uncertainty": None if None in uncertainties else max(uncertainties),
            }
        )
    frozen = freeze(
        {
            "format": "pcbphys.calibration.plan/1",
            "name": name,
            "protocol": spec.model_dump(),
            "method": method,
            "specimens": specimens,
        }
    )
    return CalibrationTask.model_validate(
        {"format": "pcbphys.calibration/1", "name": name, **frozen, "measurements": measurements}
    ).model_dump()
