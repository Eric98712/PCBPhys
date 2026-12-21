"""Small, reusable port matrices after a source-bound magnetic extraction."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..contract import digest
from .schema import BoardResult

SCOPE = "board_partial_inductance_frozen_dc"
MAX_NORM_LOSS = 0.25


@dataclass(frozen=True)
class MagneticBatch:
    partial_nh: np.ndarray
    resistance_ohm: np.ndarray
    change_nh: np.ndarray
    projection_loss: np.ndarray
    accepted: np.ndarray


def _loss(raw, projected):
    if np.any(projected > raw + 1e-8 * np.maximum(np.abs(raw), 1)):
        raise ArithmeticError("Sheet projection increased the current norm")
    return np.clip(1 - np.divide(projected, raw, out=np.ones_like(raw), where=raw > 0), 0, 1)


def _check_matrix(value, name):
    if value.ndim != 2 or value.shape[0] != value.shape[1] or not np.isfinite(value).all():
        raise ValueError(f"Invalid {name} matrix")
    scale = max(np.max(np.abs(value)), 1e-12)
    if np.abs(value - value.T).max() > scale * 1e-8:
        raise ValueError(f"Nonreciprocal {name} matrix")
    lowest = float(np.linalg.eigvalsh((value + value.T) / 2)[0])
    if lowest < -1e-8 * scale:
        raise ValueError(f"Indefinite {name} matrix")
    return lowest


@dataclass(frozen=True)
class MagneticModel:
    """Linear combinations of ports on one unchanged passive conductor model."""

    ports: tuple[str, ...]
    partial_nh: np.ndarray
    resistance_ohm: np.ndarray
    deltas_nh: dict[str, np.ndarray]
    sheet_norm: np.ndarray
    projected_norm: np.ndarray
    relative_tolerance: float
    absolute_tolerance_nh: float

    def __post_init__(self):
        n = len(self.ports)
        if not 1 <= n <= 12 or n != len(set(self.ports)):
            raise ValueError("Invalid magnetic port order")
        if set(self.deltas_nh) != {"dc_mesh", "cell", "barrel", "interpolation"}:
            raise ValueError("Missing magnetic refinement data")
        if not (0 <= self.relative_tolerance <= 0.05 and 0 <= self.absolute_tolerance_nh <= 0.05):
            raise ValueError("Invalid magnetic tolerance")
        for a in (
            self.partial_nh,
            self.resistance_ohm,
            self.sheet_norm,
            self.projected_norm,
            *self.deltas_nh.values(),
        ):
            if a.shape != (n, n) or not np.isfinite(a).all():
                raise ValueError("Invalid magnetic matrix dimensions or entries")
            a.flags.writeable = False
        _check_matrix(self.partial_nh, "partial inductance")
        _check_matrix(self.resistance_ohm, "DC resistance")
        _check_matrix(self.sheet_norm, "sheet current Gram")
        _check_matrix(self.projected_norm, "projected current Gram")

    @classmethod
    def from_report(cls, report: dict, *, analysis: str | None = None):
        """Read an accepted extraction, checking the board digest and source binding."""
        BoardResult.model_validate(report)
        if digest({k: v for k, v in report.items() if k != "result_sha256"}) != report["result_sha256"]:
            raise ValueError("Board report digest mismatch")
        choices = [k for k, row in report["analyses"].items() if row["kind"] == "magnetic"]
        if analysis is None and len(choices) == 1:
            analysis = choices[0]
        if analysis not in choices:
            raise ValueError("Select exactly one magnetic analysis")
        row = report["analyses"][analysis]
        data = row["result"] or {}
        q = data.get("quality", {})
        if (
            row["board_sha256"] != report["board"]["board_sha256"]
            or data.get("board_sha256") != row["board_sha256"]
            or row["status"] != "ok"
            or data.get("status") != "ok"
            or data.get("format") != "pcbphys.magnetic.result/1"
            or data.get("scope") != SCOPE
            or data.get("closure") != "external_paths_excluded"
            or data.get("hardware_validation") != "not_established"
            or data.get("dc_quality", {}).get("passed") is not True
            or data.get("port_order") != [p.get("id") for p in data.get("ports", [])]
            or data.get("provenance", {}).get("kicad_sha256", row["board_sha256"]) != row["board_sha256"]
            or q.get("passed") is not True
        ):
            raise ValueError("Expected an accepted magnetic analysis on this PCB snapshot")
        try:
            model = cls(
                tuple(data["port_order"]),
                np.array(data["partial_nh"], float),
                np.array(data["dc_resistance_ohm"], float),
                {k: np.array(v, float) for k, v in q["deltas_nh"].items()},
                np.array(q["grid"]["sheet_norm"], float),
                np.array(q["grid"]["projected_norm"], float),
                q["relative_tolerance"],
                q["absolute_tolerance_nh"],
            )
            parts = data["contributions"]
            total = np.array(parts["axial_nh"]) + sum(
                np.array(x["partial_nh"]) for x in parts["layer_pairs"]
            )
            if total.shape != model.partial_nh.shape or not np.allclose(
                total, model.partial_nh, atol=1e-10, rtol=1e-10
            ):
                raise ValueError("Magnetic contribution mismatch")
            names = data["mode_order"]
            drives = data["modes_a_per_a"]
            w = [[drives[k].get(port, 0) for port in model.ports] for k in names]
            modes = model.combine(w)
            if (
                not model.combine(np.eye(len(model.ports)))["passed"]
                or not modes["passed"]
                or not all(
                    np.allclose(modes[k], data["mode_matrix"][k], atol=1e-10, rtol=1e-10) for k in modes
                )
            ):
                raise ValueError("Inconsistent magnetic mode matrix or resolution checks")
            return model
        except (KeyError, TypeError, AttributeError, IndexError) as exc:
            raise ValueError("Malformed magnetic model") from exc

    def _weights(self, weights, limit):
        w = np.asarray(weights)
        if (
            w.dtype.kind not in "iuf"
            or w.ndim != 2
            or w.shape[1] != len(self.ports)
            or not 0 < len(w) <= limit
        ):
            raise ValueError(f"Expected 1 to {limit} rows of real weights in port order")
        w = w.astype(float, copy=False)
        if not np.isfinite(w).all() or np.abs(w).max() > 100 or np.any(np.abs(w).max(axis=1) < 1e-9):
            raise ValueError("Supply finite, nonzero mode rows with |A per A| <= 100")
        return w

    def batch(self, weights) -> MagneticBatch:
        """Independent mode diagonals. Linear in batch size, no N-by-N interaction allocation."""
        w = self._weights(weights, 1_000_000)

        def diag(a):
            return np.einsum("ij,ij->i", w @ a, w)

        partial = diag(self.partial_nh)
        resistance = diag(self.resistance_ohm)
        change = sum(np.abs(diag(d)) for d in self.deltas_nh.values())
        loss = _loss(diag(self.sheet_norm), diag(self.projected_norm))
        # Suppress null combinations of redundant drives even if finite
        # precision leaves a small, positive residual after cancellation.
        accepted = (
            (partial > 1e-12 * ((w**2) @ self.partial_nh.diagonal()))
            & (resistance > 1e-12 * ((w**2) @ self.resistance_ohm.diagonal()))
            & (loss <= MAX_NORM_LOSS)
            & (change <= self.absolute_tolerance_nh + self.relative_tolerance * partial)
        )
        return MagneticBatch(partial, resistance, change, loss, accepted)

    def combine(self, weights):
        """Return signed mutual terms and resolution screens for up to 24 modes."""
        w = self._weights(weights, 24)
        m = w @ self.partial_nh @ w.T
        change = sum(np.abs(w @ d @ w.T) for d in self.deltas_nh.values())
        modes = self.batch(w)
        limit = self.absolute_tolerance_nh + self.relative_tolerance * np.abs(m)
        resolved = np.abs(m) > change + self.absolute_tolerance_nh
        self_sum = (w**2) @ np.diag(self.partial_nh)
        return {
            "partial_nh": m.tolist(),
            "self_sum_nh": self_sum.tolist(),
            "mutual_sum_nh": (np.diag(m) - self_sum).tolist(),
            "dc_resistance_ohm": (w @ self.resistance_ohm @ w.T).tolist(),
            "change_nh": change.tolist(),
            "sign_resolved": resolved.tolist(),
            "projection_loss": modes.projection_loss.tolist(),
            "passed": bool(modes.accepted.all() and (change <= limit).all()),
        }
