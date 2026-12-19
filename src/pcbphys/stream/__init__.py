"""Long-lived, line-delimited evaluation of independent DC, SI and return tasks.

This adapter never combines quantities across physical models. Only a primary
"ok" has primary metrics. A supplementary local test cannot rescue a rejected
transmission-line analysis.
"""

from __future__ import annotations

import json
import platform
from collections import OrderedDict
from hashlib import sha256
from pathlib import Path
from typing import Annotated, Self

import numpy as np
import scipy
import shapely
from pydantic import ConfigDict, Field, TypeAdapter, ValidationError, model_validator
from shapely.errors import GEOSException

from .. import __version__
from ..contract import decode, digest
from ..core import current, provenance
from ..coupling import CouplingTask
from ..coupling import code_hash as coupling_code_hash
from ..coupling.solve import evaluate as evaluate_coupling
from ..evaluate import solve as dc_solve
from ..loops.evaluate import _solve as local_solve
from ..loops.evaluate import loop_code_hash
from ..loops.schema import Frequency, LoopJob
from ..schema import Job, Name, Spec
from ..si import analysis as si
from ..si.board import UnsupportedBoard
from ..si.schema import SiTask
from ..transition import TransitionTask, screen
from .result import result_schema as result_schema
from .sampling import Window, observe, traces

Task = Annotated[Job | SiTask | LoopJob | TransitionTask | CouplingTask, Field(discriminator="format")]
TASK = TypeAdapter(Task)
NAME = TypeAdapter(Name, config=ConfigDict(strict=True))


class Request(Spec):
    model_config = ConfigDict(
        title="PCBPhys stream request v1",
        json_schema_extra={
            "oneOf": [
                {"required": [key], "properties": {key: {"type": kind}, other: {"type": "null"}}}
                for key, kind, other in [("path", "string", "task"), ("task", "object", "path")]
            ]
        },
    )
    id: Name
    path: Name | None = None
    task: Task | None = None
    sampling_windows: list[Window] = Field(
        default_factory=list,
        max_length=32,
        description="Optional loaded victim voltage intervals relative to the incident midpoint",
    )
    local_check_hz: Frequency | None = Field(
        default=None,
        description="Optional separate local diagnostic for a single KiCad SI trace rejected for a reference gap",
    )

    @model_validator(mode="after")
    def one_task(self) -> Self:
        if (self.path is None) == (self.task is None):
            raise ValueError("Provide exactly one task or relative path")
        if len({w.id for w in self.sampling_windows}) != len(self.sampling_windows):
            raise ValueError("Window IDs must be distinct within each request")
        if self.sampling_windows and self.local_check_hz is not None:
            raise ValueError(
                "Loaded victim windows and a single-trace diagnostic are mutually exclusive"
            )
        return self


def stream_code_hash():
    sha = sha256(loop_code_hash().encode())
    sha.update(coupling_code_hash().encode())
    for path in sorted(Path(__file__).parent.glob("*.py")):
        sha.update(path.name.encode())
        sha.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return sha.hexdigest()


def _summary(family, scope, quality, metrics, location, *, warnings=None, details=None):
    passed = quality["passed"]
    if bool(quality["reasons"]) == passed or (passed and metrics is None):
        raise RuntimeError("Inconsistent solver gate")
    check = {
        "passed": passed,
        "reasons": quality["reasons"],
        "coordinates_mm": quality.get("coordinates_mm") or location,
        **({"detail": quality["detail"]} if "detail" in quality else {}),
        **(details or {}),
    }
    return {
        "family": family,
        "status": "ok" if passed else "abstain",
        "scope": scope,
        "metrics": metrics if passed else None,
        "quality": check,
        "warnings": warnings or [],
    }


def _dc(job, folder):
    r = dc_solve(job, base_dir=folder).report
    # Do not expose provisional load quantities from rejected DC solves.
    cases = [
        {
            k: item[k]
            for k in (
                "id",
                "currents_a",
                "observation_v",
                "observation_sign_resolved",
                "port_v",
                "dissipated_w",
                "kelvin",
                "power_interval_w",
            )
            if k in item
        }
        for item in r["cases"]
    ]
    metrics = {
        "port_order": [p["id"] for p in r["ports"]],
        "observation_order": [p["id"] for p in r["observations"]],
        "z_ohm": r["z_ohm"],
        "h_ohm": r["h_ohm"],
        "cases": cases,
    }
    result = _summary("dc", r["scope"], r["quality"], metrics, None, warnings=r["warnings"])
    result["temperature_c"] = job.temperature_c
    if job.layers == "from_board":
        result["resolved_layers"] = r["specification"]["layers"]
    return result, r["provenance"].get("kicad_sha256")


def _via_screen(job, folder):
    r = screen(job, base_dir=folder)
    result = _summary("transition", r["scope"], r["quality"], r["metrics"], None, warnings=r["warnings"])
    result.update(
        markers=r["markers"],
        net=job.kicad.net,
        reference_net=job.kicad.reference_net,
        probe_offset_mm=job.kicad.probe_offset_mm,
    )
    return result, r["provenance"]["board_sha256"]


def _local(job, folder, code):
    raw = local_solve(job, folder, False, code)
    geo = raw["geometry"]
    q = raw["quality"]
    location = geo.get("trace_centre_mm") or geo.get("signal_centre_mm")
    if location is None and raw["resolved"] and raw["resolved"]["kind"] == "via":
        post = raw["resolved"]["signal"]
        location = [post["x_mm"], post["y_mm"]]
    checks = {**q.get("diagnostics", {}), **q}
    details = {
        key: checks[key]
        for key in (
            "span_mm",
            "max_relative_change",
            "max_fraction_change",
            "observed_change_nh",
            "refinement",
            "electrical_length",
            "electrical_limit",
        )
        if key in checks
    }
    result = _summary(
        "loop", raw["scope"], q, raw["metrics"], location, warnings=geo.get("warnings"), details=details
    )
    result["exclusions"] = raw["exclusions"]
    result["er"] = job.er
    result["test_frequency_hz"] = job.test_frequency_hz
    result["reference_ohm"] = job.reference_ohm
    result["resolved"] = raw["resolved"]
    result["markers"] = {
        key: geo[key]
        for key in ("aperture_corners_mm", "trace_uuids", "zone_uuid", "layer_zone_uuids", "layers")
        if key in geo
    }
    return result, geo.get("board_sha256")


def _diagnose(job, folder, code, frequency, board_hash):
    k = job.kicad
    task = LoopJob.model_validate(
        {
            "format": "pcbphys.loop/1",
            "name": job.name,
            "geometry": {
                "kind": "slot_board",
                "path": k.path,
                "net": k.nets[0],
                "reference_net": k.reference_net,
            },
            "source": "Separate local diagnostic from the original single-trace SI board, zero-thickness PEC.",
            "er": job.stackup.er,
            "test_frequency_hz": frequency,
            "reference_ohm": job.reference_ohm,
        }
    )
    info, used = _local(task, folder, code)
    if not used or used != board_hash:
        raise ValueError("Board changed between SI and local evaluation")
    if info["status"] == "ok":
        geom = info["resolved"]
        if not geom.get("aperture") or abs(geom["height_mm"] - job.stackup.height_mm) > 1e-8:
            info["status"] = "abstain"
            info["metrics"] = None
            info["quality"] = {
                "passed": False,
                "reasons": ["stackup_height" if geom.get("aperture") else "unconfirmed_aperture"],
                "coordinates_mm": info["quality"]["coordinates_mm"],
            }
    return {
        **info,
        "board_sha256": used,
        "input_sha256": digest(task.model_dump()),
        "supplementary_only": True,
    }


def _signal(job, folder, code, frequency, need_waveforms):
    # The same analysis path as the SI batch API. Avoid constructing and hashing
    # the time and sweep arrays when only their metrics are requested.
    source = {}
    segments = None
    capture = None
    try:
        geometry = si.geometry(job, folder)
        source = geometry.provenance
        segments = [s.model_dump() for s in geometry.segments]
        model = si.prepare(job, geometry)
        source = si._source(model)
        signals = [] if need_waveforms else None
        data = si.analyze(model, full=False, capture=signals)
        if need_waveforms and data["quality"]["passed"]:
            quality = data["quality"]
            capture = traces(model, quality, signals), job.edge.window_ps, quality["time"]["dt_ps"]
    except (ArithmeticError, np.linalg.LinAlgError, UnsupportedBoard) as exc:
        data = si.failure(exc)
        if hasattr(exc, "board_sha256"):
            source.update(getattr(exc, "geometry", {}), board_sha256=exc.board_sha256)
    q = data["quality"]
    details = {
        key: q[key]
        for key in (
            "mesh_relative_change",
            "extent_relative_change",
            "max_transverse_wavelength_fraction",
            "frequency_step_times_flight",
        )
        if key in q
    }
    if q["passed"]:
        details["metric_changes"] = data["metric_changes"]
    result = _summary(
        "si",
        "quasi_tem_passive_symmetric",
        q,
        data["metrics"],
        None,
        warnings=source.get("warnings"),
        details=details,
    )
    result["port_order"] = ["near1", "far1"] if job.lines == 1 else ["near1", "near2", "far1", "far2"]
    result["reference_ohm"] = job.reference_ohm
    result["segments"] = segments
    result["stackup_overrides"] = source.get("stackup_overrides", {})
    result["conditions"] = {
        k: v for k, v in job.model_dump().items() if k in ("edge", "sweep", "loss", "victim", "stackup")
    }
    board = source.get("board_sha256")
    if job.stackup == "from_board":
        result["markers"] = {
            k: source[k]
            for k in (
                "signal_layer",
                "reference_layers",
                "affected_reference",
                "port_inset_mm",
                "slices",
            )
            if k in source
        }
        if "resolved_stackup" in source:
            result["conditions"]["stackup"] = source["resolved_stackup"]
    if frequency is not None and "reference_gap" in q["reasons"]:
        if job.stackup == "from_board":
            spec = si.Stackup.model_validate(source["resolved_stackup"])
            job = job.model_copy(update={"stackup": spec})
        result["local_diagnostic"] = _diagnose(job, folder, code, frequency, board)
    return result, board, capture


def _serialize(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode()


def _invalid(key, category, detail):
    return {
        "format": "pcbphys.stream.result/1",
        "id": key,
        "status": "invalid",
        "family": None,
        "hardware_validation": "not_established",
        "metrics": None,
        "quality": {"passed": False, "reasons": [category]},
        "error": detail,
    }


def _message(text, limit=192):
    """Keep invalid rows small and serializable, even with malformed Unicode."""
    text = str(text)
    if len(text) > limit:
        return "Detail omitted (too long)"
    return text.encode("utf-8", "replace").decode("utf-8")


def _issue(error):
    fields = [k if isinstance(k, int) else _message(k, 80) for k in error["loc"][:12]]
    # Union dispatch errors can include arbitrary user values in the default message.
    if error["type"].startswith("union_tag"):
        return {"at": fields, "reason": "Missing or unsupported task format or variant"}
    return {"at": fields, "reason": _message(error["msg"])}


class Evaluator:
    """One local session. Re-read tasks and fingerprint all board bytes on every call."""

    def __init__(self, root=None, *, cache_size=64):
        if type(cache_size) is not int or not 0 <= cache_size <= 4096:
            raise ValueError("cache_size must be an integer from 0 to 4096")
        self.root = None if root is None else Path(root).resolve(strict=True)
        if self.root is not None and not self.root.is_dir():
            raise ValueError("Expected a directory for root")
        self.cache_size = cache_size
        self._cache = OrderedDict()
        self.hits = self.misses = 0
        self.waveform_hits = 0
        self._captures = OrderedDict()
        self._local_code = loop_code_hash()
        self._core = current()
        self.provenance = {
            "code_sha256": stream_code_hash(),
            "version": __version__,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
        }

    def _resolve(self, folder, name, suffix):
        path = Path(name)
        if self.root is None:
            raise ValueError("File-backed requests require a root directory")
        if path.anchor or path.suffix.lower() != suffix or ":" in name or "\x00" in name:
            raise ValueError("Use a relative " + suffix + " path inside the evaluation root")
        resolved = (folder / path).resolve()
        if not resolved.is_relative_to(self.root) or resolved.suffix.lower() != suffix:
            raise ValueError("File reference is outside the evaluation root or has the wrong type")
        if not resolved.is_file():
            raise ValueError("Missing input file under the selected root")
        return resolved

    def _line(self, task, folder, frequency, windows, original, board):
        key = (original, board, current())
        if windows and key in self._captures:
            self.waveform_hits += 1
            self._captures.move_to_end(key)
            result, actual, capture = self._captures[key]
        else:
            result, actual, capture = _signal(task, folder, self._local_code, frequency, bool(windows))
            if capture is not None and self.cache_size and actual == board:
                # At most eight screened jobs. Do not keep the full SI time report or meshes.
                self._captures[key] = result, actual, capture
                while len(self._captures) > min(8, self.cache_size):
                    self._captures.popitem(last=False)
        if capture is not None:
            try:
                result = {**result, "sampling": observe(capture, windows)}
            except (ArithmeticError, UnsupportedBoard) as exc:
                # A bad requested interval invalidates this row only. Leave the waveform reusable.
                failure = si.failure(exc)
                result = {
                    **result,
                    "metrics": None,
                    "status": "abstain",
                    "quality": failure["quality"],
                }
        return result, actual

    def _request(self, req):
        folder = self.root or Path(".")
        task = req.task
        if task is None:
            path = self._resolve(folder, req.path, ".json")
            task = TASK.validate_python(decode(path.read_bytes()))
            folder = path.parent
        frequency = req.local_check_hz
        if frequency is not None and not (isinstance(task, SiTask) and task.kicad and task.lines == 1):
            raise ValueError("local_check_hz is only available for a KiCad SI job with a single trace")
        if req.sampling_windows and not (isinstance(task, SiTask) and task.victim):
            raise ValueError(
                "sampling_windows requires a coupled SI task with an edge and both victim loads"
            )
        windows = [w.model_dump() for w in req.sampling_windows]
        source = task.geometry if isinstance(task, LoopJob) else task.kicad
        board = None
        if hasattr(source, "path"):
            path = self._resolve(folder, source.path, ".kicad_pcb")
            board = sha256(path.read_bytes()).hexdigest()
        original = digest(task.model_dump())
        cache_key = (original, board, frequency, digest(windows) if windows else None, current())
        if cache_key in self._cache:
            self.hits += 1
            self._cache.move_to_end(cache_key)
            return decode(self._cache[cache_key])
        self.misses += 1
        if isinstance(task, LoopJob):
            output, actual = _local(task, folder, self._local_code)
        elif isinstance(task, CouplingTask):
            output, actual = evaluate_coupling(task, folder)
        elif isinstance(task, TransitionTask):
            output, actual = _via_screen(task, folder)
        elif isinstance(task, SiTask):
            output, actual = self._line(task, folder, frequency, req.sampling_windows, original, board)
        else:
            output, actual = _dc(task, folder)
        if actual != board:
            raise ValueError("Board identity changed during evaluation")
        result = {
            "format": "pcbphys.stream.result/1",
            "name": task.name,
            **output,
            "hardware_validation": "not_established",
            "provenance": {
                **self.provenance,
                **(provenance() if isinstance(task, (Job, SiTask, CouplingTask)) else {}),
                "input_sha256": original,
                "board_sha256": actual,
                "local_check_hz": frequency,
                "sampling_windows": windows,
            },
        }
        result["evaluation_sha256"] = digest(result)
        encoded = _serialize(result)
        if self.cache_size and len(encoded) <= 262144:
            self._cache[cache_key] = encoded
            while len(self._cache) > self.cache_size:
                self._cache.popitem(last=False)
        return decode(encoded)

    def evaluate(self, value):
        """Return one independent response. The transport id is outside the evaluation hash."""
        if self._core is not None and current() is not self._core:
            with self._core.activate():
                return self._evaluate(value)
        return self._evaluate(value)

    def _evaluate(self, value):
        key = None
        try:
            if isinstance(value, bytes):
                value = value.decode("utf-8-sig")
            raw = decode(value) if isinstance(value, str) else value
            if isinstance(raw, dict) and "id" in raw:
                name = NAME.validate_python(raw["id"])
                name.encode("utf-8")
                key = name
            req = Request.model_validate(raw)
            return {"id": req.id, **self._request(req)}
        except ValidationError as exc:
            errors = exc.errors(include_url=False, include_context=False, include_input=False)
            return _invalid(key, "invalid_request", [_issue(e) for e in errors[:8]])
        except OSError:
            return _invalid(key, "input_io", "Cannot open a required input file")
        except (ArithmeticError, np.linalg.LinAlgError) as exc:
            return _invalid(key, "solver_error", _message(exc))
        except (ValueError, TypeError, RecursionError, GEOSException) as exc:
            return _invalid(key, "invalid_input", _message(exc))
        except (KeyError, IndexError, RuntimeError, AttributeError, AssertionError) as exc:
            return _invalid(key, "processing_error", type(exc).__name__)
