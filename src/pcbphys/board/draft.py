"""Turn read-only net and component discovery into an editable, route-only board task."""

from __future__ import annotations

from math import ceil
from pathlib import Path

from shapely.errors import GEOSException

from .plane_pair import decoupling_ports, pair_regions, plane_layout
from .route_layout import _easy_stack
from .schema import BoardTask

_SOURCE = (
    "Saved PCB stackup. All automatic defaults are <1 GHz engineering screening presets only. "
    "Confirm against device datasheets and design constraints before sign-off."
)


def _signals(nets):
    """Use the declared polarity when available. Never screen a mate again as a single."""
    paired = set()
    for evidence in ("declared_pair", "paired_name"):
        for name, row in nets.items():
            for other, basis in row["pair_candidates"].items():
                if basis != evidence or name in paired or other in paired:
                    continue
                paired.update((name, other))
                positive = (
                    row["declared_positive"] if basis == "declared_pair" else name[-1].upper() in "P+"
                )
                yield [name, other] if positive else [other, name]
    for name, row in nets.items():
        roles = set(row["roles"])
        if name not in paired and roles & {"clock", "digital"} and not roles & {"supply", "return"}:
            yield [name]


def _reference(returns, adjacent):
    # Prefer saved fills on the layers the solver actually checks, then plain GND.
    if not returns:
        return None

    def score(net):
        return len(adjacent.intersection(net["fill_layers"])), net["net"].upper() == "GND"

    best = max(map(score, returns))
    matches = [r["net"] for r in returns if score(r) == best]
    return matches[0] if len(matches) == 1 else None


def _review(source, candidates, inventory):
    shunts = {s["id"]: s for s in inventory["shunts"]}
    review = {
        "board_sha256": source["board_sha256"],
        "layer_order": source["layer_order"],
        "y_axis": source["y_axis"],
        "decoupling": [],
        "pdn_pairs": [],
        "supplies_needing_current": sorted(c["net"] for c in candidates if "supply" in c["roles"]),
        "unresolved_components": [],
        "deferred_routes": [],
        "checklist": [
            "所有自动默认值仅供 <1 GHz 工程筛查，不能替代器件手册、接口规范和最终签核。",
            "核对实际层叠、回流平面、差分极性、时延预算、边沿频谱与参考阻抗。检查未覆盖区段。",
            "按工况补充各电源的源端、负载端、回流路径、直流电流和压降预算。未自动施加激励。",
            "核对去耦器件实装、偏压容量、ESR/ESL，补充安装寄生及投影端口尺寸。候选未接入求解。",
        ],
    }
    for part in inventory["components"]:
        ref = part["reference"]
        if part["status"] == "unresolved":
            review["unresolved_components"].append({"reference": ref, "reasons": part["reasons"]})
        elif ref in shunts:
            review["decoupling"].append(
                {
                    **{k: part[k] for k in ("package", "at_mm", "power_net", "return_net")},
                    "shunt": shunts[ref],
                    "uncertainty": part["parasitics"]["uncertainty"],
                }
            )
    return review


def _adjacent_fills(gaps, candidates, returns):
    supplies = [c for c in candidates if "supply" in c["roles"] and "return" not in c["roles"]]
    for gap in gaps:
        a, b = gap["above"], gap["below"]
        for layer, ref in ((a, b), (b, a)):
            for power in (c["net"] for c in supplies if layer in c["fill_layers"]):
                for gnd in (c["net"] for c in returns if ref in c["fill_layers"]):
                    yield layer, power, ref, gnd, gap["height_mm"]


def _pdn_review(board, kicad, pairs, inventory, review):
    """List each actual common island separately. A draft never selects a drive port."""
    layout = None
    for layer, power, ref, gnd, height in pairs:
        try:
            if layout is None:
                layout = plane_layout(board, kicad)
            regions, _ = pair_regions(layout, layer, power, ref, gnd)
            for i, area in enumerate(regions, 1):
                caps = decoupling_ports(layout, inventory, power, gnd, area)
                review["pdn_pairs"].append(
                    {
                        "power_net": power,
                        "return_net": gnd,
                        "power_layer": layer,
                        "return_layer": ref,
                        "dielectric_mm": height,
                        "component": i,
                        "area_mm2": area.area,
                        "bounds_mm": list(area.bounds),
                        "holes": len(area.interiors),
                        "decoupling": [p["reference"] for p, _, reason in caps if not reason],
                    }
                )
        except (ValueError, ArithmeticError, GEOSException) as exc:
            review["checklist"].append(f"请复核 {power} ({layer}) / {gnd} ({ref}) 的铺铜。{exc}")
            if layout is None:
                break


def draft_task(
    project: str | Path, *, pcb: str | None = None, thickness_unit: str | None = None
) -> dict:
    """Read one PCB and return JSON-ready pcbphys.board/1 input with advisory review notes."""
    from . import _read

    path = Path(project).resolve(strict=True)
    job = BoardTask(
        format="pcbphys.board/1",
        name="<1 GHz route screening",
        source=_SOURCE,
        project=str(path),
        pcb=pcb,
        thickness_unit=thickness_unit,
    )
    board, source, candidates, inventory = _read(job, path)
    task = job.model_dump(exclude_none=True)
    review = task["review"] = _review(source, candidates, inventory)
    try:
        stack = board.route_stack if job.kicad else _easy_stack(board, thickness_unit)
        gaps = stack["gaps"]
        review["checklist"].extend(stack["warnings"])
    except ValueError as exc:
        gaps = []
        review["checklist"].append(f"请补全保存的层叠。暂用 1 mm 筛查净距，求解可能无法覆盖走线。{exc}")

    nets = {c["net"]: c for c in candidates}
    returns = [c for c in candidates if "return" in c["roles"] and "supply" not in c["roles"]]
    _pdn_review(board, job.kicad, _adjacent_fills(gaps, candidates, returns), inventory, review)
    analyses = task["analyses"]
    for names in _signals(nets):
        layers = {lid for n in names for lid in nets[n]["trace_layers"]}
        adjacent = set()
        heights = []
        for gap in gaps:
            a, b = gap["above"], gap["below"]
            if a in layers or b in layers:
                heights.append(gap["height_mm"])
                if a in layers:
                    adjacent.add(b)
                if b in layers:
                    adjacent.add(a)
        # Each local section requires >= 5h, including both sides of buried copper.
        required = 5 * max(heights) if heights else 1.0
        clearance = max(0.1, required, ceil(required * 100) / 100)
        reference = _reference(returns, adjacent)
        reason = None
        if any(set(nets[n]["roles"]) & {"supply", "return"} for n in names):
            reason = "ambiguous_signal_role"
        elif any(not nets[n]["trace_layers"] for n in names):
            reason = "missing_trace"
        elif reference is None:
            reason = "missing_or_ambiguous_return"
        elif any(len(n) > 256 or n != n.strip() or "\n" in n for n in [*names, reference]):
            reason = "invalid_net_name"
        elif clearance > 300:
            reason = "unsupported_clearance"
        elif len(analyses) >= 32:
            reason = "analysis_limit"
        if reason:
            review["deferred_routes"].append({"nets": names, "reason": reason})
            continue
        req = {
            "kind": "route",
            "reference_net": reference,
            "clearance_mm": clearance,
            "reference_ohm": 50,
            "loss": {"model": "lossless"},
            "sweep": {"stop_hz": 900e6, "points": 51},
        }
        if len(names) == 2:
            req.update(nets=names, pair={"max_skew_mm": 1.0, "max_skew_ps": 10.0})
        else:
            req.update(net=names[0], crosstalk={"max_gap_mm": 1.0})
        analyses[f"route_{len(analyses) + 1}"] = req
    BoardTask.model_validate(task)
    return task
