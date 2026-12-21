"""Translate observations into reviewable edits without changing solver verdicts."""

from __future__ import annotations

from .route_report import REASONS

_RETURN = {"no_direct_return", "auto_via_return_too_far", "distant_return_via"}
_REFERENCE = {"reference_gap", "missing_reference", "reference_unresolved", "reference_net_change"}
_OBSERVATIONS = {
    "dc_observation": ("dc", "检查两端之间的载流瓶颈，缩短或加宽供电和回流铜皮，复算压降。"),
    "magnetic_observation": ("magnetic", "缩小相应电流环路面积，复查支路方向及互感后复算。"),
    "section_impedance": ("impedance", "按实际叠层调整标记段的线宽、对内间距和参考面连续性，复算阻抗。"),
    "s_parameter_observation": ("si", "沿通道核对阻抗突变、换层回流和端接，修改后复算散射参数。"),
    "receiver_observation": ("eye", "从接收端回查端接、阻抗突变和回流，修改后按相同码率复算眼图。"),
}


def _point(m):
    if m.get("at_mm") is not None:
        return list(m["at_mm"])
    if m.get("start_mm") and m.get("end_mm"):
        return [(a + b) / 2 for a, b in zip(m["start_mm"], m["end_mm"], strict=True)]
    for loc in m.get("locations") or m.get("choices") or []:
        if (at := _point(loc)) is not None:
            return at
    return None


def _xy(p):
    return f"({p[0]:.6g}, {p[1]:.6g})"


def _nets(m, req):
    names = [m.get("net"), *(m.get("nets") or [])]
    if not m.get("location_role") or not any(names):
        names.extend(loc.get("net") for loc in m.get("locations") or m.get("choices") or [])
    if req.kind == "pdn":
        names.extend([req.power_net, req.return_net])
    elif not any(names):
        names = getattr(req, "nets", None) or [getattr(req, "net", None)]
    return [n for n in dict.fromkeys(names) if n]


def _tip(category, severity, nets, source, action, rationale, **extra):
    return {
        "severity": severity,
        "category": category,
        "target_nets": list(dict.fromkeys(n for n in nets if n)),
        "at_mm": _point(source),
        "action": action,
        "rationale": rationale,
        "evidence": {**source, **extra},
    }


def _return_via(m, req, via, reason):
    radius = None
    if req.pair:
        radius = req.pair.max_return_mm
        # Pair markers carry the union of both legs' reasons. A good leg must
        # not inherit its mate's missing or distant return.
        if via:
            direct = via["direct_returns"]
            if direct and direct[0]["distance_mm"] <= radius:
                return None
            if not direct and "no_direct_return" not in via["reasons"]:
                return None
            reason = "distant_return_via" if direct else "no_direct_return"
    elif req.circuit and req.circuit.auto_via_model:
        radius = req.circuit.auto_via_max_return_mm
    at = _point(m)
    centre = f"信号过孔 {_xy(at)} mm" if at else "标记的信号过孔"
    area = f"以{centre}为中心、半径 ≤ {radius:g} mm 的范围内" if radius else f"{centre}附近"
    return _tip(
        "return_via",
        "warning",
        [m.get("net"), req.reference_net],
        m,
        f"在{area}补一颗同参考网 {req.reference_net} 回流过孔，确认连接所跨参考层并满足孔间净距。",
        REASONS.get(reason, "未确认直连回流孔") + "，回流可能绕行。",
        reason=reason,
        reference_net=req.reference_net,
        max_return_mm=radius,
        nearest_direct_return=via["direct_returns"][0] if via and via["direct_returns"] else None,
    )


def _skew(raw, checks):
    lengths = raw["summary"]["lengths"]
    short, long = sorted(lengths, key=lambda n: lengths[n]["total_length_mm"])
    diff = lengths[long]["total_length_mm"] - lengths[short]["total_length_mm"]
    # A length match is a geometric target. Equal lengths can still have
    # different delays on different layers. Never convert ps using a fixed speed.
    target = short
    extra = {"lengths": lengths, "checks": checks, "reason": "skew_exceeded"}
    if diff > 0:
        extra.update(shorter_net=short, compensation_mm=diff)
        action = f"较短的 {short} 补长约 {diff:.5g} mm 可与 {long} 等长，保持差分间距并复算时延。"
    else:
        action = "两线等长，核对换层、介质与过孔延时，按传播时延调整走线。"
    if any(c["metric"] == "skew_ps" for c in checks):
        fast = min(lengths, key=lambda n: lengths[n]["flight_ps"])
        extra["faster_net"] = fast
        if not diff or fast != short:
            target = fast
            action = f"优先核对 {fast} 的层别和换层，按时延调相，避免直接按几何长度补偿。"
    anchor = max(
        (r for r in raw.get("runs", []) if r["net"] == target),
        key=lambda r: r["length_mm"],
        default={},
    )
    site = {k: anchor[k] for k in ("start_mm", "end_mm", "layer", "line_ids") if k in anchor}
    return _tip(
        "skew",
        "error",
        [short, long],
        site,
        action,
        "差分对失配超限。坐标指向待复核的直线段，补偿空间需按布线规则确认。",
        **extra,
    )


def _coupled(m, victim):
    source = m["aggressor"]["net"]
    span = f"{_xy(m['start_mm'])} → {_xy(m['end_mm'])} mm"
    gap = m["gap_mm"]
    geometry = f"{source} → {victim} 在 {span} 平行 {m['length_mm']:.5g} mm，净距 {gap:.5g} mm。"
    action = f"拉大 {source} 与 {victim} 的净距，或缩短标记区间内的平行走线，改线后复算。"
    if m.get("verdict") == "fail":
        note = "通道串扰超限，优先复查最小净距段，未定位唯一根因。"
    elif "peak_abs" in m:
        note = f"局部匹配端口峰值比 {m['peak_abs']:.4g}，仅用于筛查。"
    else:
        note = f"该段因 {m['reason']} 未通过局部模型检查，峰值未知。"
        action = f"先复核 {source} 与 {victim} 的截面及连续参考铜，再评估增加净距或缩短平行走线。"
    failed = m.get("verdict") == "fail"
    return _tip(
        "crosstalk",
        "error" if failed else "warning",
        [source, victim],
        m,
        action,
        geometry + note,
        victim_net=victim,
        aggressor_net=source,
    )


def _channel_coupling(raw, checks):
    geometry = raw["geometry"]
    source, victim = geometry["net_names"]
    closest = min(raw["sections"], key=lambda s: (s["gap_mm"], -s["length_mm"]))
    a, b = geometry["slices"][closest["index"]]
    return _coupled(
        {
            **b,
            "aggressor": {**a, "net": source},
            "layer": geometry["signal_layer"],
            "gap_mm": closest["gap_mm"],
            "length_mm": closest["length_mm"],
            "kind": "s_parameter_observation",
            "verdict": "fail",
            "checks": checks,
        },
        victim,
    )


def _advice(m, req, vias):
    kind = m.get("kind")
    reason = m.get("reason", kind)
    reasons = m.get("reasons") or [reason]
    nets = _nets(m, req)
    via_reason = next((r for r in reasons if r in _RETURN), None)
    if via_reason and req.kind == "route":
        return _return_via(m, req, vias.get(m.get("object_id")), via_reason)
    if "aggressor" in m and m.get("net"):
        return _coupled(m, m["net"])
    if reason in _REFERENCE and hasattr(req, "reference_net"):
        ref = req.reference_net
        return _tip(
            "reference_gap",
            "warning",
            [*nets, ref],
            m,
            f"将标记区段移到连续的 {ref} 参考铜上，避开跨槽。核对反焊盘和换层回流。",
            "投影区段缺少连续的指定参考，需核实实际回流路径。",
            reference_net=ref,
        )
    if reason in ("port_hole_overlap", "port_outside_overlap", "disconnected_ports"):
        return _tip(
            "pdn_port",
            "warning",
            nets,
            m,
            "移动或缩小投影端口，确保整个矩形避开孔洞、槽和边界，且各端口位于同一重叠铜区。",
            f"端口几何检查未通过（{reason}），需先修正投影才能评估阻抗。",
        )
    if kind == "impedance_excess":
        return _tip(
            "pdn",
            "error",
            nets,
            m,
            "核对观测端附近的去耦配置，缩短电容至电源和地平面的连接，复算目标频带阻抗。",
            f"{m['frequency_hz'] / 1e6:.5g} MHz 处阻抗 {m['magnitude_mohm']:.5g} mΩ 超过目标 {m['target_mohm']:.5g} mΩ。",
        )
    if m.get("metric") == "loop_nh" and m.get("verdict") == "fail":
        return _tip(
            "power_loop",
            "error",
            nets,
            m,
            "将热回路去耦电容（Buck 输入电容或 Boost 输出电容）靠近开关管焊盘，缩短回流路径并保持下方地平面完整。",
            f"板内铜皮热回路电感 {m['value']:.5g} nH 超过 {m['limit']:.5g} nH 预算，未计器件寄生。",
        )
    if kind in _OBSERVATIONS:
        category, action = _OBSERVATIONS[kind]
        return _tip(category, "error", nets, m, action, "观测值超出指定预算，位置用于复查，根因待确认。")
    if kind == "mesh_resolution" or m.get("verdict") == "inconclusive":
        return _tip(
            "resolution",
            "info",
            nets,
            m,
            "复核模型与网格收敛，再判断是否需要改线。",
            "当前数值变化不足以支持明确判定。",
        )
    if m.get("verdict") == "fail":
        return _tip(
            req.kind,
            "error",
            nets,
            m,
            "复查对应网络与预算，核对工作条件后重新求解。",
            f"{m['metric']} 超出指定预算。",
        )
    if reason in {"missing_stackup", "missing_permittivity", "unknown_side_dielectric"}:
        action = "按板厂叠层核对铜厚、介质厚度及介电常数，补全参数后重新提取。"
    elif reason and "series" in reason:
        action = "核对串联端接器件的两端网络、焊盘连接和实装阻值，确认后重新提取通道。"
    elif reason in {"foreign_contact", "copper_short", "foreign_copper_on_land"}:
        action = "核对异网铜接触，按安全净距移开导体并重新铺铜，运行 DRC 后再求解。"
    elif reason in {"unpaired_via", "asymmetric_via_pair", "ambiguous_via_pair"}:
        action = "核对差分换层，使用孔径相同、跨层一致且间距符合要求的配对过孔。"
    elif reason in {"unbonded_return", "unlinked_references"}:
        action = "核对两个参考面的直连回流过孔，检查连接区域和可用孔数是否满足模型条件。"
    elif reason == "nearby_copper":
        action = "核对区间内的邻近铜和焊盘。若为正常转角或焊盘过渡，请单独复查过渡区。"
    elif reason == "uncoupled":
        action = "核对差分对扇出和未配对区段，条件允许时缩短分离走线。"
    elif reason == "missing_line":
        action = "核对网络名与已保存的走线。仅有铺铜、焊盘或弧线时无法提取平行直线段。"
    else:
        action = "核对标记处的几何、连接与模型适用条件，再重新提取。"
    return _tip("model_review", "info", nets, m, action, REASONS.get(reason, reason or kind))


def _check_key(c):
    return tuple(c.get(k) for k in ("metric", "pair", "case", "section"))


def _findings(row, req):
    raw = row["result"] or {}
    summary = raw.get("summary", {})
    vias = {v["id"]: v for v in raw.get("transitions", [])}
    checks = {_check_key(c): c for c in row["checks"] if c["verdict"] != "pass"}
    skew = [
        c for c in checks.values() if c["metric"] in ("skew_mm", "skew_ps") and c["verdict"] == "fail"
    ]
    channel = [
        c
        for c in checks.values()
        if c["metric"] in ("max_next_abs", "max_fext_abs") and c["verdict"] == "fail"
    ]
    if skew:
        yield _skew(raw, skew)
    if channel:
        yield _channel_coupling(raw, channel)
    grouped = {_check_key(c) for c in skew + channel}
    for key in grouped:
        checks.pop(key)
    gaps = summary.get("reference_gaps", [])
    gap_runs = {g["run"] for g in gaps}
    if req.kind == "route" and not req.nets:
        # Single-ended markers use a clearance-expanded margin. Prefer exact
        # projected endpoints, including on the far side of a series resistor.
        runs = {r["id"]: r.get("net", req.net) for r in raw.get("runs", [])}
        for g in gaps:
            yield _advice(
                {**g, "kind": "route_gap", "reason": "reference_gap", "net": runs[g["run"]]}, req, vias
            )
    for m in row["markers"]:
        if _check_key(m) in grouped:
            continue
        if (
            m["kind"] == "route_gap"
            and m.get("reason") == "reference_margin"
            and m.get("run") in gap_runs
        ):
            continue
        # Avoid emitting the same failed check again as an unlocated edit.
        metrics = m.get("metrics") or [m.get("metric")]
        if m["kind"] == "section_impedance":
            metrics = ["impedance_error_ohm"]
        matched = [
            checks.pop(key)
            for metric in metrics
            if (key := _check_key({**m, "metric": metric})) in checks
        ]
        yield _advice({**m, "checks": matched} if matched else m, req, vias)
    for c in checks.values():
        locations = list(row["mapping"].get("terminals", {}).values())
        yield _advice({**c, "locations": locations}, req, vias)
    # Successful local four-ports have no failure marker. They remain advisory.
    study = summary.get("crosstalk") or raw.get("crosstalk") or {}
    for seg in study.get("segments", []):
        yield _coupled({**seg, "kind": f"{req.kind}_crosstalk"}, seg.get("net") or req.net)


def recommendations(analyses, requests):
    """Use analysis-local markers once. The board's flattened list mirrors them."""
    result, seen = [], {}
    for name, row in analyses.items():
        for tip in _findings(row, requests[name]):
            if not tip:
                continue
            e = tip["evidence"]
            key = (
                tip["category"],
                tip["severity"],
                tuple(tip["target_nets"]),
                tuple(tip["at_mm"] or []),
                e.get("layer"),
                e.get("reference_layer"),
                tuple(e.get("start_mm") or []),
                tuple(e.get("end_mm") or []),
                e.get("object_id"),
                e.get("probe_id"),
                e.get("max_return_mm"),
                _check_key(e),
                e.get("reason"),
                e.get("limit"),
                e.get("target_mohm"),
                e.get("peak_abs"),
            )
            if key not in seen:
                seen[key] = e
                e["analysis"] = name
                result.append(tip)
            elif seen[key]["analysis"] != name:
                first = seen[key]
                sources = first.setdefault("analyses", [first["analysis"]])
                if name not in sources:
                    sources.append(name)
    priority = {"error": 0, "warning": 1, "info": 2}
    return sorted(result, key=lambda item: priority[item["severity"]])
