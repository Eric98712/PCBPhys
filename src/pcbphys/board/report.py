"""Offline board overview. No scripts, external resources or design writes."""

from __future__ import annotations

import json
from collections import defaultdict
from html import escape

import numpy as np

from ..eye.report import _eye_plot
from . import magnetic_report, route_report
from .schema import BoardResult

_STYLE = """
:root{font:16px/1.55 system-ui,"Microsoft YaHei",sans-serif;color:#193040;background:#f1f5f6}
body{max-width:1120px;margin:0 auto;padding:28px 4vw}h1{font-size:clamp(23px,4vw,36px);line-height:1.25;margin:.5em 0}
h2{font-size:20px;margin:24px 0 10px}h3{font-size:16px;margin:4px 0 10px}
header{background:#11354a;color:white;border-radius:14px;padding:24px 28px}
header small{color:#addfdd;letter-spacing:.12em}header p,footer{color:#bdd4db;font-size:13px}
article,.box{background:white;padding:16px 20px;border:1px solid #d5e0e3;border-radius:12px;overflow:auto}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,380px),1fr));gap:12px}
span{font-weight:650;font-size:13px;border-radius:6px;padding:3px 7px;background:#e4edf1;color:#254854}
.fail{background:#fee7dc;color:#932d0b}.pass,.ok{background:#d5f2e8;color:#125b45}
.abstain,.inconclusive,.partial{background:#fff2d7;color:#754803}
p{margin:.5em 0}table{width:100%;border-collapse:collapse;text-align:left;font-size:14px}
th{font-size:13px;color:#506575}th,td{padding:7px;vertical-align:top;border-bottom:1px solid #e4eaed}
code{font-size:13px;overflow-wrap:anywhere}.note,footer{font-size:13px;color:#506575}
svg{width:100%;display:block;margin:auto}svg a:hover{opacity:.7}tr:target{background:#fff2d7}
summary{cursor:pointer;color:#126c71}details{margin-top:12px}b{color:#0b6469}strong{font-size:18px}
@media print{body{padding:0;background:white}header{background:white;color:#193040}article{break-inside:avoid}}
"""
_STATE = {
    "pass": "预算内",
    "fail": "超出预算",
    "not_evaluated": "未设预算",
    "inconclusive": "无法判定",
    "ok": "计算完成",
    "partial": "部分完成",
    "abstain": "拒算",
}
_KIND = {
    "si": "S 参数",
    "eye": "PRBS7 眼图",
    "dc": "直流压降",
    "pdn": "平面对阻抗",
    "magnetic": "板上部分电感",
    "power_loop": "DC-DC 开关电源热回路",
}
_MARK = {
    "dc_observation": "压降端点",
    "magnetic_observation": "电感预算观测端点",
    "power_loop": "热回路电感超限",
    "power_loop_crosstalk": "开关节点耦合未覆盖",
    "receiver_observation": "接收端",
    "section_impedance": "局部阻抗",
    "s_parameter_observation": "散射参数观测",
    "impedance_excess": "阻抗端口",
    "model_exclusion": "模型边界",
    "mesh_resolution": "网格未收敛",
    "route_gap": "未覆盖区段",
    "route_transition": "换层检查",
    "route_topology": "中心线连接",
    "route_barrel": "孔筒区间",
    "route_circuit": "等效电路",
}


def _e(value):
    return escape(str(value), quote=True)


def _badge(key):
    return f'<span class="{_e(key)}">{_e(_STATE.get(key, key))}</span>'


def _vector(xy):
    return f"({xy[0]:.5g}, {xy[1]:.5g})"


def _places(marker):
    if marker.get("choices"):
        return [{**p, "object_id": p["pad_id"]} for p in marker["choices"]]
    return marker.get("locations") or [marker]


def _position(row):
    location = row.get("at_mm")
    if location is not None:
        return _vector(location)
    if row.get("start_mm") and row.get("end_mm"):
        return _vector(row["start_mm"]) + " → " + _vector(row["end_mm"])
    return "坐标缺失"


def _map(report):
    points = defaultdict(list)
    lines = []
    for i, marker in enumerate(report["markers"], 1):
        for location in _places(marker):
            if location.get("at_mm") is not None:
                xy = location["at_mm"]
            elif location.get("start_mm") and location.get("end_mm"):
                a, b = location["start_mm"], location["end_mm"]
                xy = [(u + v) / 2 for u, v in zip(a, b, strict=True)]
                lines.append((a, b))
            else:
                continue
            points[tuple(xy)].append(i)
    if not points:
        return ""
    all_xy = [*points, *(p for line in lines for p in line)]
    x, y = zip(*all_xy, strict=True)
    dx, dy = max(x) - min(x), max(y) - min(y)
    scale = min(820 / max(dx, 1e-9), 260 / max(dy, 1e-9))
    cx, cy = min(x) + dx / 2, min(y) + dy / 2
    sign = -1 if report["board"]["y_axis"] == "up" else 1

    def xy(v):
        return 450 + (v[0] - cx) * scale, 160 + (v[1] - cy) * scale * sign

    svg = [
        '<svg viewBox="0 0 900 320" role="img" aria-label="超限位置投影">',
        '<rect width="900" height="320" fill="#f5f9fa" rx="12"/>',
    ]
    for a, b in lines:
        u, v = xy(a)
        p, q = xy(b)
        svg.append(
            f'<line x1="{u:.2f}" y1="{v:.2f}" x2="{p:.2f}" y2="{q:.2f}" stroke="#d97035" stroke-width="6"/>'
        )
    for at, numbers in points.items():
        u, v = xy(at)
        ids = ",".join(map(str, numbers))
        label = ids if len(ids) <= 5 else f"{numbers[0]}+"
        svg.append(
            f'<a href="#m{numbers[0]}"><title>#{ids} · {_vector(at)} mm</title>'
            f'<circle cx="{u:.2f}" cy="{v:.2f}" r="18" fill="#126970" stroke="white" stroke-width="2"/>'
            f'<text x="{u:.2f}" y="{v + 4:.2f}" text-anchor="middle" font-size="12" fill="white">{label}</text></a>'
        )
    return (
        "".join(svg)
        + '</svg><p class="note">按原板坐标等比例投影，仅显示已定位的标记。数字对应下表。点击数字查看坐标。</p>'
    )


def _markers(report):
    if not report["markers"]:
        return '<p class="note">无位置标记。拒算或未设预算时，请核对分析状态。</p>'
    rows = [
        _map(report),
        "<table><thead><tr><th>编号</th><th>观测项</th><th>网络 / 层</th><th>坐标 mm · 对象 ID</th></tr></thead>",
    ]
    for i, marker in enumerate(report["markers"], 1):
        loc = _places(marker)
        names, places = [], []
        for item in loc:
            net = item.get("net") or " / ".join(item.get("nets", []))
            layer = item.get("layer") or " / ".join(str(x) for x in item.get("layers", []))
            uid = item.get("object_id") or item.get("uuid") or "—"
            names.append(f"{_e(net)} · {_e(layer)}")
            places.append(f"{_position(item)} <code>{_e(uid)}</code>")
        title = _MARK.get(marker["kind"], marker["kind"])
        hz = marker.get("frequency_hz")
        freq = f" · {hz / 1e6:.5g} MHz" if hz is not None else ""
        rows.append(
            f'<tr id="m{i}"><td>{i}</td><td>{_e(marker["analysis"])} · {_e(title)}{freq}</td>'
            f"<td>{'<br>'.join(names)}</td><td>{'<br>'.join(places)}</td></tr>"
        )
    return "".join(rows) + "</table>"


def _recommendations(report):
    tips = report.get("recommendations", [])
    if not tips:
        return ""
    levels = {"error": ("fail", "超限"), "warning": ("inconclusive", "复查"), "info": ("", "提示")}
    rows = [
        f'<h2>改线与复核建议 · {len(tips)}</h2><div class="box">',
        '<p class="note">坐标单位为 mm。观测位置供定位，实际改线前请核对净距、连通性与制造规则。</p>',
        "<table><tr><th>级别 / 分析</th><th>网络 / 坐标</th><th>建议与依据</th></tr>",
    ]
    for tip in tips:
        css, level = levels[tip["severity"]]
        evidence = tip["evidence"]
        nets = _e(" / ".join(tip["target_nets"]) or "—")
        rows.append(
            f'<tr><td><span class="{css}">{level}</span><br>{_e(evidence.get("analysis", ""))}</td>'
            f"<td>{nets}<br>{_position(tip)}</td><td><b>{_e(tip['action'])}</b>"
            f"<br>{_e(tip['rationale'])}<details><summary>{_e(tip['category'])} · 查看证据</summary>"
            f"<code>{_e(json.dumps(evidence, ensure_ascii=False))}</code></details></td></tr>"
        )
    return "".join(rows) + "</table></div>"


def _power_loop(raw, mapping):
    if "loop_nh" not in raw:
        return magnetic_report.diagnostics(raw.get("magnetic", {}))
    parts = [
        (
            f"<p>板内热回路 <strong>{raw['loop_nh']:.5g} nH</strong> · 直流电阻 "
            f"<strong>{raw['dc_resistance_ohm'] * 1000:.5g} mΩ</strong></p>"
        ),
        magnetic_report.card(raw["magnetic"], mapping),
    ]
    if study := raw.get("crosstalk"):
        parts.append(
            f"<h3>{_e(study['switch_node'])} → 敏感线局部耦合 {_badge(study['status'])}</h3>"
            '<p class="note">仅列出已求解的同层平行段，按净距排序。峰值为匹配端口下单位入射波的幅度比。</p>'
        )
        for seg in study["segments"]:
            parts.append(
                f"<p>{_e(seg['net'])} · {_e(seg['layer'])} · {_position(seg)} mm<br>"
                f"净距 {seg['gap_mm']:.5g} mm · 平行 {seg['length_mm']:.5g} mm · "
                f"NEXT {seg['next']['peak_abs']:.4g} · FEXT {seg['fext']['peak_abs']:.4g}</p>"
            )
        if not study["segments"] and not study["excluded"]:
            parts.append("<p>在指定净距内未找到同层平行段。</p>")
    return "".join(parts)


def _frequency_plot(raw, checks):
    if raw["format"] in ("pcbphys.si.result/1", "pcbphys.route.circuit/1"):
        sweep = raw["sweep"]
        hz = np.asarray(sweep["frequency_hz"])
        x = hz
        y = np.hypot(*[np.asarray(sweep[k])[:, 0, 0] for k in ("s_real", "s_imag")])
        limit = next((c["limit"] for c in checks if c["metric"] == "max_s11_abs"), None)
        label = "|S₁₁| · 线性频率轴"
    else:
        hz = np.asarray(raw["frequency_hz"])
        x = np.log10(hz)
        y = np.maximum.reduce(
            [
                np.asarray(p["curve"]["abs_mohm"]) / np.asarray(p["curve"]["target_mohm"])
                for p in raw["probes"]
            ]
        )
        limit = 1.0
        label = "各探针中最大 |Z| / 目标值 · 对数频率轴"
    top = max(float(np.max(y)), limit or 0, 1e-12) * 1.12
    sx = 48 + (x - x[0]) * 408 / (x[-1] - x[0])
    sy = 161 - y * 123 / top
    points = " ".join(f"{u:.2f},{v:.2f}" for u, v in zip(sx, sy, strict=True))
    threshold = ""
    if limit is not None:
        at = 161 - 123 * limit / top
        threshold = f'<path d="M48 {at:g}H456" stroke="#ffb66b" stroke-dasharray="6 4"/>'
        label += f" · 虚线 {limit:.4g}"
    return f"""<svg viewBox="0 0 480 192" role="img" aria-label="{label}" font-size="12" fill="#c1d7e0">
<rect width="480" height="192" rx="5" fill="#0b2131"/><text x="12" y="20">{label}</text>
<path d="M48 38V161H456M48 38H456M48 99H456" fill="none" stroke="#405767"/>
<text x="42" y="42" text-anchor="end">{top:.3g}</text><text x="42" y="165" text-anchor="end">0</text>
<text x="48" y="182">{hz[0] / 1e6:.5g} MHz</text><text x="456" y="182" text-anchor="end">{hz[-1] / 1e6:.5g} MHz</text>
{threshold}<polyline points="{points}" fill="none" stroke="#50e2c5" stroke-width="1.8"/></svg>"""


def _geometry_inventory(data):
    if not data:
        return ""
    if "unavailable" in data:
        marker = data.get("marker") or {}
        detail = ""
        if "gap_mm" in marker:
            detail = (
                f" 板框端点 {_vector(marker['at_mm'])} mm 与最近端点 "
                f"{_vector(marker['nearest_endpoint_mm'])} mm 相距 {marker['gap_mm'] * 1e3:.5g} µm，"
                f"闭合容差 {marker['join_limit_mm'] * 1e3:.5g} µm 内有 {marker['candidates_in_tolerance']} 个候选端点。"
            )
        return f'<p class="note">几何清单不可用。{_e(data["unavailable"])}{detail}</p>'
    summary = (
        f"{data['copper_pads']} 个铜焊盘 · {data['plated_holes']} 个金属化孔（含 {data['plated_slots']} 个槽孔）"
        f" · {data['mechanical_holes']} 条非金属化孔记录 · {data['arc_tracks']} 段圆弧"
        f" · {data['saved_fills']} 块已保存的填充 · {data['cutouts']} 个板内开口"
    )
    text = [f'<h2>KiCad 几何清单</h2><div class="box"><p>{summary}</p>']
    text.append(
        f'<p class="note">按保存时的填充求解。识别 {data["keepouts"]} 个保留区，扣除 {len(data["mechanical_fill_cuts"])} 条机械孔与填充的相交记录。未检查保存后填充是否仍然有效。</p>'
    )
    for join in data["profile_joins"]:
        text.append(
            f"<p>板框端点 {_vector(join['start_mm'])} mm 处连接了 {join['gap_mm'] * 1e6:.3g} nm 间隙。铜层未做吸附。</p>"
        )
    for record in data["concentric_npth"]:
        text.append(
            f"<p>同心机械孔 {_vector(record['at_mm'])} mm 按并集扣铜，孔宽 {record['union_width_mm']:.5g} mm。请核对钻孔文件。</p>"
        )
    for row in data.get("geometry_notes", []):
        text.append(
            f"<p>几何复核 <code>{_e(row['object_id'])}</code> · {_e(row['reason'])} · "
            f"{_e(row['net'])} · {_e(row['layer'])} · {_vector(row['at_mm'])} mm</p>"
        )
    for row in data["bounded_obstacles"]:
        text.append(
            f"<p>按外包范围检查 <code>{_e(row['object_id'])}</code> · {_e(row['reason'])} · {_vector(row['at_mm'])} mm</p>"
        )
    for net, exclusions in data.get("net_exclusions", {}).items():
        text.append(f"<details><summary>{_e(net)} · {len(exclusions)} 条几何限制</summary>")
        for row in exclusions:
            text.append(
                f"<p><code>{_e(row['object_id'])}</code> · {_e(row['reason'])} · {_e(row['layer'])} · {_vector(row['at_mm'])} mm</p>"
            )
        text.append("</details>")
    if "stackup" in data:
        stack = data["stackup"]
        if "unavailable" in stack:
            text.append(f'<p class="note">叠层不可用。{_e(stack["unavailable"])}</p>')
        else:
            text.append(f"<p>读到 {len(stack['layers'])} 个铜层，厚度和介质参数见 JSON。</p>")
    if "terminals_by_net" in data:
        text.append("<h3>按网络查找焊盘</h3>")
        for net, rows in data["terminals_by_net"].items():
            text.append(f"<details><summary>{_e(net)} · {len(rows)} 个焊盘</summary>")
            for row in rows:
                text.append(
                    f"<p><code>{_e(row['pad_id'])}</code> · {_e(row['layer'])} · {_vector(row['at_mm'])} mm</p>"
                )
            text.append("</details>")
    for alias, rows in data["physical_pads"].items():
        text.append(f"<details><summary>{_e(alias)} · {len(rows)} 个物理对象</summary>")
        for row in rows:
            kind = "机械孔" if row["mechanical"] else row["net"] or "不可选作电气端子"
            text.append(
                f"<p><code>{_e(row['pad_id'])}</code> · {_e(kind)} · {_e(row['layer'] or '—')} · {_vector(row['at_mm'])} mm</p>"
            )
        text.append("</details>")
    return "".join(text) + "</div>"


def _mesh_attempts(mapping):
    attempts = mapping.get("mesh_attempts")
    if not attempts:
        return ""
    out = [f"<details><summary>网格检查记录 · {len(attempts)} 次</summary>"]
    for i, attempt in enumerate(attempts, 1):
        spec = attempt["settings"]
        counts = " → ".join(f"{n:,}" for n in attempt.get("nodes", []))
        out.append(
            f"<p>{i}. {_badge(attempt['status'])}　起始边长 {spec['max_edge_mm']:.5g} mm，孔周 {spec['via_sides']} 边，局部加密 {spec.get('adaptive_passes', 0)} 轮，上限 {spec['max_nodes']:,} 节点。</p>"
        )
        if counts:
            out.append(
                f'<p class="note">校验网格节点 {counts}，通量跳变指标 {attempt["flux_indicator"]:.4g}。</p>'
            )
        if attempt["reasons"]:
            out.append(f'<p class="note">{_e(" · ".join(attempt["reasons"]))}</p>')
        if branch := attempt.get("unresolved_branch"):
            at = _vector(branch["at_mm"]) + " mm" if "at_mm" in branch else ""
            out.append(
                f'<p class="note"><code>{_e(branch["id"])}</code> {at} · 单位激励下的支路电流变化 {branch["change_a_per_a"] * 1e6:.5g} µA，限值 {branch["limit_a_per_a"] * 1e6:.5g} µA。</p>'
            )
    return "".join(out) + "</details>"


def _pdn_notes(mapping):
    source = mapping.get("provenance", {})
    if "component_count" not in mapping:
        return ""
    notes = [
        (
            f"重叠区 {mapping['component']} / {mapping['component_count']}，"
            f"面积 {mapping['area_mm2']:.5g} mm²，内孔 {mapping['holes']} 个。"
        )
    ]
    if source.get("tan_delta_source") == "missing_assumed_lossless":
        notes.append("层叠未给出损耗角正切，本次按无介质损耗计算。")
    if source.get("auto_decoupling"):
        refs = "、".join(f"{p['reference']} ({p['package']})" for p in source["attached"])
        notes.append(f"自动接入 {refs or '0 颗'}。采用标称容量与封装默认 ESR/ESL，未计安装寄生。")
        for part in source["excluded"]:
            notes.append(f"未接入 {part['reference']}（{', '.join(part['reasons'])}）。")
    return "".join(f'<p class="note">{_e(note)}</p>' for note in notes)


def _card(name, item):
    raw = item["result"] or {}
    parts = [
        f"<h3>{_e(name)} · {_KIND[item['kind']]} {_badge(item['status'])} {_badge(item['verdict'])}</h3>"
    ]
    if item["kind"] == "pdn":
        parts.append(_pdn_notes(item["mapping"]))
    if item["kind"] == "power_loop":
        parts.append(_power_loop(raw, item["mapping"]))
    if item["mapping"].get("scope") == "local_straight_window":
        method = "自动选取" if item["mapping"].get("selection") == "longest_clear" else "指定"
        parts.append(
            f'<p class="note">仅计算选定的局部直线段，结果不覆盖两端焊盘、过孔和转弯。{method}的区段如下。</p>'
        )
        for span in raw.get("geometry", {}).get("slices", [[]])[0]:
            parts.append(
                f'<p class="note"><code>{_e(span["uuid"])}</code> · {_vector(span["start_mm"])} → {_vector(span["end_mm"])} mm</p>'
            )
    if item["status"] == "abstain":
        if item["kind"] == "magnetic":
            parts.append(magnetic_report.diagnostics(raw))
        parts.append(
            f'<p>{_e(", ".join(item["reasons"]))}</p><p class="note">{_e(item["detail"] or "")}</p>'
        )
        if budget := item["mapping"].get("mesh_budget"):
            planned = budget.get("required_sheet_nodes")
            known = (
                f"当前起始网格到第 {budget['levels']} 级至少需要 {planned:,} 个铜层节点。"
                if planned is not None
                else "尚无完整的铜层节点计数。"
            )
            parts.append(
                f'<p class="note">节点上限为 {budget["max_nodes"]:,}。{known}'
                "局部加密和孔壁可能需要更多节点。请复核网格尺寸与可用内存。</p>"
            )
        if any(m["kind"] == "mesh_resolution" for m in item["markers"]):
            parts.append(
                '<p class="note">下方标记指向网格变化较大的位置，不能据此判定板上存在缺陷。</p>'
            )
    elif item["kind"] == "magnetic":
        parts.append(magnetic_report.card(raw, item["mapping"]))
    elif item["kind"] == "si":
        m = raw["metrics"]
        parts.append(
            f"<p>最大 |S₁₁| <strong>{m['max_s11_abs']:.5g}</strong> · 最大插损 {m['max_insertion_loss_db']:.5g} dB</p>"
        )
        if item["mapping"].get("scope") == "local_straight_window":
            section = raw["sections"][0]
            label = "Z₀" if len(section["z_quasistatic_ohm"]) == 1 else "偶模 / 奇模"
            values = " / ".join(f"{v:.5g}" for v in section["z_quasistatic_ohm"])
            parts.append(
                f"<p>长度 {section['length_mm']:.5g} mm · 线宽 {section['width_mm']:.5g} mm · {label} {values} Ω</p>"
            )
        if "max_fext_abs" in m:
            parts.append(
                f"<p>最大 NEXT / FEXT 幅度 {m['max_next_abs']:.5g} / {m['max_fext_abs']:.5g}</p>"
            )
        parts.append(_frequency_plot(raw, item["checks"]))
    elif item["kind"] == "eye":
        m = raw["metrics"]
        parts.append(f"<p>眼高 <strong>{m['height_v']:.5g} V</strong> · 眼宽 {m['width_ui']:.5g} UI</p>")
        parts.append(_eye_plot(raw["eye"], m))
    elif item["kind"] == "dc":
        if "initial_mesh" in item["mapping"]:
            parts.append('<p class="note">初始网格未收敛，已按电流变化局部加密后重新检查。</p>')
        for case in raw["cases"]:
            for port, voltage in case["port_v"].items():
                parts.append(
                    f"<p>{_e(case['id'])} · {_e(port)} <strong>{voltage * 1000:.6g} mV</strong></p>"
                )
            for probe, voltage in case["observation_v"].items():
                parts.append(
                    f"<p>{_e(case['id'])} · {_e(probe)} <strong>{voltage * 1000:.6g} mV</strong></p>"
                )
            for probe, kelvin in case["kelvin"].items():
                parts.append(
                    f'<p class="note">{_e(probe)} 相对 {_e(kelvin["resistor"])} 的额外压差 {kelvin["error_v"] * 1000:+.6g} mV</p>'
                )
            parts.append(f'<p class="note">总损耗 {case["dissipated_w"] * 1000:.6g} mW</p>')
        for terminal, loc in item["mapping"]["terminals"].items():
            parts.append(
                f'<p class="note">{_e(terminal)} · {_e(loc["net"])} · {_e(loc["layer"])} · '
                f"{_vector(loc['at_mm'])} mm · <code>{_e(loc['object_id'])}</code></p>"
            )
    elif item["kind"] == "pdn":
        for probe in raw["probes"]:
            parts.append(
                f"<p>{_e(probe['id'])} · <strong>{probe['peak_mohm']:.5g} mΩ</strong> @ {probe['peak_hz'] / 1e6:.5g} MHz</p>"
            )
        parts.append(_frequency_plot(raw, item["checks"]))
        parts.append('<p class="note">投影端口，未推断焊盘与电源平面的导通关系。</p>')
    parts.append(_mesh_attempts(item["mapping"]))
    if item["checks"]:
        parts.append(
            "<details><summary>查看预算与数值变化</summary><table><tr><th>检查项</th><th>结果 / 限值</th><th>变化量</th></tr>"
        )
        for check in item["checks"]:
            qualifier = " · ".join(
                str(check[k]) for k in ("case", "pair", "section") if check.get(k) is not None
            )
            parts.append(
                f"<tr><td>{_e(check['metric'])} {_e(qualifier)}</td><td>{check['value']:.5g} "
                f"{_e(check['relation'])} {check['limit']:.5g} {_badge(check['verdict'])}</td>"
                f"<td>{check['change']:.3g}</td></tr>"
            )
        parts.append("</table></details>")
    return "<article>" + "".join(parts) + "</article>"


def render_html(report):
    BoardResult.model_validate(report)
    title, board = _e(report["name"]), report["board"]
    axis = "上" if board["y_axis"] == "up" else "下"
    reviews = [(name, item) for name, item in report["analyses"].items() if item["kind"] == "route"]
    cards = "".join(
        _card(name, item) for name, item in report["analyses"].items() if item["kind"] != "route"
    )
    view = route_report.overview(reviews) + "".join(
        route_report.card(i, name, item, board, _badge, _frequency_plot)
        for i, (name, item) in enumerate(reviews, 1)
    )
    regular = (
        {**report, "markers": [m for m in report["markers"] if not m["kind"].startswith("route_")]}
        if reviews
        else report
    )
    if cards or not reviews:
        view += f'<h2>同板独立分析</h2><div class="grid">{cards or "<article>仅列出候选网络，尚未指定物理分析。</article>"}</div>\n<h2>超限与拒算位置</h2><div class="box">{_markers(regular)}\n<p class="note">端口坐标表示观测位置。模型未定位引起超限的元件或走线根因。</p></div>'
    nets = "".join(
        f"<tr><td>{_e(n['net'])}</td><td>{_e(', '.join(n['roles']))}</td>"
        f"<td>{n['straight_length_mm']:.5g}</td><td>{_e(', '.join(n['evidence']))}</td></tr>"
        for n in report["critical_nets"]
    )
    count = sum(r["status"] == "ok" for r in report["analyses"].values())
    completion = f"完成 {count}/{len(report['analyses'])} 项"
    if reviews:
        partial = sum(r["status"] == "partial" for r in report["analyses"].values())
        withheld = len(report["analyses"]) - count - partial
        completion = f"完整 {count} 项 · 部分 {partial} 项 · 未出仿真值 {withheld} 项"
    warning = "并行邻近搜索达到上限。" if report["discovery"]["parallel_search_truncated"] else ""
    return f"""<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>PCBPhys · {title}</title><style>{_STYLE}{route_report.STYLE if reviews else ""}</style></head><body>
<header><small>PCBPhys　 /　 SI + PI　 /　 {_e(board["type"].upper())}</small><h1>{title}</h1>
{_badge(report["status"])} {_badge(report["verdict"])}　{completion}　·　{len(report["markers"])} 个位置标记
<p>{_e(board["title"])}　·　层序 {_e(" → ".join(map(str, board["layer_order"])))}　·　Y 轴向{axis}</p></header>
{_recommendations(report)}
{view}
{_geometry_inventory(report["discovery"].get("geometry"))}
<h2>关键网络候选</h2><div class="box"><table>
<tr><th>网络</th><th>候选用途</th><th>直线总长 mm</th><th>依据</th></tr>{nets}</table>
<p class="note">{warning}启发式排序仅供复核，未推断电流或速度。另有 {len(report["discovery"]["unclassified"])} 个网络未分类。</p></div>
<footer><p>各模型独立求解，仅检查任务声明的预算。数值变化量用于筛查，未经实物验证。</p>
<p>{_e(board["source"])}</p>PCB SHA-256　<code>{_e(board["board_sha256"])}</code><br>
报告 SHA-256　<code>{_e(report["result_sha256"])}</code></footer></body></html>"""
