"""Detached SVG route views. Distinguish the geometry, window and circuit screens."""

from __future__ import annotations

from html import escape
from math import hypot

STYLE = """
.route{margin:14px 0;padding:20px;border-radius:14px;scroll-margin-top:16px}
.route h3{font-size:19px}.route .muted,.railnote{font-size:13px;color:#536e7f}
.route-grid{display:grid;gap:18px;grid-template-columns:minmax(0,1fr) minmax(0,1.17fr);align-items:start}
.route-grid>div,.route-grid>figure{margin:0;min-width:0}
.route figcaption{font-size:12px;color:#455f70;line-height:1.7;margin:.5em 0}
.route table, .route-overview table{font-variant-numeric:tabular-nums}
.route-overview a,.route a{color:#086a76;text-underline-offset:.23em}
.route-overview th,.route-overview td{white-space:nowrap}
.route-overview td:first-child{white-space:normal;overflow-wrap:anywhere}
.route-overview .mini{display:none}
.route .secondary{color:#587383;font-size:13px}
.route-overview tr:hover,.route tr:hover{background:#f0f9f8}
.route details{border-top:1px solid #e5edf0;padding-top:10px}
.route summary{font-size:14px;font-weight:650}.route code{color:#445f6d;font-size:12px}
.route div.overflow{overflow:auto}.route .notice{background:#fff6e6;color:#84501e;padding:9px 12px;font-size:14px;border-radius:8px}
.route .line{display:inline-block;width:10px;height:10px;padding:0;vertical-align:middle;margin-right:4px}
.score{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:12px;margin:14px 0}
.score>div{background:white;border-radius:10px;padding:14px;border:1px solid #d5e0e3}
.score small{color:#516873;font-size:13px}.score b{display:block;font-size:23px}
.route table,.route p{overflow-wrap:anywhere}.route h4{margin:.55em 0}
@media(max-width:780px){header{padding:18px;line-height:1.8;font-size:14px}header small{letter-spacing:0}
.route-grid{display:block}.score{grid-template-columns:repeat(2,minmax(0,1fr));gap:8px}
.route-overview .wide{display:none}.route-overview .mini{display:table-cell}
.score>div{padding:10px}.score b{font-size:20px}.route,.route-overview{padding:12px}
.route td,.route th,.route-overview th,.route-overview td{padding:6px 4px;font-size:13px}
.route-overview p{font-size:14px}.route .overflow table{min-width:520px}}
@media(max-width:370px){.route-overview .optional{display:none}}
@media print{.route{break-inside:auto}.route-overview{overflow:visible}.route svg{max-height:235px}}
"""
REASONS = {
    "not_attempted": "导体身份不确定或缺少可配对直段，未执行配对",
    "coplanar_circuit": "共面接地仅支持局部截面，不能按孤立线级联",
    "stackup_thickness": "总厚与逐层记录不符，仅按保存的逐层值估算，不能签核",
    "reference_unresolved": "探测点缺少完整参考铜",
    "reference_net_change": "参考网络变化",
    "reference_obstructed": "参考区有孔或其他铜",
    "reference_margin": "参考面余量不足",
    "reference_gap": "参考面存在缺口",
    "unpaired_branch": "差分路径含分支或抽头，无法唯一配对",
    "uncoupled": "未找到满足间距的平行配线",
    "ambiguous_pairing": "同一区段存在多个配对候选",
    "unequal_pair_widths": "线宽不同，不适用对称差分截面",
    "unpaired_via": "附近没有相同换层的配对孔",
    "ambiguous_via_pair": "过孔配对不唯一",
    "asymmetric_via_pair": "配对孔的孔径或盘径不一致",
    "pair_direction": "两线的端口方向或耦合区段顺序不一致",
    "distant_return_via": "直连回流孔超出指定距离",
    "flight_unavailable": "缺少可靠的时延估算",
    "skew_exceeded": "对内失配超限",
    "missing_reference": "相邻层没有指定的参考铺铜",
    "insufficient_reference_clearance": "净空小于所需的 5h",
    "short_window": "可用长度不足",
    "nearby_copper": "焊盘、孔或其他走线进入净空",
    "ambiguous_arms": "孔的接线数量或层不符合双臂模型",
    "probe_outside_arm": "直线太短，无法放置探测点",
    "no_direct_return": "未找到同一参考区域的直连回流孔",
    "unlinked_references": "未确认两个参考面直连",
    "off_centre_contact": "接触偏离中心",
    "side_contact": "线宽范围内侧接",
    "overlapping_lands": "孔盘或焊盘重叠",
    "ambiguous_pad_tap": "同一焊盘有多个接入点",
    "centreline_join_unresolved": "中心线无法唯一拼接",
    "disconnected_route": "选中铜箔存在独立部分",
    "foreign_contact": "异网接触需复查",
    "board_edge": "靠近板边或开孔",
    "window_budget_exceeded": "超过本次局部求解数量上限",
    "load_coverage": "还需声明其余焊盘的负载",
    "via_model_coverage": "缺少或多填过孔等效参数",
    "via_stub": "孔筒残桩未建模",
    "outside_via_band": "扫频超过过孔模型频带",
    "unknown_side_dielectric": "缺少内层走线侧壁介电常数",
    "unresolved_launch": "过孔避空不符合模型",
    "electrically_large_launch": "过孔避空超出集总模型的电尺寸限制",
    "electrically_long_via": "孔筒或直连回流孔距离超出集总模型的电尺寸限制",
    "unresolved_insertion_loss_peak": "频点之间仍有未解析的插损峰",
    "frequency_midpoint_change": "频率中点插值偏差超限",
    "mesh_loss_change": "网格变化引起的插损变化超限",
    "extent_loss_change": "计算域变化引起的插损变化超限",
    "cross_section_mesh": "截面网格未收敛",
    "cross_section_extent": "截面计算域未收敛",
    "missing_permittivity": "层叠缺少介电常数",
    "unknown_termination": "未识别走线末端负载",
    "route_cycle": "存在闭合环路，超出树形电路模型",
    "signal_zone": "信号网络含铺铜",
    "curved_trace": "圆弧已计入总长，未进入直线截面求解",
    "mechanical_hole": "机械孔与铜相交",
    "keepout_conflict": "保留区与已保存铜发生冲突",
    "overlap": "中心线局部重叠",
    "missing_port": "端口焊盘不在本网络上",
    "missing_series_resistor": "端口所在的两网之间未找到串联电阻",
    "ambiguous_series_resistor": "两网之间存在多个可能的串联电阻",
    "unresolved_series_resistor": "无法确认两脚串联端接电阻及其阻值",
    "ambiguous_series_pad": "串联电阻焊盘无法唯一接入",
    "series_pad_conflict": "串联电阻焊盘重复用作端口或负载",
    "electrically_large_resistor": "串联电阻跨距超过集总模型的电尺寸限制",
    "antipad_geometry": "反焊盘形状或参考层外形不匹配",
    "short_discontinuity_region": "相邻节点间距不足",
    "outside_auto_via_band": "自动过孔准静态模型仅适用于不高于 1 GHz",
    "auto_via_return_too_far": "最近直连回流孔超出自动模型距离上限",
    "auto_via_geometry": "过孔钻径、镀铜壁或环路几何不符合自动模型",
    "auto_via_reference_geometry": "自动模型缺少可确认的参考面或独立反焊盘",
}


def _e(v):
    return escape(str(v), quote=True)


def _reason(values):
    return "、".join(_e(REASONS.get(k, k)) for k in dict.fromkeys(values))


def _xy(point):
    return "(" + ", ".join(f"{v:.3f}" for v in point) + ")"


def _span(item):
    return _xy(item["start_mm"]) + " → " + _xy(item["end_mm"])


def _pct(value):
    return f"{value:.2%}" if value is not None else "—"


def _draw(r, board):
    points = [item[key] for item in r["runs"] for key in ("start_mm", "end_mm")]
    graphs = list(r["topology"].values()) if "nets" in r["summary"] else [r["topology"]]
    pads = [p for g in graphs for p in g["pads"]]
    curves = {k: v for g in graphs for k, v in g.get("arc_paths_mm", {}).items()}
    points.extend(pt for path in curves.values() for pt in path)
    points.extend(v["at_mm"] for v in pads + r["transitions"])
    if not points:
        return ""
    xs, ys = zip(*points, strict=True)
    scale = min(444 / max(1e-6, max(xs) - min(xs)), 230 / max(1e-6, max(ys) - min(ys)))
    cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
    sign = -1 if board["y_axis"] == "up" else 1

    def xy(at):
        return (248 + (at[0] - cx) * scale, 144 + sign * (at[1] - cy) * scale)

    def line(item, color, width, title, dash=""):
        x, y = xy(item["start_mm"])
        u, v = xy(item["end_mm"])
        return (
            f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{u:.2f}" y2="{v:.2f}" stroke="{color}" '
            f'stroke-width="{width}" stroke-linecap="round"{dash}><title>{_e(title)}</title></line>'
        )

    body = [
        '<svg viewBox="0 0 496 288" role="img" aria-label="按原坐标等比例绘制的走线路径">',
        '<rect width="496" height="288" rx="10" fill="#102a3a"/>',
    ]
    for uid, path in curves.items():
        coords = " ".join(f"{x:.2f},{y:.2f}" for x, y in map(xy, path))
        body.append(
            f'<polyline points="{coords}" fill="none" stroke="#d4a3fa" stroke-width="4"><title>{_e(uid)} · 圆弧，仅作几何检查</title></polyline>'
        )
    for t in r["runs"]:
        lid = t["layer"]
        dash = "" if lid == board["layer_order"][0] else ' stroke-dasharray="5 6"'
        body.append(line(t, "#93afc0", 4, f"{t['id']} · {lid} · {t['length_mm']:.3f} mm", dash))
        for g in (t["reference_projection"] or {}).get("gaps", []):
            body.append(
                line(g, "#ff9589", 3, f"{t['id']} · 参考铜投影缺口 · {g['length_mm']:.3f} mm", dash)
            )
    for p in pads:
        x, y = xy(p["at_mm"])
        body.append(
            f'<rect x="{x - 5:.2f}" y="{y - 5:.2f}" rx="1" width="10" height="10" fill="#ffffff"><title>{_e(p["id"])}</title></rect>'
        )
    for w in r["summary"]["windows"]:
        if "mate" in w:
            title = f"{w['id']} · {w['length_mm']:.3f} mm · Zdiff {w['z_diff_ohm']:.3f} Ω"
            body.extend(line(part, "#42e1b7", 3, title) for part in (w, w["mate"]))
        else:
            body.append(
                line(w, "#42e1b7", 7, f"{w['id']} · {w['length_mm']:.3f} mm · {w['z0_ohm']:.3f} Ω")
            )
    for p in r["transitions"]:
        x, y = xy(p["at_mm"])
        body.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="6" fill="#102a3a" stroke="#ffc060" stroke-width="3"><title>{_e(p["id"])}</title></circle>'
        )
    taken = [xy(p["at_mm"]) for p in pads + r["transitions"]]
    for w in sorted(r["summary"]["windows"], key=lambda w: -w["length_mm"])[:12]:
        x, y = xy(w["start_mm"])
        u, v = xy(w["end_mm"])
        length = max(1e-9, hypot(u - x, v - y))
        for d in (-17, 17, -31, 31):
            a, b = (x + u) / 2 + d * (y - v) / length, (y + v) / 2 + d * (u - x) / length
            if not (18 < a < 478 and 12 < b < 276):
                continue
            if any(abs(a - j) < 28 and abs(b - k) < 15 for j, k in taken):
                continue
            taken.append((a, b))
            body.append(
                f'<text x="{a:.2f}" y="{b + 4:.2f}" text-anchor="middle" fill="#82ffdb" '
                f'stroke="#102a3a" paint-order="stroke" stroke-width="3" font-size="13" font-weight="700">{_e(w["id"])}</text>'
            )
            break
    body.append("</svg>")
    return (
        "<figure>"
        + "".join(body)
        + """<figcaption>紫色为圆弧。直线中实线为顶层，虚线为其余层。绿色为可算区段，粉色为参考铜投影缺口，灰色为其他走线。白方块为焊盘，橙圈为镀孔。中心线按坐标绘制，线宽与孔径不按比例。</figcaption></figure>"""
    )


def overview(entries):
    ok = [(i, name, a["result"]["summary"]) for i, (name, a) in enumerate(entries, 1) if a["result"]]
    if not ok:
        return ""
    length = sum(s["trace_length_mm"] for _, _, s in ok)
    local = sum(s["covered_mm"] for _, _, s in ok)
    projected = [s["projected_reference_mm"] for _, _, s in ok]
    projection = (
        f"相邻参考铺铜覆盖中心线的 <b>{sum(projected) / length:.2%}</b>，"
        if None not in projected
        else ""
    )
    n = sum(s["windows_ok"] for _, _, s in ok)
    h = sum(s["via_count"] for _, _, s in ok)
    rows = []
    for i, name, s in ok:
        checked = f"{s['transitions_ok']} / {s['via_count']}" if s["via_count"] else "—"
        rows.append(
            f'<tr><td><a href="#route{i}" title="{_e(name)}">{_e(s["net"])}</a></td><td class="wide">{s["line_count"] + s.get("arc_count", 0)}</td>'
            f'<td class="wide">{s["pad_count"]}</td><td>{checked}</td>'
            f'<td class="optional">{_pct(s["projected_reference_fraction"])}</td>'
            f'<td>{s["windows_ok"]}</td><td class="wide">{s["covered_mm"]:.3f} / {s["trace_length_mm"]:.3f}</td>'
            f"<td>{s['coverage_fraction']:.2%}</td></tr>"
        )
    return f"""<h2>沿线检查</h2>
<div class="score"><div><small>取得拓扑的任务</small><b>{len(ok)} / {len(entries)}</b></div>
<div><small>信号镀孔</small><b>{h}</b></div><div><small>可算直线段</small><b>{n}</b></div>
<div><small>局部覆盖长度</small><b>{local:.2f} mm</b></div></div>
<div class="box route-overview"><p>所列走线共 {length:.2f} mm。{projection}局部阻抗计算覆盖 <b>{local / length:.2%}</b>。按任务分别累加，不计垂直孔筒。</p>
<table><tr><th>网络</th><th class="wide">走线数</th><th class="wide">焊盘数</th><th class="wide">换层通过 / 总孔数</th><th class="mini">通过/孔</th><th class="optional">参考投影</th><th>区段</th><th class="wide">局部 / 总长 mm</th><th>局部覆盖</th></tr>
{"".join(rows)}</table><p class="railnote">点网络名查看图和坐标。参考投影只统计相邻层同时存在指定铺铜的长度，正常避空也会产生缺口。局部计算另需检查净空、截面和收敛性。两项比例都不能当作设计得分。</p></div>"""


def _via_rows(r):
    lines = []
    for v in r["transitions"]:
        layer = " → ".join(map(str, v["layers"])) or "—"
        stubs = " / ".join(f"{x['to_outer_face_mm']:.4f}" for x in v["stubs"]) or "—"
        test = _reason(v["reasons"]) or f"最近直连回流孔 {v['direct_returns'][0]['distance_mm']:.3f} mm"
        nearest = v["nearest_reference_via"]
        distance = (
            f"{nearest['distance_mm']:.3f} mm<br><code>{_e(nearest['id'])}</code>" if nearest else "—"
        )
        probes = "".join(
            f"<br><small>{_e(p['signal_layer'])} → {_e(p['reference_layer'])} · {_xy(p['at_mm'])} · {_e('/'.join(p['nets']) or '未确认')}</small>"
            for p in v["reference_probes"]
        )
        lines.append(
            f"<tr><td>{_xy(v['at_mm'])}<br><code>{_e(v['id'])}</code></td><td>{_e(layer)}</td><td>{stubs}</td><td>{distance}</td><td>{test}{probes}</td></tr>"
        )
    if not lines:
        return ""
    return f"""<details><summary>查看 {len(lines)} 个信号孔的接入层、残桩和参考面</summary>
<p class="muted">层号按源文件标识。探测行从信号层指向参考层，坐标以 mm 表示。最近参考孔仅按孔心平面距离排序，能否直连以参考检查为准。</p>
<div class="overflow"><table><tr><th>孔心 mm</th><th>接入层</th><th>残桩 mm</th><th>最近参考孔</th><th>参考检查</th></tr>{"".join(lines)}</table></div></details>"""


def _circuit(r, plot):
    bits = []
    if series := r["summary"].get("series_resistor"):
        a, b = series["nets"]
        bits.append(
            f"<p>{_e(a)} → <b>{_e(series['reference'])} 串联 {series['series_ohm']:g} Ω</b> → {_e(b)}"
            "。采用标称阻值，忽略封装寄生。</p>"
        )
    if notices := r["summary"].get("disturbances"):
        items = "".join(
            f"<li>{_e(d['run'])} · {_e(d['layer'])} · {_e(d['object_id'])}　"
            f"{_xy(d['at_mm'])} mm，净距 {d['gap_mm']:.3f} mm，影响长度 {d['length_mm']:.3f} mm</li>"
            for d in notices
        )
        bits.append(
            f"<details><summary>净空边缘局部扰动（{len(notices)}），未计算附加耦合</summary>"
            f"<ul>{items}</ul></details>"
        )
    for b in r["barrels"]:
        label = " → ".join(map(str, b["reference_layers"]))
        result = (
            f"<b>{b['result']['metrics']['value_nh']:.5f} nH</b>"
            if b["status"] == "ok"
            else _reason(b["reasons"])
        )
        bits.append(
            f'<p>层 {_e(label)} 之间的局部外电感　{result}</p><p class="muted">仅限所选层间距，未直接代入换层电路。</p>'
        )
    c = r["circuit"]
    if not c:
        return "".join(bits)
    if c["status"] != "ok":
        bits.append(f'<p class="notice">未生成等效电路响应。{_reason(c["quality"]["reasons"])}</p>')
    else:
        m = c["metrics"]
        spec = c["specification"]["circuit"]
        bits.append(
            f"<h4>给定参数下的两端口电路　{_e(' → '.join(c['port_order']))}</h4>"
            f"<p>最大 |S₁₁| <b>{m['max_s11_abs']:.5g}</b>　最大插损 <b>{m['max_insertion_loss_db']:.5g} dB</b></p>"
            f'<p class="muted">使用理想拐角、分支和焊盘。{_e(spec["source"])}</p>'
        )
        cards = {l["via_id"]: l["model"] for l in c["links"].values() if l["kind"] == "via"}
        for uid, card in cards.items():
            bits.append(
                f'<p class="muted">过孔 <code>{_e(uid)}</code>　串联 {card["series_ohm"]:.5g} Ω、{card["series_nh"]:.5g} nH，两端合计 {card["total_shunt_pf"]:.5g} pF。{_e(card["source"])}</p>'
            )
            if card.get("scope") == "automatic_quasistatic_via_pi":
                p = card["provenance"]
                bits.append(
                    f'<p class="muted">自动准静态估算：R 为 {p["series_ohm_frequency_hz"] / 1e6:g} MHz 值，'
                    f"直流环路 {p['dc_loop_ohm']:.5g} Ω；最近直连地孔 "
                    f"{p['return_via']['distance_mm']:.3f} mm，有效段 {p['effective_length_mm']:.3f} mm。"
                    f"有效上限 {card['valid_to_hz'] / 1e6:g} MHz。电容为经验近似，误差未经实物标定；"
                    f"未解析孔口扩散、内部电感与邻近效应。径向镀厚 {card['resistance_model']['plating_um']:g} µm 为假设值。</p>"
                )
                for layer, shape in p.get("antipad_geometry_by_layer", {}).items():
                    bits.append(
                        f'<p class="muted">{_e(layer)} 反焊盘偏心 {shape["center_offset_mm"]:.3f} mm，'
                        f"最大与最小半径之比 {shape['roundness_ratio']:.3f}，"
                        f"孔盘最小净距 {shape['min_land_clearance_mm']:.3f} mm。</p>"
                    )
        for uid, load in spec["loads"].items():
            desc = (
                "开路"
                if load["kind"] == "open"
                else (f"{load['resistance_ohm']} Ω　" if load["resistance_ohm"] else "")
                + f"{load['capacitance_pf']} pF"
            )
            bits.append(f'<p class="muted">负载 {_e(uid)}　{desc}</p>')
        bits.append(plot(c, []))
    return "".join(bits)


def _distant(r):
    summary = r["summary"]
    unavailable = summary.get("distant_unavailable_runs", [])
    rows = []
    for d in summary.get("distant_reference", []):
        levels = [d["signal_layer"], *d["intermediate_layers"], d["reference_layer"]]
        path = _e(" → ".join(map(str, levels)))
        ids = _e(", ".join(d["blocking_ids"]) or "—")
        rows.append(
            f"<tr><td>{_e(d['run'])}<br>{path}</td>"
            f"<td>{d['face_gap_mm']:.3f} / {d['clearance_mm']:.3f}</td>"
            f"<td>{d['projected_mm']:.3f}</td>"
            f"<td>{d['unobstructed_mm']:.3f}</td>"
            f"<td>{d['corridor_mm']:.3f}</td><td><code>{ids}</code></td></tr>"
        )
    if not rows and not unavailable:
        return ""
    problem = (
        f'<p class="notice">以下走线的隔层投影未能完成　{_e(", ".join(unavailable))}</p>'
        if unavailable
        else ""
    )
    data = (
        '<div class="overflow"><table><tr><th>走线与层序</th><th>层距 / 净空</th>'
        "<th>投影</th><th>未遮挡</th><th>满足净空</th><th>中间层遮挡图元</th></tr>"
        + "".join(rows)
        + "</table></div>"
        if rows
        else ""
    )
    return f"""<details><summary>查看隔层参考铜与中间层遮挡</summary>
<p class="muted">单位 mm。只看相邻层投影缺口内更远的同名铺铜，内层上下两侧分开统计。未遮挡表示中心线投影避开中间层的铜。净空取指定值与铜面间距 5 倍中的较大值，另计半线宽。即使满足净空，也不计入局部阻抗或回流判定。</p>
{problem}{data}</details>"""


def _intervals(r):
    rows = []
    graph = r["topology"]
    for e in graph["edges"].values():
        if e["kind"] == "arc":
            points = [_xy(graph["nodes"][e[k]]["at_mm"]) for k in ("a", "b")]
            rows.append(
                f"<tr><td>{_e(e['layer'])}<br><code>{_e(e['object_id'])}</code></td><td>{' → '.join(points)}</td><td>{e['length_mm']:.3f}</td><td>圆弧，计入总长，未作截面仿真</td></tr>"
            )
    for t in r["runs"]:
        for part in sorted(t["windows"] + t["excluded"], key=lambda x: x["offset_mm"][0]):
            blockers = [t["obstacles"][i] for i in part.get("obstacles", [])]
            ids = ", ".join(dict.fromkeys(x["object_id"] for x in blockers if "object_id" in x))
            label = _e(part["id"]) if "id" in part else _reason(part["reasons"])
            rows.append(
                f"<tr><td>{_e(t['id'])} · {_e(t['layer'])}<br><code>{_e(', '.join(t['line_ids']))}</code></td>"
                f"<td>{_span(part)}</td><td>{part['length_mm']:.3f}</td>"
                f"<td>{label}<br><code>{_e(ids)}</code></td></tr>"
            )
    out = f"""<details><summary>查看可算区段、未覆盖部分的端点与相关图元</summary>
<div class="overflow"><table><tr><th>走线 · 层 · 图元</th><th>端点 mm</th><th>长度 mm</th><th>区段编号或限制 · 邻近图元</th></tr>{"".join(rows)}</table></div></details>"""
    if r["summary"]["reference_gaps"]:
        gaps = "".join(
            f"<tr><td>{_e(g['run'])}</td><td>{_e(g['layer'])} → {_e(g['reference_layer'])}</td>"
            f"<td>{_span(g)}</td><td>{g['length_mm']:.3f}</td></tr>"
            for g in r["summary"]["reference_gaps"]
        )
        out += f"""<details><summary>查看相邻参考铺铜的投影缺口</summary>
<p class="muted">按参考层分别列出。两侧重叠的缺口只在总长度中计一次，避空和没有保存铺铜的区域都计入缺口。此处没有判断回流电流大小或走向。</p>
<div class="overflow"><table><tr><th>走线</th><th>信号层 → 参考层</th><th>端点 mm</th><th>缺口 mm</th></tr>{gaps}</table></div></details>"""
    return out


def _optional(value, unit):
    return "—" if value is None else f"{value:.3f} {unit}"


def _pair_circuit_reason(reasons):
    if reasons == ["asymmetric_via_pair"]:
        return "配对孔或其回流路径不对称"
    if reasons == ["outside_auto_via_band"]:
        return "差分过孔对要求扫频上限低于 1 GHz"
    return _reason(reasons)


def _pair_circuit(c):
    if not c:
        return ""
    if c["status"] != "ok":
        detail = _pair_circuit_reason(c["quality"]["reasons"])
        return f'<p class="notice">未生成差分四端口响应。{detail}</p>'
    metrics = c["metrics"]
    near_p, near_n, far_p, far_n = map(_e, c["port_order"])
    via = "换层采用低于 1 GHz 的对称 π 型估算，忽略孔间互耦。" if c["provenance"]["via_models"] else ""
    return (
        f"<h4>端到端差分四端口　({near_p}, {near_n}) → ({far_p}, {far_n})</h4>"
        f"<p>最大差模插损 <b>{metrics['max_sdd21_loss_db']:.5g} dB</b>　"
        f"最大 |Sdd11| <b>{metrics['max_sdd11_abs']:.5g}</b>　"
        f"最大 |Scd21| <b>{metrics['max_scd21_abs']:.5g}</b></p>"
        f'<p class="muted">每端口 {c["reference_ohm"]:g} Ω。只在有效平行区段计入耦合，'
        f"其余走线按各自长度级联。焊盘和拐角理想化。{via}</p>"
    )


def _pair_card(r, board, markers):
    s = r["summary"]
    legs = "".join(
        f"<tr><td>{_e(net)}</td><td>{leg['trace_length_mm']:.3f}</td>"
        f"<td>{leg['via_length_mm']:.3f}</td><td>{leg['total_length_mm']:.3f}</td>"
        f"<td>{_optional(leg.get('flight_ps'), 'ps')}</td></tr>"
        for net, leg in s["lengths"].items()
    )
    checks = "　".join(
        f"{_e(k['metric'])} ≤ {k['limit']:g}　{'超限' if k['verdict'] == 'fail' else '满足'}"
        for k in s["skew_checks"]
    )
    rows = "".join(
        f"<tr><td>{_e(w['id'])} · {_e(w['layer'])}"
        + (
            f"<br>CPWG · 两侧各 {w['geometry']['coplanar_gap_mm'][0]:g} mm"
            if w.get("basis") == "grounded_coplanar"
            else ""
        )
        + f"</td><td>{_span(w)}<br>{_span(w['mate'])}</td>"
        f"<td>{w['length_mm']:.3f}</td><td>{w['gap_mm']:.3f}</td><td>{w['z_diff_ohm']:.3f}</td>"
        f"<td>{w['odd_flight_ps']:.3f}</td></tr>"
        for w in s["windows"]
    )
    vias = "".join(
        f"<p>换层孔　{' / '.join(map(_xy, v['centres_mm']))}　中心距 {_optional(v['spacing_mm'], 'mm')}　"
        f"{_reason(v['reasons']) or '配对及回流检查通过'}</p>"
        for v in s["via_pairs"]
    )
    issues = []
    for m in markers:
        location = _span(m) if "start_mm" in m else _xy(m["at_mm"]) if m.get("at_mm") else "—"
        if "mate" in m:
            location += "<br>" + _span(m["mate"])
        layer = _e(m.get("layer") or "—")
        if "reference_layer" in m:
            layer += " → " + _e(m["reference_layer"])
        describe = _pair_circuit_reason if m["kind"] == "route_circuit" else _reason
        issues.append(
            f"<tr><td>{_e(m.get('net', s['net']))} · {layer}</td><td>{location}</td>"
            f"<td>{describe(m.get('reasons') or [m['reason']])}</td></tr>"
        )
    return f"""
<div class="route-grid">{_draw(r, board)}<div><h4>差分对　{_e(s["net"])}</h4>
<table><tr><th>网络</th><th>走线 mm</th><th>孔筒 mm</th><th>总长 mm</th><th>估算飞行时间</th></tr>{legs}</table>
<p>对内失配　<b>{_optional(s["skew_mm"], "mm")}　{_optional(s["skew_ps"], "ps")}</b>　{checks}</p>
<p>耦合长度 {s["coupled_length_mm"]:.3f} mm　·　两线平面总长覆盖率 {s["coverage_fraction"]:.2%}</p>
<p class="muted">耦合区段按奇模估算，其他走线用理想连续参考下的单线截面，孔筒仅计接入层之间的介质传播。未计入弯角、残桩和缺口的附加时延。路径不唯一时仅汇总铜长。</p></div></div>
{_pair_circuit(r.get("circuit"))}<div class="overflow"><table><tr><th>区段 · 层</th><th>两线端点 mm</th><th>长度 mm</th><th>净距 mm</th><th>差分阻抗 Ω</th><th>奇模时延 ps</th></tr>{rows}</table></div>
{vias}{_via_rows(r)}
<details><summary>未耦合、受阻区段和检查标记（{len(issues)}）</summary>
<div class="overflow"><table><tr><th>网络 · 层</th><th>位置 mm</th><th>原因</th></tr>{"".join(issues)}</table></div></details>"""


def _crosstalk(s):
    study = s.get("crosstalk")
    if not study:
        return ""
    rows = "".join(
        f"<tr><td>{_e(p['aggressor']['net'])} · {_e(p['layer'])}</td>"
        f"<td>{_span(p['aggressor'])}<br>{_span(p)}</td><td>{p['length_mm']:.3f}</td>"
        f"<td>{p['gap_mm']:.3f}</td><td>{p['next']['peak_abs']:.3%}</td>"
        f"<td>{p['fext']['peak_abs']:.3%}</td></tr>"
        for p in study["segments"]
    )
    labels = {"next": "NEXT", "fext": "FEXT", "worst": "逐段取较大端"}
    sums = "".join(
        f"<p>{labels[k]}　同相相加 {v['sum_abs']:.3%}　·　RSS {v['rss_abs']:.3%}</p>"
        for k, v in (study["aggregate"] or {}).items()
    )
    excluded = "".join(
        f"<p>{_e(p['aggressor']['net'])} · {_e(p['layer'])}　{_span(p['aggressor'])}　"
        f"{_reason(p['reasons'])}</p>"
        for p in study["excluded"]
    )
    return f"""<h4>多邻线局部串扰初筛</h4>
<div class="overflow"><table><tr><th>干扰网 · 层</th><th>干扰线 / 受害线端点 mm</th><th>长度 mm</th><th>净距 mm</th><th>NEXT</th><th>FEXT</th></tr>{rows}</table></div>
{sums or "<p>没有可汇总的区段。</p>"}
<p class="muted">按两端较大峰值降序。各段独立、无损、四端口匹配，按起点入射，数值为扫频采样峰值与入射波的幅度比。仅汇总已求解段，RSS 先叠加同网各段，再假设各网互不相关。忽略其他平行导体、段间传播和负载反射，无法据此确定引脚电压。</p>
<details><summary>未纳入汇总的区段（{len(study["excluded"])}）</summary>{excluded}</details>"""


def card(index, name, item, board, badge, plot):
    title = f'<article class="route" id="route{index}"><h3>{_e(name)}　{badge(item["status"])}</h3>'
    r = item["result"]
    if not r:
        where = " ".join(_xy(m["at_mm"]) for m in item["markers"] if m.get("at_mm"))
        return title + f"<p>{_reason(item['reasons'])}　{_e(item['detail'] or '')} {where}</p></article>"
    if condition := r.get("thickness_check"):
        title += (
            f'<p class="notice">逐层原值条件估算，板厚残差 {condition["residual_um"]:g} µm。'
            "未缩放介质，不能签核。</p>"
        )
    if r["summary"].get("reference_conditions"):
        title += '<p class="notice">仅检查冲突区以外的局部参考铜，未验证全程回流。</p>'
    if r["scope"] == "differential_route_review":
        return title + _pair_card(r, board, item["markers"]) + "</article>"
    s, g, req = r["summary"], r["topology"], r["specification"]
    pads = "、".join(_e(p["id"]) for p in g["pads"]) or "未找到端点焊盘"
    ws = "".join(
        f"<tr><td>{_e(w['id'])} · {_e(w['layer'])}"
        + (
            f"<br>CPWG · 两侧各 {w['geometry']['coplanar_gap_mm'][0]:g} mm"
            if w.get("basis") == "grounded_coplanar"
            else ""
        )
        + f"</td><td>{w['length_mm']:.3f}</td>"
        f"<td>{w['z0_ohm']:.3f}</td><td>{w['flight_ps']:.3f}</td></tr>"
        for w in s["windows"]
    )
    if ws:
        body = (
            "<table><tr><th>区段 · 层</th><th>长度 mm</th><th>Z₀ Ω</th><th>时延 ps</th></tr>"
            + ws
            + "</table>"
        )
    else:
        body = '<p class="notice">按本次净空、参考面和最小长度条件，没有通过检查的局部区段。</p>'
    topo = _reason(m["reason"] for m in g["issues"])
    projection = (
        f"相邻参考铜投影 {s['projected_reference_mm']:.3f} mm　·　{_pct(s['projected_reference_fraction'])}"
        if s["projected_reference_mm"] is not None
        else "参考铜投影未能完整计算"
    )
    return (
        title
        + f"""
<p class="muted">{_e(s["net"])}　·　{pads}　·　铜箔连通分量 {s["copper_components"]}　·　中心线分量 {s["centreline_components"]}</p>
<div class="route-grid">{_draw(r, board)}<div><p>局部长度 <b>{s["covered_mm"]:.3f} / {s["trace_length_mm"]:.3f} mm</b>　·　{s["coverage_fraction"]:.2%}</p>
<p class="secondary">{projection}</p>
{body}<p class="muted">参考网 {_e(req["reference_net"])}，净空 {req["clearance_mm"]:.4g} mm，最短区段 {req["min_window_mm"] or req["clearance_mm"]:.4g} mm。{req["sweep"]["start_hz"] / 1e6:g}–{req["sweep"]["stop_hz"] / 1e6:g} MHz，{req["reference_ohm"]:g} Ω 端口。</p>
{_circuit(r, plot)}</div></div>
{f'<p class="muted">中心线模型需要复核的连接　{topo}。请结合铜宽和焊盘检查。</p>' if topo else ""}
{_crosstalk(s)}{_via_rows(r)}{_intervals(r)}{_distant(r)}</article>"""
    )
