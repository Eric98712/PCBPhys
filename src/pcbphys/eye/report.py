"""Offline eye plots. All coordinates come from the evaluated report."""

from __future__ import annotations

import json
from html import escape

import numpy as np

from ..contract import digest


def result_schema() -> dict:
    number = {"type": "number"}
    nullable = {"type": ["number", "null"]}
    metrics = {
        "height_v": {"type": "number", "minimum": 0},
        "signed_height_v": number,
        "min_high_v": number,
        "max_low_v": number,
        "min_high_bit": {"type": "integer", "minimum": 0, "maximum": 126},
        "max_low_bit": {"type": "integer", "minimum": 0, "maximum": 126},
        "sample_margin_v": number,
        "bits_outside_decision_at_sample": {"type": "integer", "minimum": 0, "maximum": 127},
        "left_ui": nullable,
        "right_ui": nullable,
        "width_ui": {"type": "number", "minimum": 0, "maximum": 1},
        "width_ps": {"type": "number", "minimum": 0},
    }
    fields = {
        "format": {"const": "pcbphys.eye.result/1"},
        "name": {"type": "string"},
        "status": {"enum": ["ok", "abstain"]},
        "verdict": {"enum": ["pass", "fail", "inconclusive", "not_evaluated"]},
        "mode": {"enum": ["single_ended", "differential"]},
        "reference_impedance_ohm": {"type": "number", "exclusiveMinimum": 0},
        "hardware_validation": {"const": "not_established"},
        "specification": {"type": "object"},
        "geometry": {"type": "object"},
        "assumptions": {"type": "array", "items": {"type": "string"}},
        "provenance": {"type": "object", "required": ["input_sha256", "code_sha256"]},
        "metrics": {"type": ["object", "null"], "required": list(metrics), "properties": metrics},
        "metric_changes": {"type": ["object", "null"]},
        "quality": {"type": "object", "required": ["passed", "reasons"]},
        "observation": {"type": ["object", "null"]},
        "sections": {"type": "array", "items": {"type": "object"}},
        "markers": {"type": "array", "items": {"type": "object", "required": ["kind"]}},
        "checks": {"type": "array", "items": {"type": "object", "required": ["verdict", "metric"]}},
        "eye": {
            "type": ["object", "null"],
            "required": ["bits", "samples_per_ui", "waveform_v", "ui_ps", "advance_ps"],
            "properties": {
                "bits": {"type": "array", "minItems": 127, "maxItems": 127, "items": {"enum": [0, 1]}},
                "samples_per_ui": {"type": "integer", "minimum": 64, "maximum": 4096},
                "waveform_v": {"type": ["array", "null"], "items": number},
            },
        },
        "result_sha256": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
    }
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "title": "PCBPhys periodic matched-channel eye result",
        "type": "object",
        "required": list(fields),
        "properties": {**fields, "board": {"type": "object"}},
        "additionalProperties": False,
        "if": {"properties": {"status": {"const": "ok"}}},
        "then": {
            "properties": {
                "metrics": {"type": "object"},
                "eye": {"type": "object"},
                "quality": {"properties": {"passed": {"const": True}}},
            }
        },
        "else": {
            "properties": {
                "metrics": {"type": "null"},
                "eye": {"type": "null"},
                "verdict": {"const": "inconclusive"},
                "quality": {"properties": {"passed": {"const": False}}},
            }
        },
    }


_CSS = """
:root{color-scheme:light;--ink:#112a3d;--muted:#526a78;--line:#d5e1e6;--paper:#fff;--teal:#006859}
*{box-sizing:border-box}body{margin:0;background:#eef3f4;color:var(--ink);
font:15px/1.55 system-ui,"Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1160px;margin:0 auto;padding:32px 28px 44px}
header,.bar,.legend{display:flex;align-items:center;justify-content:space-between;gap:12px;flex-wrap:wrap}
.brand,.badge,th,.eyebrow{font-size:.84rem;font-weight:680;letter-spacing:.04em}
.brand{color:var(--teal)}.badge{padding:5px 12px;border-radius:6px;background:#dce7eb;color:#39576a}
.pass{color:#00644e;background:#d0f1df}.fail{color:#9b2921;background:#ffe6dd}
.inconclusive{color:#814000;background:#ffefcd}h1{font-size:clamp(1.55rem,3vw,2.25rem);
line-height:1.3;letter-spacing:-.025em;margin:.6em 0 .18em;overflow-wrap:anywhere}
h2{font-size:1.18rem;margin:0 0 .5em}p{margin:.4em 0}.muted,small{color:var(--muted)}
.grid{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:12px;margin:20px 0 14px}
.card,section,details{background:var(--paper);border:1px solid var(--line);border-radius:12px}
.card{padding:14px 18px}.card b{font-size:clamp(1.14rem,2.6vw,1.72rem);font-weight:620;
display:block;letter-spacing:-.03em}.card span{font-weight:550}
section,details{margin:14px 0;padding:20px 22px}svg{display:block;width:100%;height:auto}
.legend{font-size:.85rem;justify-content:flex-start;gap:18px;margin:4px 0 12px}
.dot{width:10px;height:10px;display:inline-block;border-radius:50%;margin-right:6px}
.chart{border-radius:10px;overflow:hidden;background:#0b2131}
.table{overflow:auto;max-width:100%}table{border-collapse:collapse;width:100%;white-space:nowrap}
th,td{text-align:left;border-bottom:1px solid var(--line);padding:9px 12px 9px 0}
th{color:var(--muted)}td .badge{font-size:13px}pre,code{font:13px/1.65 Consolas,monospace;
white-space:pre-wrap;overflow-wrap:anywhere}summary{cursor:pointer;font-weight:650}
li{margin:.5em 0;overflow-wrap:anywhere}.small{font-size:.86rem}footer{padding-top:8px;color:var(--muted)}
@media(max-width:640px){main{padding:18px 12px}section,details{padding:13px 12px}
.grid{grid-template-columns:repeat(2,minmax(0,1fr));gap:8px}.card{padding:10px 12px}
.legend{gap:10px}.chart svg text{font-size:22px}.chart svg text.ytick{font-size:18px}
.chart polyline{stroke-width:2}.table table,.table tbody{display:block}
.table thead{display:none}.table tr{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));
border-top:1px solid var(--line);padding:4px 0;row-gap:4px}
.table td{display:block;font-size:13px;padding:2px 0;border:0;white-space:normal;overflow-wrap:anywhere}
.table td:before{display:block;content:attr(data-label);font-size:12px;color:var(--muted)}
.table td .badge{display:inline-block;padding:2px 6px;font-size:12px}}
@media print{body{background:white}section,.grid{break-inside:avoid}main{padding:0}
.chart{print-color-adjust:exact;-webkit-print-color-adjust:exact}}
"""
_VERDICT = {
    "pass": "满足限值",
    "fail": "超出限值",
    "inconclusive": "待复核",
    "not_evaluated": "未设限值",
}
_LABEL = {"height_v": "眼高 (V)", "width_ui": "眼宽 (UI)", "impedance_error_ohm": "阻抗偏差 (Ω)"}
_REASON = {
    "reference_gap": "参考面存在缺口，无法按连续参考面模型计算。",
    "reference_margin": "有效参考面未覆盖所需净空。",
    "outside_dielectric_model_band": "眼图谐波超出材料损耗模型上限。",
    "transverse_size_exceeds_quasi_tem_screen": "最高频率下横截面尺寸超过介质内波长的 1/10。",
    "sampling_budget": "当前边沿需要的采样密度超过 4096 点/UI。",
    "no_ac_harmonics": "激励带宽低于 PRBS7 的基频，无法重建眼图。",
    "board_changed": "提取几何时检测到板文件变化，请待保存完成后重新评测。",
    "native_resource": "原生求解器无法分配所需的计算内存。",
    "insufficient_reference_clearance": "已声明的参考平面净空不足 5 倍介质厚度。",
    "extent_s_change": "缩小横截面求解区域后，散射参数变化过大。",
    "mesh_s_change": "改变横截面网格后，散射参数变化过大。",
}


def _badge(verdict: str) -> str:
    return f'<span class="badge {verdict}">{_VERDICT[verdict]}</span>'


def _eye_plot(eye: dict, metrics: dict) -> str:
    if eye["waveform_v"] is None:
        return '<p class="muted">此结果只含指标，重新启用波形输出可查看眼图。</p>'
    v = np.asarray(eye["waveform_v"], dtype=float)
    bits = eye["bits"]
    n = eye["samples_per_ui"]
    if len(bits) != 127 or v.shape != (len(bits) * n,) or not np.isfinite(v).all():
        raise ValueError("Expected a finite, complete PRBS7 period")
    lo_x, hi_x, center, top, bottom = 87, 967, 527, 46, 414
    vmax = max(float(np.max(np.abs(v))) * 1.12, 0.55 * eye["incident_swing_v"])
    middle = (top + bottom) / 2
    yscale = (bottom - top) / (2 * vmax)
    out = [
        (
            '<svg role="img" aria-label="PRBS7 双 UI 眼图" viewBox="0 0 1000 482" '
            'xmlns="http://www.w3.org/2000/svg" font-size="15" fill="#c1d7e0">'
        ),
        '<rect width="1000" height="482" fill="#0b2131"/>',
        '<text x="18" y="26">电压 / V</text>',
        '<text x="957" y="26" text-anchor="end">127 位周期 · 叠加 127 条轨迹</text>',
    ]
    for i in range(-4, 5):
        x = center + 110 * i
        stroke = "#5f7985" if i % 2 == 0 else "#274656"
        out.append(f'<path d="M{x} {top}V{bottom}" stroke="{stroke}" stroke-dasharray="4 5"/>')
        if i % 2 == 0:
            out.append(f'<text x="{x}" y="438" text-anchor="middle">{i / 4:g}</text>')
    for num in range(-2, 3):
        voltage = num * vmax / 2
        y = middle - voltage * yscale
        color = "#7b9cac" if num == 0 else "#274656"
        out.append(f'<path d="M{lo_x} {y:g}H{hi_x}" stroke="{color}"/>')
        out.append(
            f'<text class="ytick" x="{lo_x - 12}" y="{y + 5:g}" text-anchor="end">{voltage:.3g}</text>'
        )
    out.append('<text x="527" y="467" text-anchor="middle">相对标称采样中心的时间 / UI</text>')
    # Each trace spans one UI either side of the nominal centre. Include the
    # wraparound endpoint. Keep >=16 samples per rise in the rendered plot.
    per_rise = eye["edge_10_90_ps"] / eye["dt_ps"]
    step = max(1, min(n // 256, int(per_rise / 16)))
    k = np.unique(np.r_[np.arange(-n, n, step), 0, n])
    xpos = [f"{center + i * 440 / n:.2f}" for i in k]
    out.append('<g fill="none" stroke-width="1.35" stroke-linejoin="round" stroke-opacity=".31">')
    for i, bit in enumerate(bits):
        values = v[(i * n + n // 2 + k) % len(v)]
        points = " ".join(f"{x},{y:.2f}" for x, y in zip(xpos, middle - values * yscale, strict=True))
        color = "#50e2c5" if bit else "#64afff"
        out.append(f'<polyline points="{points}" stroke="{color}"/>')
    out.append('</g><g stroke="#ffca67" stroke-width="2.3">')
    if metrics["height_v"] > 0:
        y1, y2 = (middle - metrics[k] * yscale for k in ("min_high_v", "max_low_v"))
        out.append(f'<path d="M527 {y1:g}V{y2:g}M520 {y1:g}h14M520 {y2:g}h14"/>')
    if metrics["width_ui"] > 0:
        x1, x2 = (center + 440 * metrics[k] for k in ("left_ui", "right_ui"))
        out.append(
            f'<path d="M{x1:g} {middle:g}H{x2:g}M{x1:g} {middle - 7:g}v14M{x2:g} {middle - 7:g}v14"/>'
        )
    out.append("</g></svg>")
    return "".join(out)


def _point(point: list) -> str:
    return "(" + ", ".join(f"{a:.6f}".rstrip("0").rstrip(".") for a in point) + ") mm"


def _position_plot(report: dict) -> str:
    """Equal x/y scale for the source centre lines, with no inferred board geometry."""
    geo = report["geometry"]
    rows = geo.get("slices")
    if not rows:
        return ""
    markers = report["markers"]
    errors = {m["section"] for m in markers if m["kind"] == "section_impedance"}
    receiver = any(m["kind"] == "receiver_observation" for m in markers)
    excluded = [m["at_mm"] for m in markers if m["kind"] == "model_exclusion"]
    points = [line[k] for row in rows for line in row for k in ("start_mm", "end_mm")]
    xs, ys = zip(*(points + excluded), strict=True)
    x0, y0 = min(xs), min(ys)
    dx, dy = max(xs) - x0, max(ys) - y0
    height = min(280.0, max(64.0, 872 * dy / max(1e-9, dx)))
    scale = min(872 / max(1e-9, dx), height / max(1e-9, dy))
    upwards = geo.get("y_axis") == "up"

    def project(p: list):
        x = 500 + ((p[0] - x0) - dx / 2) * scale
        y = 20 + height / 2 + (-1 if upwards else 1) * ((p[1] - y0) - dy / 2) * scale
        return x, y

    out = [
        (
            '<svg role="img" aria-label="走线中心线与观测位置" '
            f'viewBox="0 0 1000 {height + 40:.2f}" xmlns="http://www.w3.org/2000/svg">'
        ),
        '<rect width="100%" height="100%" rx="9" fill="#eaf2f4"/>',
    ]
    for i, row in enumerate(rows):
        for line in row:
            x1, y1 = project(line["start_mm"])
            x2, y2 = project(line["end_mm"])
            color = "#c54330" if i in errors else "#537589"
            out.append(
                f'<line x1="{x1:.4f}" y1="{y1:.4f}" x2="{x2:.4f}" y2="{y2:.4f}" '
                f'stroke="{color}" stroke-width="4" data-section="{i}"/>'
            )
    for start, end in zip(rows[0], rows[-1], strict=True):
        x1, y1 = project(start["start_mm"])
        x2, y2 = project(end["end_mm"])
        rx_color = "#c54330" if receiver else "#036856"
        out.append(
            f'<rect x="{x1 - 4.5:.4f}" y="{y1 - 4.5:.4f}" width="9" height="9" fill="#185484"/>'
            f'<circle cx="{x2:.4f}" cy="{y2:.4f}" r="5" fill="{rx_color}"/>'
        )
    for point in excluded:
        x, y = project(point)
        out.append(
            f'<circle cx="{x:.4f}" cy="{y:.4f}" r="9" fill="none" stroke="#bb6100" stroke-width="4"/>'
        )
    names = escape(" / ".join(geo.get("net_names", [])))
    layer = escape(geo.get("signal_layer") or "图层未确定")
    legend = "蓝方块为激励端，圆点为远端，红色表示超限" if not excluded else "橙色圈表示拒算位置"
    out.append(
        f'</svg><p class="small muted">{layer} · {names} · Y 轴向{"上" if upwards else "下"} · '
        f"仅显示走线中心线。{legend}。</p>"
    )
    return "".join(out)


def _markers(report: dict) -> str:
    if not report["markers"]:
        return '<p class="muted">没有已确认超标的位置标记。</p>'
    items = []
    for m in report["markers"]:
        if m["kind"] == "model_exclusion":
            label = "模型适用范围之外"
            desc = " · ".join((m["layer"] or "图层未确定", _point(m["at_mm"]), m["reason"]))
        else:
            if m["kind"] == "receiver_observation":
                label = "远端观测口 · " + "、".join(_LABEL[k] for k in m["metrics"])
            else:
                label = f"第 {m['section'] + 1} 段 · 标称阻抗 {m['nominal_impedance_ohm']:.3f} Ω"
            traces = []
            for loc in m["locations"]:
                coords = (
                    _point(loc["at_mm"])
                    if "at_mm" in loc
                    else (_point(loc["start_mm"]) + " → " + _point(loc["end_mm"]))
                )
                traces.append(f"{loc['layer']} · {loc['net']} · {coords} · {loc['uuid'] or '无图元 ID'}")
            desc = " / ".join(traces) or f"距起点 {m['offset_mm']:.4g} mm，未提供板上坐标"
        items.append(f"<li><strong>{escape(label)}</strong><br>{escape(desc)}</li>")
    return "<ul>" + "".join(items) + "</ul>"


def _checks(report: dict) -> str:
    if not report["checks"]:
        return '<p class="muted">任务未声明限值，仅报告模型输出。</p>'
    out = [
        (
            '<div class="table"><table><thead><tr><th>位置</th><th>指标</th><th>求解值</th>'
            "<th>任务限值</th><th>数值变化量</th><th>结论</th></tr></thead><tbody>"
        )
    ]
    for item in report["checks"]:
        where = "远端" if item["section"] is None else f"第 {item['section'] + 1} 段"
        out.append(
            f'<tr><td data-label="位置">{where}</td><td data-label="指标">{_LABEL[item["metric"]]}</td>'
            f'<td data-label="求解值">{item["value"]:.6g}</td>'
            f'<td data-label="任务限值">{escape(item["relation"])} {item["limit"]:.6g}</td>'
            f'<td data-label="数值变化量">{item["change"]:.3g}</td>'
            f'<td data-label="结论">{_badge(item["verdict"])}</td></tr>'
        )
    return "".join(out) + "</tbody></table></div>"


def _accepted(report: dict) -> str:
    eye, m = report["eye"], report["metrics"]
    cards = (
        ("中心眼高", f"{m['height_v']:.5g} V", f"有符号间隔 {m['signed_height_v']:.5g} V"),
        ("零阈值眼宽", f"{m['width_ui']:.5g} UI", f"{m['width_ps']:.5g} ps"),
        (
            "采样余量",
            f"{m['sample_margin_v']:.5g} V",
            f"{m['bits_outside_decision_at_sample']} 位触及或越过阈值",
        ),
        ("标称飞行时间", f"{eye['advance_ps']:.5g} ps", f"每 UI 采样 {eye['samples_per_ui']} 点"),
    )
    box = "".join(
        f'<div class="card"><span>{name}</span><b>{value}</b><small>{detail}</small></div>'
        for name, value, detail in cards
    )
    return f"""
    <div class="grid">{box}</div>
    <section><div class="bar"><h2>双 UI 接收眼图</h2><span class="muted">1 UI = {eye["ui_ps"]:.6g} ps</span></div>
    <div class="legend"><span><i class="dot" style="background:#0d927a"></i>中心位 1</span>
    <span><i class="dot" style="background:#367ec7"></i>中心位 0</span>
    <span><i class="dot" style="background:#cc8409"></i>眼高和眼宽</span></div>
    <div class="chart">{_eye_plot(eye, m)}</div>
    <p class="small muted">按标称飞行时间对齐，固定时钟。眼高取中心处最低高电平与最高低电平之差，
    眼宽取所有位在 0 V 阈值下共同满足判决的中心连续区间，限定在本 UI 内。</p></section>
    <section><h2>任务限值</h2>{_checks(report)}
    <p class="muted small">数值变化量来自网格、求解范围、频带与采样密度复算。限值落在变化区间内时标记为待复核。</p>
    </section>"""


def _abstained(report: dict) -> str:
    q = report["quality"]
    reasons = "".join(
        f"<li>{escape(_REASON.get(r, r))} <code>{escape(r)}</code></li>" for r in q["reasons"]
    )
    return (
        "<section><h2>未生成眼图</h2><p>几何或数值条件不满足模型要求，未作达标判断。</p>"
        f"<ul>{reasons}</ul><p>{escape(q.get('detail', ''))}</p></section>"
    )


def render_html(report: dict) -> str:
    """Render both accepted and abstained results. No script or external assets."""
    if report.get("format") != "pcbphys.eye.result/1":
        raise ValueError("Expected pcbphys.eye.result/1")
    if report.get("result_sha256") != digest({k: v for k, v in report.items() if k != "result_sha256"}):
        raise ValueError("Report digest mismatch")
    job = report["specification"]
    mode = "差分奇模" if report["mode"] == "differential" else "单端"
    edge = job["channel"]["edge"]
    name = escape(report["name"])
    accepted = report["status"] == "ok"
    badge = _badge(report["verdict"]) if accepted else '<span class="badge inconclusive">拒算</span>'
    detail = escape(
        json.dumps(
            {
                "quality": report["quality"],
                "geometry": report["geometry"],
                **({"board": report["board"]} if "board" in report else {}),
                "provenance": report["provenance"],
                "result_sha256": report["result_sha256"],
            },
            indent=2,
            ensure_ascii=False,
            allow_nan=False,
            sort_keys=True,
        )
    )
    return f"""<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
    <meta name="viewport" content="width=device-width,initial-scale=1">
    <meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
    <title>{name} · PCBPhys</title><style>{_CSS}</style></head><body><main>
    <header><span class="brand">PCBPhys　/　无源通道眼图</span>{badge}</header>
    <h1>{name}</h1><p class="muted">{mode} · PRBS7 NRZ · {job["bitrate_bps"] / 1e9:.6g} Gb/s ·
    {edge["incident_v"]:.6g} Vpp 入射 · 10–90% 上升时间 {edge["rise_ps"]:.6g} ps ·
    匹配阻抗 {report["reference_impedance_ohm"]:.6g} Ω</p>
    {_accepted(report) if accepted else _abstained(report)}
    <section><h2>位置标记</h2>{_position_plot(report)}{_markers(report)}
    <p class="muted small">远端标记仅表示观测位置。线段标记来自局部标称阻抗检查，两者不构成因果判断。原始板文件保持不变。</p>
    </section><details><summary>数值复核与几何来源</summary><pre>{detail}</pre></details>
    <footer class="small">固定激励、周期稳态、理想匹配的准 TEM 通道模型。未计入收发器、时钟恢复、噪声、随机抖动和均衡。
    结果仅供工程比较，不能推导误码率或协议合规结论。</footer></main></body></html>"""
