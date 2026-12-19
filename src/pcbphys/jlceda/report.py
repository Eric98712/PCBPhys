"""Static exclusion report for saved geometry outside the model."""

from __future__ import annotations

from html import escape


def render_html(report):
    if report["format"] == "pcbphys.eye.result/1":
        from ..eye import render_html as eye

        return eye(report)
    if report["format"] == "pcbphys.pdn.result/1":
        from ..pdn.html import render_html as pdn

        return pdn(report)
    if report["format"] != "pcbphys.jlceda.exclusion/1":
        raise ValueError("Unsupported report")
    messages = {
        "reference_gap": "信号线投影下方缺少连续参考铜。",
        "reference_margin": "参考铜未覆盖要求的完整净空范围。",
        "unsupported_object": "存在尚未建模的图元。",
        "ambiguous_plane": "不能从铺铜边界推断实际铜面。",
        "nonrectangular_pair": "电源面和回流面需为完整重合矩形。",
    }
    board = report["board"]
    marker = ""
    for item in report["markers"]:
        xy = item.get("at_mm")
        location = "、".join(f"{v:.7g}" for v in xy) + " mm" if xy else "坐标未确定"
        layer = item["layer"]
        label = "待确认" if layer is None else f"ID {layer}"
        if layer in board["layer_order"]:
            label = f"L{board['layer_order'].index(layer) + 1} (ID {layer})"
        marker += f"<p>所在层　{escape(label)}　·　{location}</p>"
        if item.get("object_id"):
            marker += f"<p>图元　{escape(item['object_id'])}</p>"
    return f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>PCBPhys · 暂不判定</title><style>
body{{margin:7vh auto;padding:0 5%;max-width:700px;font:17px/1.6 'Microsoft YaHei',sans-serif;
color:#163842;background:#f4f7f6;overflow-wrap:anywhere}}
b{{color:#007568}}article{{background:white;border-left:5px solid #a06522;padding:12px 24px;margin:24px 0}}
h1{{font-size:1.55em}}footer{{font-size:14px;color:#526a72}}</style>
<b>PCBPhys　·　嘉立创 EDA 只读评测</b>
<h1>{escape(report["name"])}</h1>
<article><b>暂不判定</b><h2>{messages.get(report["reason"], "几何超出模型适用范围。")}</h2>
<p>{escape(report["detail"])}</p>{marker}<code>{escape(report["reason"])}</code></article>
<p>标记用于定位无法建模的位置，不代表电气指标超标。未计算眼图或阻抗。</p>
<footer>{escape(board["title"])} · 原始 PCB 坐标，Y 轴向上<br>SHA-256　{board["board_sha256"]}</footer>
</html>"""
