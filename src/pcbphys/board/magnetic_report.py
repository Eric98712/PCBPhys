"""Offline port tables. A measured voltage or closed loop is never implied."""

from html import escape


def _matrix(names, values, changes, resolved):
    headers = "".join(f"<th>{escape(name)}</th>" for name in names)
    parts = [f"<table><tr><th>nH</th>{headers}</tr>"]
    for i, name in enumerate(names):
        parts.append(f"<tr><th>{escape(name)}</th>")
        for j in range(len(names)):
            x, delta = values[i][j], changes[i][j]
            color = "#e0f2ed" if i == j else "#f3f7fa"
            sign = "" if resolved[i][j] else " · 符号未定"
            parts.append(
                f'<td style="background:{color}"><b>{x:.6g}</b><br>'
                f"<small>Δ {delta:.3g}{sign}</small></td>"
            )
        parts.append("</tr>")
    return "".join(parts) + "</table>"


def diagnostics(raw):
    q = raw.get("quality", {})
    if not q.get("grid"):
        return ""
    grid = q["grid"]
    parts = [
        (
            f'<p class="note">磁场网格 {grid["cell_mm"]:.5g} mm · '
            f"{grid['shape_yx'][1]} × {grid['shape_yx'][0]} · "
            f"最大片电流平方积分损失 {max(q['mode_projection_loss'] + q['port_projection_loss']):.2%}</p>"
        )
    ]
    if "initial_cell_mm" in grid:
        parts.append(
            f'<p class="note">初始磁场网格 {grid["initial_cell_mm"]:.5g} mm，已自动加密一次。</p>'
        )
    if not q["passed"]:
        parts.append('<p class="note">未通过数值检查，下表只展示加密前后的变化量。</p>')
        for row in q["worst"]:
            if row["change_nh"] > row["limit_nh"]:
                parts.append(
                    f"<p>{escape(' / '.join(row['pair']))} · Δ {row['change_nh']:.4g} nH，允许 {row['limit_nh']:.4g} nH</p>"
                )
    parts.append(
        "<details><summary>各项数值变化</summary><table><tr><th>加密项</th><th>端口矩阵最大变化</th></tr>"
    )
    for key, title in [
        ("dc_mesh", "直流电流分布"),
        ("cell", "平面网格"),
        ("barrel", "孔筒角向积分"),
        ("interpolation", "稀疏网格近区半径"),
    ]:
        delta = max(abs(x) for row in q["deltas_nh"][key] for x in row)
        parts.append(f"<tr><td>{title}</td><td>{delta:.4g} nH</td></tr>")
    return "".join(parts) + "</table></details>"


def card(raw, mapping):
    q, modes = raw["quality"], raw["mode_matrix"]
    parts = [
        (
            '<p class="note">低频 · 直流电流分布固定。仅含板上铜和孔筒，未计器件、焊点和外部闭合路径。'
            "下表不能直接预测开关尖峰。</p>"
        ),
        "<table><tr><th>端口</th><th>注入 → 流出</th><th>直流电阻</th></tr>",
    ]
    for i, port in enumerate(raw["ports"]):
        a, b = (mapping["terminals"][port[key]] for key in ("positive", "negative"))
        label = f"{escape(a['object_id'])} → {escape(b['object_id'])}"
        r = raw["dc_resistance_ohm"][i][i] * 1000
        parts.append(f"<tr><td>{escape(port['id'])}</td><td>{label}</td><td>{r:.5g} mΩ</td></tr>")
    parts.append("</table><p>端口部分电感与互感</p>")
    parts.append(
        _matrix(raw["port_order"], raw["partial_nh"], q["port_change_nh"], raw["sign_resolved"])
    )
    parts.append(
        '<p class="note">对角线为部分自感，其余为有方向的互感。Δ 为各项数值变化绝对值之和。</p>'
    )
    if raw["mode_order"] != raw["port_order"] or any(
        weights != {name: 1} for name, weights in raw["modes_a_per_a"].items()
    ):
        parts.append(
            "<p>指定电流组合</p><table><tr><th>组合</th><th>端口系数 A/A</th><th>板上贡献</th></tr>"
        )
        for i, name in enumerate(raw["mode_order"]):
            weights = raw["modes_a_per_a"][name]
            terms = " ".join(f"{w:+.5g} × {escape(p)}" for p, w in weights.items() if w)
            parts.append(
                f"<tr><td>{escape(name)}</td><td>{terms}<br>"
                f"<small>自项 {modes['self_sum_nh'][i]:.5g} nH · 互项 {modes['mutual_sum_nh'][i]:+.5g} nH</small>"
                f"</td><td><b>{modes['partial_nh'][i][i]:.6g} nH</b>"
                f"<br><small>Δ {modes['change_nh'][i][i]:.3g} nH</small></td></tr>"
            )
        parts.append("</table><details><summary>查看组合之间的互感</summary>")
        parts.append(
            _matrix(raw["mode_order"], modes["partial_nh"], modes["change_nh"], modes["sign_resolved"])
        )
        parts.append("</details>")
    parts.append(diagnostics(raw))
    return "".join(parts)
