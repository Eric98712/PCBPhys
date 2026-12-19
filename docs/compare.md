# 比较两种铜形的电压偏移或耗散功率

## 按最坏取样偏移判断

[`compare-limits`](../src/pcbphys/limits.py) 使用 [`enclose`](enclosure.md) 保存的增广能量矩阵，在相同电流范围内，逐项比较两块板的最大绝对观测电压或 Kelvin 误差。先验证两份报告各自的摘要、协议、代码和矩阵，再计算左右各自的区间。允许复核时追加不同的细化档数。比较的是两种设计各自最坏值的差，不要求在同一个角点达到峰值，也不表示对每个瞬时工况都有优势。

~~~powershell
$a = "artifacts/bounds/c0_width_1.json"
$b = "artifacts/bounds/c0_width_3.json"
$box = "examples/ranges/return_coupon.range"
pcbphys compare-limits $a $b $box --margin-v 1e-6
pcbphys compare-limits $a $b $box --margin-v 5e-6
~~~

在 C0 的 35 µm 正面铜与理想焊盘条件下，左为 1 mm，右为 3 mm。左减右的远端最坏绝对电压差约为 [349.14, 358.84] µV，附近约为 [−3.63, +3.63] µV。两个决策都沿用下文差值区间和等效带的判据，门槛以 V 输入。

| 预定门槛 | 远端 | 附近 | 整体状态 |
|---|---|---|---|
| [1 µV](../artifacts/bounds/compare_1uv.json) | `right_lower` | `abstain` | 弃权，退出 3 |
| [5 µV](../artifacts/bounds/compare_5uv.json) | `right_lower` | `equivalent` | 完成，退出 0 |

门槛应由任务在比较前确定。上述两组演示同一对结果在不同分辨要求下的解释。两者的附近最坏偏移上界都低于示例 10 µV 预算。能否满足预算与能否区分布局要分别读取。`compare_voltage(left, right, spec, margin_v=...)` 返回每个目标的 `decision`、`left_budget`、`right_budget` 和区间。若层厚、接触模式、器件参数或代码版本改变，返回弃权及相应原因。范围和工艺的交互见[匹配情景](return-sweep.md)。

## 在单一工况下比较平面端口功率

[比较工具](../src/pcbphys/compare.py) · [上下界计算](../src/pcbphys/bounds.py) · [测试用例](../tests/test_compare.py)

这个工具回答一个限定问题。在相同的等温薄片模型、相同的端口位置和电流下，改变铜形能否让总耗散降低超过预先声明的工程差异？

`compare_power` 只读取普通 `solve` 报告中的 `potential_stream_p1` 变分上下界，限于单一连通铜面，端子均为理想等势边或均匀注流边。各条边界环上的净注入电流必须平衡。带过孔、集中电阻、面积电极等模型需要另用 `enclose` 计算功率区间，本比较器会弃权。点探针和高阻面积探针的读数不进入总功率排序。此处只比较给定模型下的端口功率，不能据此判定实板精度、温升、采样准确度或电磁兼容性。

## 复现一次比较

从项目根目录运行，先生成同一协议下的两份求解报告。示例铜形见[四种参考试片](reference.md)。左侧为直条，右侧为中央缩颈。两者取材于同一组名义参数，由两端整条边上的理想电极注入和回收 1 A 电流。

```powershell
$env:PYTHONPATH = "src"
$python = ".\.venv\Scripts\python.exe"
@'
import json
from pathlib import Path
from benchmarks.compare import fixture_job
from pcbphys.evaluate import solve

folder = Path("artifacts/compare")
folder.mkdir(parents=True, exist_ok=True)
for name in ("strip", "constriction"):
    report = solve(fixture_job(name, 0.4, 2)).report
    (folder / f"{name}.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
'@ | & $python -

& $python -m pcbphys.compare artifacts/compare/strip.json artifacts/compare/constriction.json --case drive --margin-w 1e-5
```

也可直接调用 `from pcbphys.compare import compare_power`，将两份报告字典交给 `compare_power(left, right, case_id="drive", margin_w=1e-5)`。阈值以瓦为单位，要求非负且有限。应根据工程任务事先选择阈值。

以本示例的两档网格为例，左侧功率为约 1.641905 mW，右侧的上下界约为 3.713183 和 3.741682 mW。左减右的差值区间约为 [−2.099777, −2.071278] mW。采用 0.010 mW 的阈值时，整个区间都小于 −0.010 mW，判为 `left_lower`。将阈值换成 2.080 mW 后，区间跨过 −2.080 mW，输出 `abstain`。这两个阈值只用于演示判定逻辑。

## 判据和返回值

设两边的模型功率区间分别为 $[L_A,U_A]$ 和 $[L_B,U_B]$，差值区间取 $[d_-,d_+]=[L_A-U_B,U_A-L_B]$，工程差异取 $m$。比较方向固定为左减右。

| 条件 | `decision` | 含义 |
|---|---|---|
| $d_+ < -m$ | `left_lower` | 左侧耗散更低，差异超过门槛 |
| $d_- > m$ | `right_lower` | 右侧耗散更低，差异超过门槛 |
| $d_- \ge -m$ 且 $d_+ \le m$ | `equivalent` | 对本工况和本门槛，整个差值区间都在等效带内 |
| 其余 | `abstain` | 差值暂时无法区分，或输入不适合比较 |

输出的 `left_power_interval_w`、`right_power_interval_w` 和 `difference_interval_w` 都以 W 表示。输出还保留两份报告的摘要、工况名和门槛。可以比较时回显电流向量、协议和代码摘要。若求解器已弃权、上下界缺失、协议或代码不一致，则不计算差值，三项区间均为 `null`，原因见 `reasons`。

- 退出码 0 对应明确判定，含工程等效。退出码 3 表示弃权。两者均在标准输出返回 JSON。
- 退出码 2 表示输入错误，例如摘要失配、工况缺失或重复、工况电流与协议不符、已存边界值无法由矩阵复算。Python 接口对无效报告抛出异常。
- 协议摘要包括材料、层叠、接触、探针、端口、全部登记工况和求解设置。只有铜面几何与任务名称允许变化。两份报告需使用同一代码摘要。摘要可发现意外修改，无法证明报告发布者身份。

变分区间来自电势与流函数两个离散空间，数学界限依赖连续模型、可容许场与精确算术。求解器采用浮点数和舍入余量，未做严格的区间算术证明。铜厚、方阻、接触和制造公差等模型外不确定性均未纳入。跨工况使用时应逐一保存判定及弃权结果，遇到方向反转时应报告反转工况。
