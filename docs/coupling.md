# 两条走线的耦合评测

[离线实验台](../artifacts/coupling/index.html) · [输入规范](coupling.task.schema.json) · [完整结果规范](coupling.result.schema.json) · [混合评测接口](stream.md) · [数值复核和适用范围](coupling-validation.md)

**只知道走线和材料，就先算互容与互感。** 还知道要比较的频带和端口条件时，可以继续算四端口响应。若受扰线连着具体的 ADC，仅凭这些数值无法确定它的采样误差。

## 从解压目录试跑

[安装说明](release.md)列出了依赖和环境。下面几行分别演示无端接计算、四端口文件导出和常驻评测。输出的 `.s4p` 必须使用新文件名。

~~~powershell
python -m pip install .
python -m pcbphys coupling examples/coupling/intrinsic.json -o run/geometry.json
python -m pcbphys coupling examples/coupling/partial-4.json -o run/staggered.json --touchstone run/staggered.s4p
python -m pcbphys.stream --root examples --input examples/coupling/tasks.jsonl --stats
~~~

最后一行的退出码为 **3**。[十条任务](../examples/coupling/tasks.jsonl)中 8 条有数值，2 条因参考面开槽而停止评分。[逐行返回](../artifacts/coupling/evaluations.jsonl)与完整结果共用 `metrics`、`intervals` 和 `quality`。省略 `--input` 即可保持进程打开，在标准输入逐行写入 UTF-8 JSON，每条响应都会立即刷新。

| 手里的信息 | 可以提交的任务 | 先读哪些结果 |
|---|---|---|
| 线宽、边缘净距、平行长度、叠层 | [显式截面](../examples/coupling/intrinsic.json) | `integrated_cm_pf`、`integrated_lm_nh`、`max_k_c`、`max_k_l` |
| 多段并行，不同区间离开又靠近 | [两段耦合](../examples/coupling/separated.json) | `intervals` 里的位置、单位长度互项和相位贡献 |
| 已有 KiCad 板，两个同层平直网络 | [错位双线](../examples/coupling/partial-4.json)、[变宽双线](../examples/coupling/stepped-4.json)、[六层内层](../examples/coupling/inner-6.json) | `context`、两条路径长度、坐标与原走线 UUID |
| 只想评估复杂板中一小段 | [局部窗口工具](native-windows.md) | 固定窗口或被裁剪的起止位置，保留原生几何记录 |
| 需要检查同一端接假设下的串扰 | 同时给 `reference_ohm` 和 `sweep` | `next`、`fext` 的 `peak_abs`、`frequency_hz`、`sensitivity_abs` |
| 想知道改版是否稳定改善 | [两版的输入](../examples/coupling/ranking/)与 `pcbphys.feedback` | 先读 `status`。无总体结论时查 `quality.reasons` 和 `scenarios` |
| 让 AI 连续向同一个基准提议改线 | [固定负载或指标](candidates.md)，用 `pcbphys.feedback.stream` | 每行只发分段或板文件名。先看 `status` 和 `candidate_evaluated`，再查方向与变化量 |
| 接收端只知道电容范围，甚至只知道无源 | [端接假设](../examples/coupling/loads/)与 [`pcbphys.loads`](loads.md) | 正弦电压比、可能的最坏负载、同一负载下的方向与反例 |
| 已有外部四端口文件，想检查预测 | 两份预测和[端口映射清单](s4p.md)，用 `pcbphys.s4p` 核对 | 复数差、峰值差与方向。即使 `status=ok`，仍要读 `metrics.comparison` 是否相反 |

## 给 AI 的最小调用

这个例子在一个进程里改变两次净距，不需要板文件、器件参数或外部仿真软件。预热后，单独改变长度可复用同一截面的场解。

~~~python
from pcbphys.stream import Evaluator

engine = Evaluator(cache_size=0)
for gap in (0.27, 0.67):
    task = {
        "format": "pcbphys.coupling/1",
        "name": "two-traces",
        "stackup": {"kind": "microstrip", "height_mm": 0.2, "thickness_mm": 0.035, "er": 4.2},
        "sections": [{"kind": "pair", "length_mm": 12, "gap_mm": gap, "widths_mm": [0.4, 0.24]}],
    }
    r = engine.evaluate({"id": f"gap-{gap}", "task": task})
    if r["status"] == "ok":
        m = r["metrics"]
        print(gap, m["integrated_cm_pf"], m["integrated_lm_nh"])
    elif r["status"] == "abstain":
        print(r["quality"]["reasons"], r["quality"]["coordinates_mm"])
    else:
        print(r)
~~~

这里分别得到约 0.09047 和 0.01944 pF，0.59934 和 0.22086 nH。两份结果中的 `next`、`fext` 都是 `null`。若要计算网络，请在任务上同时增加以下两项。

~~~json
{
  "reference_ohm": 50,
  "sweep": {"start_hz": 0, "stop_hz": 2000000000, "points": 161}
}
~~~

这是四个相等的实参考阻抗，波从端口 1 入射，其余端口匹配。输入端口顺序为近端线 1、近端线 2、远端线 1、远端线 2。`next` 取 $|S_{21}|$，`fext` 取 $|S_{41}|$。`peak_abs=0.08225` 表示幅值约为入射波的 8.225%，量纲为 1。它随频带和端接变化。没有指定器件负载与激励时，请保留这种归一化表示。

**显式的 12 mm 平行段与整条 80 mm 受扰线是两个不同的网络。** 只保留短段会改变参考面、传输相位和反射。[四层错位试板](../examples/coupling/boards/partial-4.kicad_pcb)的线 1 长 12 mm，线 2 长 80 mm，只有中间 12 mm 同时出现，两端还有线宽台阶。下表包含全部引线。

| 边缘净距 | 互容积分 | 互感积分 | 近端峰值 | 远端峰值 |
|---|---:|---:|---:|---:|
| [0.27 mm](../artifacts/coupling/partial-4.json) | 0.09047 pF | 0.59934 nH | 8.225% | 2.793% |
| [0.67 mm](../artifacts/coupling/partial-4-wide.json) | 0.01944 pF | 0.22086 nH | 2.564% | 1.524% |

两版均为裸铜、连续参考地，0–2 GHz 共 161 点，50 Ω。可在[布局页](../artifacts/coupling/index.html#layout)选中任一格，复制对应的显式 JSONL。195 组数据来自实际求解，切换时直接读取。只有上述两组与对应的 KiCad 试板逐项核对。

## 怎样定义几何

- `pair` 表示两根同向平行线，给一个共同的 `length_mm`、两个 `widths_mm` 和铜边到铜边的 `gap_mm`。第一个宽度属于驱动线。定义沿各自近端到远端排序。
- `separate` 表示相互隔离的引线，给两个 `lengths_mm` 和两个宽度。长度 0 表示这一路直通，另一路必须有长度。模型忽略该段互项，需要调用者确认这个近似是否合适。模型没有为转角、连接台阶或引线末端补上未知的寄生。
- 显式任务可给 1–128 段，至少一段为 `pair`。单层微带和两侧参考的带状线可给不同的介质层序列。介质从铜面起向外列出。有限厚内层铜上下紧邻材料不同时要给侧壁材料 `side_er`。材料、损耗和几何限制以[输入规范](coupling.task.schema.json)及运行时检查为准。当前耦合求解只支持 `lossless`。
- KiCad 任务使用 `stackup="from_board"`，提供两条有序的不同网名、参考网、信号层、文件路径和保护距离。依赖已保存的物理叠层和铺铜，先在 KiCad 按 B 重铺并保存。两条线必须在同层，中心线笔直、平行、连通。可以不等宽、起止错开、台阶位置不同。端口方向按几何投影确定，先查返回的起止坐标再解释实际驱动方向。
- 板文件模式保留完整的端口间路径。对齐端口可按 `port_inset_mm` 从两端内缩，错位端口禁止以这种方式裁剪。内层要求相邻两参考面均为所选网络且找到直接连接。必要时使用[专门的换层与回流模型](multilayer.md)。两条不同层走线间的上下耦合、跨过孔传播和任意整板走线不在这里的适用范围内。
- 单个网络过于复杂时，可在 KiCad 原生窗口工具选择 `--mode coupling`。窗口内的自参数和互参数来自同一个局部截面。没有给 `--stop-hz` 时不引入端口阻抗。给出时采用 50 Ω、101 点。务必检查裁剪量，局部通过不能推广到全网。

`intervals[].index` 是从 0 开始的物理段索引，含不耦合引线的序号。交互页按人类习惯从第 1 段显示。`offsets_mm` 从两条线各自的近端量起。`sources` 在板文件模式中列出原始 UUID、线号和起止坐标，一个合并后的区间可能关联多条原始记录。完整 `solve` 还保留所有段的 `c_f_m`、`c0_f_m`、`l_h_m`、解析出的叠层和每个频点的复数矩阵。`.s4p` 可直接导入支持 Touchstone 的工具。

## 材料未知时怎么比较

未声明阻焊时，外层按裸铜处理。可以为外层显式加入假设的矩形包覆层。`source` 必须写明资料来源或假设，模型不会从阻焊图层名称猜介电常数。

~~~json
{"coating":{"model":"rectangular_conformal","thickness_mm":0.015,"er":3.4,"source":"Assumed 15 um"}}
~~~

[三条测试请求](../examples/coupling/coating.jsonl)分别验证两组外层和一组内层误用。条件相同的 0.27 mm 净距试板，互容积分变为 0.11114 pF，近端峰值升到 8.853%，远端峰值降到 2.379%。不能给所有输出统一乘一个阻焊修正系数。

**固定一个指标与基准版，再评估每个改版。** 以下第一条比较会返回 `ok` 和 `lower`。第二条会因材料改变排序而返回 `abstain`、`scenario_reversal`，退出码为 3。`--add-film` 为两版各增加一个同条件的材料情景，可重复添加。未加此参数时仅比较任务自身的材料。

~~~powershell
python -m pcbphys.feedback examples/coupling/partial-4.json examples/coupling/partial-4-wide.json --metric next --add-film 0.015 3.4 "Assumed 15 um"
python -m pcbphys.feedback examples/coupling/ranking/length-44.json examples/coupling/ranking/length-46.json --metric next --add-film 0.015 3.4 "Assumed 15 um"
~~~

Python 可以一次求解基准，重复提交改版。基准在构造时固定为快照。若基准板发生变化，请重新创建比较器。

~~~python
import json
from pathlib import Path
from pcbphys.feedback import CouplingStudy

folder = Path("examples/coupling")
def read(name):
    return json.loads((folder / (name + ".json")).read_bytes())

film = {"model": "rectangular_conformal", "thickness_mm": 0.015, "er": 3.4, "source": "Assumed 15 um"}
study = CouplingStudy(read("partial-4"), base_dir=folder, metric="next", additional_coatings=[film])
for name in ("partial-4-wide", "partial-4-slot"):
    result = study.evaluate(read(name))
    print(name, result["status"], result["metrics"], result["quality"]["reasons"])
~~~

- 可选指标为 `integrated_cm_pf`、`integrated_lm_nh`、`max_k_c`、`max_k_l`、`next`、`fext`。最后两项比较各自在相同频带内的采样峰值，峰值频率可不同。
- `delta` 是候选减基准，`lower` 表示数值变小，`higher` 表示变大。多个情景全部同向且变化超过两边敏感度之和时，`metrics` 给出方向和这几个差值的最小、最大值。它们只覆盖列明的离散情景。
- 只要一版拒算、任一情景无法分辨、排序反转，或工况、端口、叠层等不匹配，总体 `metrics` 就为 `null`。在 `scenarios` 内可查每版的原因、坐标、读数和敏感度。若请求条件在求解前已经冲突，则不运行候选，`scenarios` 为空。`quality.reasons` 记录相应原因。
- 默认保持两条线总长。已在外部确认路径身份的显式几何可用 `allow_length_change=True` 或 `--allow-length-change`。对 KiCad 板继续固定有序网络、层、保护距离、内缩量、方向和相对纵向端口位置。允许横向移动走线。仍需调用者确认两版表示同一个物理任务。
- `pcbphys.feedback` 只处理本地可信任务，跟随任务里的板文件路径。对外提供服务时应使用受限文件快照和进程隔离。`-o` 仅写新文件。常驻单任务服务可使用带 `root` 的 `Evaluator`，路径规则见[批量接口](stream.md)。

## 避免把数值误当工程结论

1. 收到 `invalid` 时检查输入和文件。`abstain` 时使用原因和坐标定位，保留未覆盖比例。两者都不能当作零串扰。
2. 收到 `ok` 时先检查工况和适用范围。比较同频段、同端接的同一物理量。网格敏感度不含材料偏差、端头效应和硬件误差。
3. `projection` 反映某段在当次峰值处与总响应同向或反向的分量。移走这段会改变整网相位，改版后必须重算。两条线的静态积分相同，扫频峰值也可能相差很大。[切换分段与相位](../artifacts/coupling/index.html#phase)。
4. 要求已知上升沿下的电压、无源端接和实际采样窗口时，符合等宽对称结构的任务可用[SI 模块](si.md)、[采样窗口](sampling.md)和[连续电容范围检查](caprange.md)。不等宽四端口可使用[未知负载求解器](loads.md)计算远端或近端正弦电压比，也可导出给其他电路工具继续分析。这里没有自动填充芯片寄生或建立有源器件模型。
