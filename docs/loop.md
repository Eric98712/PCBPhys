# 回流探针 · 从版图到局部电感与分流

[离线实验台](../artifacts/loop/index.html) · [推导与物理边界](loop-physics.md) · [独立复核](loop-validation.md) · [双端口对照](loop-observe.md) · [安装](release.md)

用 `loop` 回答两类具体问题。

| 问题 | 结果中的 `metrics.quantity` | 比较时保持不变的量 |
|---|---|---|
| 地平面上的矩形槽让局部回路多储存多少磁能 | `slot_excess_nh` | 走线宽度、高度、参考面两侧宽度、工况 |
| 一根信号孔和一组并联回流孔之间的均匀段外电感有多大 | `via_section_nh` | 参考面间距、信号孔半径、替代源半径、工况 |

前者是对完整参考面的增量，后者是指定长度的截面值。两者的单位都是 nH，不能跨类型排名或拼成一个整板分数。芯片、连接器和电容的内部参数不参与求解。测试频率用于检查电尺寸和计算隔离的串联电感灵敏度，**不代表仿真了整个工作频带**。

![局部回流分布](../artifacts/loop/preview.png)

## 从命令行运行

安装 PCBPhys 后在项目根目录运行。一般任务只需 Python 包的运行依赖。复核已经随包保存的数值证据也不需要安装 openEMS。

~~~powershell
python -m pcbphys loop examples/loop/slot.json --fields -o run/slot.json
python -m pcbphys loop examples/loop/via-skew.json --fields -o run/via.json
python -m pcbphys loop-compare examples/loop/slot.json examples/loop/slot-short.json examples/loop/slot-compare.json -o run/shorter.json
python -m pcbphys loop-compare examples/loop/via-near.json examples/loop/via-double.json examples/loop/via-add.json -o run/more-ground.json
python -m pcbphys loop-batch examples/loop/batch.json -o run/coverage.json
~~~

最后一个任务故意包含三种越界输入，退出码为 3。[报告](../artifacts/loop/batch.json)中 12 例有 9 例给出有效指标。批次整体状态提醒调用者检查每一行，不能把部分通过的批次当作全部通过。

| 状态 | 退出码 | 调用方应做什么 |
|---|---:|---|
| `ok` | 0 | 阅读指标定义和适用范围。配对测量还要读取 `verdict` |
| `abstain` | 3 | 读取 `quality.reasons`、坐标或比较行。单次任务不提供指标和场数据 |
| `invalid` | 2 | 检查输入、缺失文件或冲突的配对条件。错误写入 stderr，不覆盖旧输出 |

输入文件为 UTF-8 严格 JSON。重复键、非有限数、数值字符串、未知字段、串用其他任务的格式会报错。路径相对于声明它的 JSON 解析。输出不能与关联输入文件同路径。若复用某个输出文件名，须先判断本次退出码，避免使用上一次的结果。

## 将自己的任务转成单文件报告

在解压目录中运行下列命令。工具和模板放在 `tools` 目录，单独安装 wheel 后还需保留这两个文件。首行直接读取任务和相对路径下的 KiCad 板，求解时自动包含场数据。第二行从已保存的 JSON 生成页面，不再读取原始板文件。

~~~powershell
python tools/loop_report.py examples/loop/via-skew.json -o run/my-via.html
python tools/loop_report.py run/slot.json -o run/my-slot.html
~~~

- [偏置开槽](../artifacts/loop/reports/slot-offset.html)可以沿信号线移动取样位置，查看累积回流和完整参考面的差异。俯视图以槽中心所在的走线点为原点，局部正方向见折叠区的 `along_unit`、`positive_unit`。完整地对照另外计算直线解析基线。
- [非对称地孔](../artifacts/loop/reports/via-skew.html)按输入顺序列出每孔中心距和分流。可切换信号孔与地孔，移动周向角度查看每弧度的有符号电流。坐标沿用输入，图中纵轴向下，白点与图表对应。插值只供阅读，原始积分仍用求解器采样点。
- [缺少地孔](../artifacts/loop/reports/via-missing.html)保留弃权标识和可用坐标，退出码为 3。有效的纯标量结果仍能出报告，但不补造缺失场。结果摘要、求解器源码或物理检查不匹配时退出码为 2，保留之前的页面。需要更新时请用原任务重新求解。

页面可离线单独打开，不加载外部脚本。导出时省略原始板文件路径和 `source` 声明，但仍含任务名、局部尺寸、坐标、网络名、孔标识及哈希等信息。分享前请检查。JSON 才是完整记录，HTML 用于阅读。

## 用 Python 直接评测候选

~~~python
from copy import deepcopy
from pcbphys.loops import compare, solve_file, solve_many
from pcbphys.loops.evaluate import verify_result

report = solve_file("examples/loop/slot.json")
verify_result(report)
print(report["geometry"]["trace_centre_mm"])  # [125.0, 76.0]

# 从提取的局部几何产生候选，不改写原 KiCad 文件。
jobs = {}
for length in (6, 5, 4, 3):
    task = deepcopy(report["specification"])
    task["geometry"] = deepcopy(report["resolved"])
    task["geometry"]["aperture"]["across_mm"] = length
    task["source"] = "Uniform ideal local model, explicit slot length sweep"
    jobs[f"slot_{length}"] = task

result = solve_many(jobs)
for row in result["rows"]:
    if row["status"] == "ok":
        print(row["id"], row["metrics"]["value_nh"])
    else:
        print(row["id"], row["quality"]["reasons"])

ranking = compare(jobs["slot_6"], jobs["slot_3"], {
    "format": "pcbphys.loop.compare/1",
    "margin_nh": 0.05,
    "scenarios": [{"id": "midplane", "height_scale": 1.175}]
})
print(ranking["decision"])
~~~

提取出的显式几何只保留模型用到的局部截面。上游的板边、叠层、邻近线宽变化、填充和孔网检查不会随它自动移植。需要对实际改版负责时，用修改并重新覆铜后的板文件再跑一次。程序不执行自动布线，也不会修改源板。

批量 API 接受 1–512 个任务。命令行批次的每一项包含 `id`，另选 `path` 或 `task` 之一。两者可以混用。由文件指定任务时，板路径相对该任务文件，内嵌任务的板路径相对批次文件。完整求解结果只在同一进程中对完全一致的几何、求解阶数、外域及截断窗口复用。共享坐标轴可复用相应的模态分解，圆柱谐波和角向采样也有单独的缓存。协议不缓存输入板字节，修改文件后会重读。

## 如何在速度和数值覆盖之间选择

默认只用指定阶数和配套的粗解、窗口试算。时间预算允许时，可以在任务内设置 `"settings":{"refine_on_failure":true}`。仅当首次不确定完全来自离散量变化、孔周边界残差或双孔解析对照时，自动复算一次。开槽阶数翻倍，上限 32。过孔直接用 24 阶。已经达到相应上限则不重试。首次通过的任务不再加密。

- 复算沿用原来的几何、工况和容差。没有连续回流、电尺寸超限、台阶太近、局部窗口敏感等情况不会触发重试。
- 发生复算时，`quality.refinement` 记录初次失败原因、初末阶数以及初次试算的电感与分流变化。最终有效结果的 `quality.checks` 记录细解检查。复算后仍未通过时不提供指标或场图。
- 评测一批设计时，把重试规则与容差固定下来，统计两档各自的耗时、拒算数和恢复数。对同一候选的配对评估，双方须采用相同设置。分辨率可能按各自质量改变，应同时查看原始变化量和排序门槛。

下面可以直接重现一例原本未通过的三维互连截面。输入来自随包的 [112 组数值扫描](../artifacts/loop/reference/survey.json)。

~~~python
import json
from pathlib import Path
from pcbphys.loops import solve

db = json.loads(Path("artifacts/loop/reference/survey.json").read_bytes())
task = next(row["input"] for row in db["rows"] if row["input"]["name"] == "via_001")
assert solve(task)["status"] == "abstain"
task["settings"]["refine_on_failure"] = True
answer = solve(task)
print(answer["status"], answer["quality"]["refinement"])
~~~

## 开槽的几何和输出

[原始开槽任务](../examples/loop/slot.json)使用 `slot_board`，只需板路径、信号网和参考网。也可参照[偏移槽](../examples/loop/slot-offset.json)直接提供如下 `geometry`。

~~~json
{
  "kind": "slot",
  "width_mm": 0.2,
  "height_mm": 0.2,
  "negative_mm": 6,
  "positive_mm": 7,
  "aperture": {"along_mm": 2, "across_mm": 6, "offset_mm": 0}
}
~~~

- 原点在槽中心沿线位置与走线中心线的交点。局部 `x` 指向板文件正 X 一侧，竖直走线取板文件正 Y。若沿线单位向量为 $(u,v)$，局部正 `y` 为 $(-v,u)$。KiCad 图形坐标的正 Y 一般向下。报告包含两个单位向量、轨迹和铜区 UUID、槽四角及中心的板坐标。
- `negative_mm`、`positive_mm` 是中心线到相应一侧参考面边缘的正距离。`along_mm` 是开口沿走线的宽度，`across_mm` 是横跨走线的长度。`offset_mm` 是横向有符号偏移。完整平面需要明确写 `"aperture": null`。控制例按零增量定义，分流比例和槽内场为 `null`。
- `negative_fraction` 与 `positive_fraction` 是槽中心截面的两个净回流比例。`aperture_path` 给出槽两端横向位置、剩余地铜宽度，以及增量除以完整均匀线每毫米外电感得到的等效长度。它不能当作真实流线的几何绕行长度。
- 加 `--fields` 后，`x_mm` 仅存相对槽中心的非负半域，负半域按镜像恢复。`return_cumulative[i][j]` 为从负侧地边累加到 $y_j$ 的有向回流，已按 1 A 归一化。等值线可画流线。局部涡流可令曲线在个别位置下降。`signal_stream_change` 是信号电流流函数的扰动量，不能当作信号电流密度。
- KiCad 入口当前接受两层、F.Cu 共线连续信号段、B.Cu 一个矩形参考铜区，可有一个与走线对齐的矩形内孔。仅允许理想端点范围内的信号焊盘及与参考面重合的地铜。识别相同线宽的分段，槽口两端必须位于同一均匀区。走线与开槽邻近的台阶至少隔开两个介质高度，并以受限窗口再做一次复核。完整对照的锚点为走线中点。
- `si` 对该板[仍会在 (125,76) mm 弃权](../artifacts/si/split.json)。`loop` 能处理局部磁场问题，未生成这块板的宽带 S 参数。两种接口的输入和结论不能互换。

## 过孔、反焊盘与返回路径

[非对称四层板](../examples/loop/via-skew.json)指定 `via_board`。显式多孔示例见[四孔环绕](../examples/loop/via-ring.json)。`height_mm` 为两内参考面相向表面之间的均匀长度。每个孔都需要唯一 `id`、圆心坐标和**孔筒导电外半径**，不能拿焊盘半径代替孔筒。

| 钻孔的解释 | 要提供的参数 | 计算外半径 |
|---|---|---|
| `finished` 成品内孔 | 钻孔直径及假设的径向 `plating_um` | 直径 / 2 + 镀层厚度 |
| `tool` 钻刀名义直径 | 不填镀厚 | 直径 / 2 |

板文件本身不能保证成品孔和钻刀之间的对应关系。示例为 0.30 mm 成品孔、径向 20 µm，外半径 0.17 mm。不同工艺解释应通过配对场景检验。

- 只支持 F.Cu 到 B.Cu 一根信号通孔，外层各有一段直接接入的信号线。四层板默认取 In1.Cu 和 In2.Cu。六层及以上须在 `geometry.reference_layers` 指明[相邻参考面](multilayer.md)。所有内层都须同网、同轮廓，全部 1–12 根回流孔必须贯穿并在每个内层直接接铜。拒绝盲埋孔、热焊盘、未连接的地孔、内部走线、额外切口、异网金属、复杂孔堆叠等情况。
- 各内平面的已保存铜皮须存在且只有一个信号反焊盘。校核孔心、焊盘、净距及内层形状，再由实际去铜面积换算等效半径。孔筒模型输出 `return_distances_mm` 和 `return_fractions`，均以孔 ID 为键。不要依靠 JSON 键的顺序匹配孔位。
- `alternative_aperture_source` 把信号源半径换成反焊盘等面积半径再求一次，表示改变局部源边界的敏感性。两个结果均有各自的数值检查。它们不相加，不构成上下界。显式输入省略反焊盘时没有这项检查。
- `signed_current_per_rad` 是每弧度的有符号电流，按信号孔 +1 A 归一化，所有地孔之和为 −1 A。角度从 +x 朝 +y 增加。将其除以孔外半径才得到孔周每单位弧长的面电流。图中轮廓厚度按绝对值缩放，方向由标记给出。

两类读板入口都要求显式层叠、介质厚度和介电常数，任务 `er` 要与选中介质一致。请先在 KiCad 重填所有铜区、保存并运行原生 DRC。读取器会核对保存的铜皮与设计轮廓，不能替代 DRC，也不能保证所有过期填充都能被识别。示例板的[生成程序](../examples/loop/boards/generate.py)只写入一个新的目录。

~~~powershell
python examples/loop/boards/generate.py --kicad-cli "D:\eda\bin\kicad-cli.exe" run/loop-new-boards
~~~

## 先看可比性，再看排序

`loop-compare` 按左减右计算差值，结果仅表示此局部电感指标的大小。先运行名义工况，然后成对改变层距和孔筒外半径，所有场景采用相同变动。`margin_nh` 是用户给出的最小有意义差值。对每一对结果，设 $d=L_A-L_B$、$s$ 为两项数值复核中观察到的最大电感变化之和、$m$ 为门槛。

| 条件 | 输出 |
|---|---|
| $d-s>m$ | `right_lower` |
| $d+s<-m$ | `left_lower` |
| $\lvert d\rvert+s\le m$ | `equivalent` |
| 其余，某一边拒算，任一场景或源边界判断不一致 | `abstain` |

单地孔改成对称双孔时，名义孔筒模型给出 0.241 nH 改善，替代源边界约 0.192 nH。把门槛设为 [0.05 nH](../artifacts/loop/via-add.json) 得到一致方向，改成 [0.22 nH](../artifacts/loop/via-uncertain.json) 时弃权。这一规则没有给实际硬件误差设上界。离散变化量也不是连续区间的证明。

## 自动化接口与复核

准备做成对实验时，可先用[采集清单与封存工具](loop-lab.md)固定实验条件。工具独立于主命令的五份 Schema，使用[试验计划 Schema](loop.trial.schema.json)。

[任务 Schema](loop.task.schema.json) · [单次结果 Schema](loop.result.schema.json) · [批量 Schema](loop.batch.schema.json) · [比较 Schema](loop.compare.schema.json) · [双端口对照 Schema](loop.observe.schema.json)

用 `python -m pcbphys loop-schema result` 输出当前安装版本的单次结果规范。任务、结果和源文件摘要按不同对象生成，`verify_result` 能检查字段、报告摘要、任务身份、已解析的几何关系、电尺寸、守恒以及场量与标量的一致性。它不重新读取板文件或重跑全部方程，也无法证明数据来源真实。导入外部双端口数据见[测量与复核流程](loop-observe.md)。[快速性和数值证据](loop-validation.md)分别讨论不同几何、重复调用、场求解器对照和硬件适用范围。
