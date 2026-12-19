# 从 KiCad 读取可解释的直线测试结构

[SI 入口](si.md) · [物理模型](si-physics.md) · [示例板](../examples/si/boards/) · [读板代码](../src/pcbphys/si/board.py)

本文说明显式指定均匀微带线叠层时的兼容入口。对于四层、六层板或底层微带线，请使用[自动叠层](multilayer.md)和 `kicad.signal_layer`。本页的兼容入口只读双层板的 `F.Cu` 顶层走线和 `B.Cu` 底层参考平面。读取器不会修改或重填用户板。先在 KiCad 中重新填充所有铜区、运行 DRC 并保存，再将任务放在板文件附近。读板前应确认层叠和填充属于同一个设计版本。

## 最小任务

以下内容可保存到已有 `boards/pair.kicad_pcb` 的目录下，与 [pair.json](../examples/si/pair.json) 同级。路径相对任务文件。叠层表示两层铜之间 0.20 mm 介质，顶层铜厚 35 µm。

~~~json
{
  "format": "pcbphys.si/1",
  "name": "Two straight microstrips",
  "stackup": {
    "kind": "microstrip",
    "height_mm": 0.2,
    "thickness_mm": 0.035,
    "er": 4.2,
    "source": "Nominal coupon stackup"
  },
  "kicad": {
    "path": "boards/pair.kicad_pcb",
    "nets": ["AGG", "VIC"],
    "reference_net": "GND",
    "clearance_mm": 2
  },
  "loss": {"model": "lossless"},
  "reference_ohm": 50,
  "sweep": {"start_hz": 0, "stop_hz": 6000000000, "points": 301},
  "edge": {"rise_ps": 280, "incident_v": 1}
}
~~~

`nets` 的首项是干扰源，第二项为受扰线。只测单线可改为只列一项，但另一条线若仍在检查区内会导致拒算。脚本不按名称推断网络类型。端口方向沿坐标增大的 X 轴，垂直线沿坐标增大的 Y 轴。KiCad 图元的起终点反写不影响方向。实际驱动在另一端时，应相应调整端口解释。需要反向激励的时域波形时，可以按反向顺序显式提供已经核实的各段几何，并自行保留原板关联。

## 保存什么、拒绝什么

1. 每个选定信号必须在顶层，沿同一条直线无缝相接。允许共线分段和宽度变化。双线平行、端口截面对齐，按两根线所有分段边界的并集切片，各片内等宽。报告 `geometry.slices` 按截面顺序给出每根线的起终坐标和图元 UUID，老格式可为时间戳或空值。
2. 走线端点中心作为理想端口面。若存在信号焊盘，只允许居中且落在端帽内的顶层焊盘。大焊盘、重叠、支路、不连续、部分平行、非等宽双线、圆弧、信号过孔或附近钻孔都不能直接套用该截面。
3. 取一根或两根中心线的凸包，向外扩张最大线宽的一半及声明的净空，另留极小的圆弧离散余量。区域包含两线之间和端部。检查区内有其他导体将被拒绝。`clearance_mm` 至少为 $5h$，这是本项目保守筛查值，不能证明有限地平面等效于无限地。
4. 有效参考铜由指定底层网络的实际 `filled_polygon` 与相应设计区包含开孔的轮廓取交集，再合并。底层存在同名导线或焊盘不能代替平面。没有保存的填充、参考层禁布区和有歧义的轮廓需要重新检查。几何相交仍无法认定保存的填充完全及时，也无法证明整板的地回路接法正确。
5. 任务指定的叠层用于求解。若板文件中存在可识别的铜厚、介质厚度和介电常数，单次报告记录 `stackup_hint`。不一致时通过 `stackup_overrides` 和 `warnings` 提醒。批量和比较应结合各工况输入复核这些差异。板上多种介质、真实阻焊、梯形蚀刻和粗糙度未建模。

输入合同、文件或无法解析的板格式错误返回代码 2。识别出超出适用范围的几何时优先返回 3，附 `quality.reasons` 和可判断的位置。具体坐标可能是缺铜区域内的代表点，不能当作精确的电磁热点。

## 建议先复算这五块板

| 板 | 要回答的问题 | 对应结果 |
|---|---|---|
| [control](../examples/si/boards/control.kicad_pcb) | 50 mm 全程 0.40 mm 的基线 | [等宽](../artifacts/si/control.json) |
| [step](../examples/si/boards/step.kicad_pcb) | 中间 20 mm 收窄至 0.20 mm，何处产生反射 | [三段](../artifacts/si/step.json) |
| [split](../examples/si/boards/split.kicad_pcb) | 在相同收窄段下方开一个 2 mm × 6 mm 的地铜槽 | [拒算与坐标](../artifacts/si/split.json) |
| [pair](../examples/si/boards/pair.kicad_pcb) | 0.40 mm 等宽双线，边缘间距 0.30 mm | [近远端串扰](../artifacts/si/pair.json) |
| [wide](../examples/si/boards/wide.kicad_pcb) | 保持其他条件，边缘间距改为 0.80 mm | [对应对照](../artifacts/si/wide.json) |

开槽例的地铜在 $124\le x\le126$ mm、$73\le y\le79$ mm 内中断。顶层信号仍接通，KiCad 原生检查可以通过。求解器在 (125, 76) mm 处返回 `reference_gap`。这只证实当前连续参考面的假设不成立。同一文件现在可用[开槽任务](../examples/loop/slot.json)估算理想薄片下的局部外电感增量，并查阅[独立三维对照](loop-validation.md)。整板反射和高频辐射仍需带实际端口的模型。

[生成脚本](../examples/si/boards/generate.py)用 KiCad CLI 实际重填临时生成的板，提取填充后再核对 DRC。它要求新的输出目录，以免改写现有设计。在项目根目录可执行

~~~powershell
python examples/si/boards/generate.py --kicad-cli "D:\eda\bin\kicad-cli.exe" run/si-test-boards
~~~

[发布检查](../artifacts/quality.json)给出验证时的 KiCad 版本、原板哈希、忽略项、违规和未连接数。这些板是理想端口的软件夹具，尚未设计接头、探针过渡或校准件，不应直接用来制板验证。
