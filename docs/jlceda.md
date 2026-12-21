# 嘉立创 EDA 专业版工程只读评测

从已保存的 `.eprj3` 工程索引及 `pcb/*.epcb2` 读取原生坐标、网络、叠层、线宽、铜面和独立焊盘。提取结果直接送入[眼图](eye.md)或[电源平面对求解器](pdn.md)。原始设计不写入，诊断保存在独立 JSON 和 HTML 中。这里使用官方文件格式与可选的官方命令行校验，不需要启动编辑器会话。

[自建 Probe 工程](../examples/jlceda/Probe/Probe.eprj3) · [五组任务](../examples/jlceda/) · [完整离线演示](../artifacts/review/index.html) · [数值与格式校验记录](../artifacts/review/results.json)

## 带器件的工程

`pcbphys.jlceda inspect` 同时列出内嵌封装的焊盘和直线 ID。要从这些端点算直流压降、采样误差，或只分析一段局部直线，请使用 [`pcbphys.board`](board.md)。下面的[四层样例](../examples/board/assembly/placed.json)直接读取保存的 PCB，保留转弯、异网焊盘和内层避空。

```sh
python -m pcbphys.jlceda inspect examples/board/assembly/Placed.epcb2 -o run/placed-pads.json
python -m pcbphys.board examples/board/assembly/placed.json -o run/placed.json --html run/placed.html
```

`placement.pads` 的键可以用作直流任务的 `pad_id`。同号物理焊盘分别列在 `placement.ambiguous_pad_ids`。查 `trace_segments` 可以指定 `line_ids`，也可以用 `auto_window=true` 自动寻找单网的可用直线段。局部结果不代表整条跨层通道。以下 `.jlc` 试片接口仍使用更严格的模型范围。

## 安装与复现

可选 C++17 库由启动命令指定。给 `solve` 加 `--native build/si/pcbphys_si.dll` 可计算眼图任务，电源任务使用 `--native build/pdn/pcbphys_pdn.dll`。混合调用时按[常驻接口](review.md)同时提供两个库。[分段导出](native-si.md)也支持眼图类 `.jlc` 文件。两种路径都检查原板和参考面。

需要 Python 3.11+。在本仓库根目录执行以下命令。默认输出到标准输出，`-o` 和 `--html` 选择独立报告路径。在 Windows PowerShell 里同样可以逐行执行。

```sh
python -m pip install .
python -m pcbphys.jlceda inspect examples/jlceda/Probe/Probe.eprj3 --pcb Step
python -m pcbphys.jlceda solve examples/jlceda/control.jlc -o run/jlc/control.json --html run/jlc/control.html
python -m pcbphys.jlceda solve examples/jlceda/step.jlc -o run/jlc/step.json --html run/jlc/step.html
python -m pcbphys.jlceda solve examples/jlceda/plane.jlc -o run/jlc/plane.json --html run/jlc/plane.html
python -m pcbphys.jlceda solve examples/jlceda/pair.jlc -o run/jlc/pair.json --html run/jlc/pair.html
python -m pcbphys.jlceda solve examples/jlceda/slot.jlc -o run/jlc/slot.json --html run/jlc/slot.html
```

| 试样与任务 | 验收指标 | 预期 |
| --- | --- | --- |
| [Control](../examples/jlceda/control.jlc) | 四层，三个等宽直线段，总长 50.8 mm | 5 Gb/s，中心眼高约 0.95954 V，限值 0.94 V，`pass` |
| [Step](../examples/jlceda/step.jlc) | 四层，0.1016 mm 窄线，偏差限值 7 Ω | 中段约 78.33 Ω，眼高约 0.88005 V。阻抗段和远端各有标记，`fail` |
| [Plane](../examples/jlceda/plane.jlc) | L2 电源和 L3 地，五个矩形焊盘投影 | SENSE 在约 13.071 MHz 达到 281.41 mΩ，目标 25 mΩ，`fail` |
| [Pair](../examples/jlceda/pair.jlc) | 六层，L3 差分线，L2 和 L4 为参考 | 2.5 Gb/s，标称差分阻抗约 91.55 Ω，中心眼高约 0.97540 V，`pass` |
| [Slot](../examples/jlceda/slot.jlc) | 参考层 L2 有 60 mil 缺口 | `reference_gap`，代表点 (34.29, 24.13) mm，`abstain`，无眼图 |

最后一个命令退出 3，其他案例均退出 0。超标和计算失败有不同含义。输入格式或文件错误退出 2。通过 `--summary` 可省略波形与曲线数组。后台逐条评测见[常驻接口](review.md)。

若已安装嘉立创 EDA 专业版，先查看本机 `lceda-pro format validate --help`，确认有该命令。以下操作仅做格式检查和结果读取。

```sh
python -m pcbphys.jlceda inspect examples/jlceda/Probe/Probe.eprj3 --pcb Step --check-with lceda-pro
python -m pcbphys.jlceda solve examples/jlceda/plane.jlc --check-with lceda-pro --summary
python tools/review_demo.py --check-with lceda-pro --out run/review
```

最后一条用内置任务重新生成五个案例与九组器件假设的离线演示，可省略 `--check-with lceda-pro`。在本机 JLCEDA Pro 4.1.128.eafc08c8 上，五份 PCB 源文件各返回零错误、零警告和一条 `REF_UNVERIFIABLE` 信息。单文件校验无法解析工程级的 `META.board`，读取器另行检查索引中的板归属和 UUID。外层 `ok` 只代表调用成功，内层 `value.ok` 也必须为真。没有打开、保存或关闭任何编辑器会话。**格式校验并不验证 PCB 可制造性、电气连接或求解精度。**

## 如何使用自己的已保存工程

1. 用 `inspect 路径/项目.eprj3 --pcb 板名` 查看有效图元统计、物理层次、原始厚度和按网络归类的直线总长。也可直接指向一份 `.epcb2`。路径含空格时请加引号。
2. 在工程目录外复制一份 `.jlc` 任务，填写 `project`、`pcb`、`source`、`thickness_unit` 与分析条件。`project` 相对任务文件目录解析。数值输入结构可由 `python -m pcbphys.jlceda schema` 导出。
3. 核对叠层、材料和激励。信号层、参考层和电源层采用嘉立创原生 ID。物理上下关系以 `LAYER_PHYS.zIndex` 为准。样例中 1、15、16、2 分别对应四层板的 L1–L4。六层样例顺序为 1、15、16、17、18、2。
4. 运行 `solve`，将结果写到工程之外。检查 `status`、`verdict`、`markers`、`quality` 和 `board`。报告绑定任务、原始 PCB 字节和工程索引的 SHA-256。求解结束后再次检查字节摘要，遇到并发修改会拒绝使用该结果。

读取器对可求解的图元类型采用白名单。遇到未支持的新类型，`inspect` 仍可列出记录，`solve` 会返回 `unsupported_object`，附上可用的图元 ID 和坐标。不要删除原板图元来绕开检查。

**厚度单位必须确认。** PCB 图元坐标和线宽以 mil 读取，1 mil = 0.0254 mm，Y 轴向上。画布的显示单位和原点不改变图元绝对坐标。本机 `lceda-pro doc format --class-name TLayerPhys` 将厚度字段定义为 0.1 mm，内置样例按此生成。部分旧工程的原始数值也可能按 mil 表达，任务允许在核对厂家叠层或编辑器显示后显式选择 `mil`。不能仅凭数字看起来合理就决定单位。

### 眼图范围

- 单根直线或两根对称、等宽、共起止面的平行线。相邻直线记录可以反向保存，也可使用不同分段边界。按投影切片后保留每段每根线的原始 ID。
- 默认从 X 较小一端向较大一端激励。垂直线默认沿正 Y。`analysis.reverse=true` 可显式调换收发端。阻抗偏差对应整段，眼高和眼宽对应远端。两者都超标时分别标出。
- 表层微带检查相邻参考层。内层带状线检查上、下两侧。要求相邻铜层之间有一个均质介质，内部线两侧相对介电常数相同。参考铜必须覆盖走线投影与声明的净空范围。
- 当前只接受已明确保存的单网实心零描边 `FILL`。铺铜边界 `POUR` 不能证明最终铜皮覆盖。分支、弯折、换层、过孔、封装和复杂铜面会被排除。缺口坐标是未覆盖交集中的代表点。

### 电源平面范围

- 必须是相邻且外形完全相同的矩形实心铜面，层、网络、铜厚、间距和介质从工程提取。`analysis.ports` 中的 `pad_id` 引用 PCB 文档内的独立矩形表贴焊盘，自动提取中心与面积。这里是明确指定的**虚拟双平面端口**，不推断焊盘电气连接、过孔寄生和实际器件安装。
- `analysis.shunts` 为外部给出的关断源 RL 及电容 RLC，有效电容和含安装寄生的总串联电感随场景变化。样例中的 C1、C2 和 V1 是仿真假设，未从厂商库读取。
- 标称试样中，LOAD 在 (50.546, 17.399) mm，SENSE 在 (44.704, 38.608) mm。固定其余参数，取 C2 为 60、100、140 nF，总串联电感取 0.2、0.48、1.2 nH。9 组假设在 13 MHz 产生约 13.86–280.80 mΩ 的转移阻抗。这个单频点的判定可以反转，9 组在整个所查频段内都存在超标点。不能把这组离散结果称作连续工差范围。

## 记录还原和限制

[官方文件夹工程格式](https://github.com/easyeda/easyeda-eprj3-format)说明了索引、PCB 文档与库文档的组织。读取器按 `DOCHEAD` 划分文档，只在选中的 PCB 文档内按 `type + id` 还原图元。较高 `ticket` 优先，同票取较小 `client`。空载荷或空字符串是删除标记。同一票和客户端出现矛盾内容时拒绝继续。其他文档中的封装线和焊盘不会被算进 PCB 走线。

本版适用于能隔离出的测试结构。实际整板常含器件实例、槽孔及非矩形覆铜。遇到不支持的结构，评测会报告边界，不能拿拒算结果作硬件通过证明。
