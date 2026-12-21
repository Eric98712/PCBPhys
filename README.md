# 回流探针 · PCBPhys

[English](README.en.md) · [v0.7.0 完整包](https://github.com/Eric98712/PCBPhys/releases/download/v0.7.0/PCBPhys-0.7.0.zip) · [快速上手](#快速上手) · [使用手册](GUIDE.md) · [流式接口](docs/stream.md) · [验证记录](docs/v0.7.md) · [GPL-3.0-only](LICENSE)

> `#嘉立创EDA AI生态热身赛`

**面向 AI 硬件设计与开源 EDA 的 PCB 快速多物理评测器。**

两版布线都通过了 DRC，串扰和压降却可能相差很大。AI 每改一次布线，都需要知道改动有没有效果。单看线宽和间距很难判断，逐版跑三维全波仿真又太慢。

**PCBPhys** 读取嘉立创 EDA 专业版（`.eprj3` / `.epcb2`）、KiCad（`.kicad_pcb`）或直接给定的几何参数，把铜皮、走线和过孔建模为无源网络。通过 **Python API 或常驻 JSONL 接口**，可以批量分析信号完整性（SI）、电源完整性（PI）、回流路径和稳态温升。

原板只读，超限位置标在独立报告中。如果走线跨过参考面开槽，或两版布线的优劣随负载变化而反转，程序会返回 **`abstain`（拒判）**，并给出问题坐标或反例。

## 批量评测 SI、PI、直流与热

以这块[四层示例板](examples/board/mixed.json)为例，PCBPhys 一次算出时钟线的 S 参数和眼图、3.3 V 电源走线的压降，以及负载端到采样端的转移阻抗。在 v0.7.0 的 C++17 测试中，读板和计算共需 **84.70 ms**（本机 5 次测试的中位数）。

![四层板上的时钟走线、接收端眼图、直流压降和电源转移阻抗曲线](docs/board-feedback.svg)

报告在 `SPI_CLK` 上标出了一段长 **20.32 mm** 的窄线，特性阻抗达到 **78.33 Ω**。5 Gb/s 下的接收端眼高为 **0.880 V**，低于 0.94 V 的要求。报告中的 `status=ok` 表示计算完成，`verdict=fail` 表示设计未达标。

> [报告截图](docs/mixed.png) · [原始 JSON](artifacts/physics/mixed.json) · [S 参数](artifacts/physics/mixed.s2p) · 解压后用浏览器打开 `artifacts/physics/mixed.html`，可查看曲线和 7 处标记。

[examples/physics.jsonl](examples/physics.jsonl) 把这块板和其他七个算例放在同一个进程里评测。每行一个独立任务，依次检查单板 SI/PI、电源平面、参数灵敏度、电热耦合、地弹、辐射、去耦电容和线圈校准。

```jsonl
{"id":"mixed","task":"board/mixed.json"}
{"id":"polygon","task":"planes/polygon.json"}
{"id":"sensitivity","task":"planes/sensitivity.json"}
{"id":"heating","task":"thermal/electrothermal.thermal"}
{"id":"return","task":"bounce/shared.json"}
{"id":"radiation","task":"emi/return.json"}
{"id":"capacitor","task":"devices/decap.json"}
{"id":"windings","task":"calibration/windings.json"}
```

运行命令见[快速上手](#快速上手)，也可以直接查看[八条返回结果](artifacts/physics/responses.jsonl)。

## 接入 AI 设计循环

PCBPhys 提供三个常驻接口。每次向标准输入写一行 UTF-8 JSON，刷新后从标准输出读一行结果。

| 接口 | 用途与输入 |
| --- | --- |
| `physics` | 混合运行多种分析。`task` 可以是任务文件路径或任务对象。 |
| `stream` | 检查走线、过孔、回流路径和采样时间窗。用 `path` 指定文件，或用 `task` 传入对象。 |
| [`feedback.stream`](docs/candidates.md) | 固定原板、端口和频带，逐版比较。只需提交候选板或走线参数。 |

### 走线跨过地平面开槽

启动 `python -m pcbphys.stream --root examples`，发送下面这条[单线任务](examples/si/split.json)，同时指定 100 MHz 的局部回流检查。

```json
{"id":"gap-1","path":"si/split.json","local_check_hz":100000000}
```

走线在 **(125, 76) mm** 处跨过 `B.Cu` 的开槽，连续参考面的假设失效。程序停止计算整条线的 S 参数，另用局部模型估算开槽引起的额外电感。返回结果节选如下。

```json
{
  "id": "gap-1",
  "status": "abstain",
  "metrics": null,
  "quality": {"reasons": ["reference_gap"], "coordinates_mm": [125, 76]},
  "local_diagnostic": {
    "status": "ok",
    "supplementary_only": true,
    "metrics": {"quantity": "slot_excess_nh", "value_nh": 1.9177489775554941}
  }
}
```

开槽增加的电感约为 **1.918 nH**。`supplementary_only=true` 表示它只供局部排查。把检查频率改到 2 GHz，槽的尺寸相对波长过大，局部模型也会拒算。

<details>
<summary>比较两版布线、检查 ADC 采样时间窗</summary>

运行以下命令，把近端串扰（NEXT）设为比较指标。每次提交的新布线都和启动时指定的原板比较。

```sh
python -m pcbphys.feedback.stream examples/coupling/partial-4.json --boards examples/coupling/boards --metric next
```

提交加大线距的 KiCad 板。

```jsonl
{"id":"wider-gap","board":"partial-4-wide.kicad_pcb"}
```

近端串扰峰值从 8.225% 降到 2.564%。[返回结果](docs/feedback.stream.result.schema.json)中，`status` 为 `ok`，`result.metrics.direction` 为 `lower`。如果原板不满足计算条件，程序跳过候选板，返回 `result.candidate_evaluated=false`。

向 `pcbphys.stream` 发送下面这行，可检查远端在 1.95–2.05 ns 内的[采样误差](docs/sampling.md)。

```jsonl
{"id":"sense","path":"si/sampling.json","sampling_windows":[{"id":"clock","port":"far","start_ps":1950,"stop_ps":2050,"limit_v":0.001}]}
```

这段时间内的最大干扰约为 0.236 mV，低于 1 mV 限值。`worst_case_budget` 的取值包括 `within`（限值内）、`exceeded`（超限）、`uncertain`（数值误差足以影响判断）和 `not_requested`（未设限值）。

</details>

### 处理评测结果

- **逐行检查 `status`。** 仅在改版比较返回 `ok` 时读取 `result.metrics.direction`。同板报告为 `partial` 时逐项检查 `result.analyses`。遇到 `abstain` 时保留原因，不要把缺失的指标填成零。
- **区分超限线段和观测点。** `markers` 能标出阻抗超限的线段。接收端的标记只说明干扰在哪里超限，不能直接定位干扰源。
- **区分退出码。** `stream`、`feedback.stream` 和 `review` 全部算完返回 `0`，有拒算且无输入错误返回 `3`，输入无效或为空返回 `2`。`physics` 即使某行无效也可能返回 `0`，调用方要逐行检查。

<details>
<summary>批处理、JSON Schema 与并行设置</summary>

```sh
python -m pcbphys.stream --root examples --input examples/evaluations.jsonl --stats
python -m pcbphys.stream --schema request
python -m pcbphys.stream --schema result
```

[九条示例](examples/evaluations.jsonl)中七条有结果，两条拒算，预期退出码为 `3`。[逐行输出](artifacts/stream/examples.jsonl)写到标准输出，`--stats` 将统计信息写到标准错误。也可直接查看[请求格式](docs/stream.request.schema.json)和[返回格式](docs/stream.result.schema.json)。

`pcbphys.stream` 的 `provenance` 和 `evaluation_sha256` 可用于核对输入、版本和计算结果。同时启动多个进程时，可设置 `OPENBLAS_NUM_THREADS=1`、`MKL_NUM_THREADS=1` 和 `OMP_NUM_THREADS=1`，避免每个进程再开多组计算线程。

</details>

### 负载不确定时，怎么比较两版布线？

拿不到厂商完整的寄生参数时，可以先算板上的无源网络，再把接收端电容设为一个范围。两版布线用同一组负载比较，看看结论会不会随器件参数变化。

![两段走线的干扰曲线随负载电容变化而交叉。另一组采样线在 2.79 pF 附近超过 1 mV，三个离散测试点均未超限。](docs/receiver-sweeps.svg)

- **左图为远端干扰。** 两版走线的总长和间距相同。原版连续平行 12 mm，改版分成两个 6 mm 平行段，中间 16 mm 按理想隔离处理。接收端为 0.5 pF 时，远端干扰峰值从 8.17% 升到 13.00%。换成 5 pF，峰值却从 2.10% 降到 1.52%。如果只知道电容在 0.5–5 pF 之间，程序会返回 `load_reversal`，列出[两组相反的结果](artifacts/coupling/candidates/sections.jsonl)。这里的百分比以开路源电压为基准。
- **右图为模拟采样误差。** 线距为 0.30 mm，采样窗为 3.15–3.25 ns。接收端电容取 2、5、10 pF 时，误差都小于 1 mV。在 [2–10 pF 范围内连续搜索](artifacts/stream/caprange-check.json)，却发现 2.79 pF 附近的误差达到 **1.056 mV**。线距加到 0.80 mm 后，整个范围内的最大误差降到 **0.394 mV**。

### 计算速度（v0.7.0 发布版）

[常驻进程测试](https://github.com/Eric98712/PCBPhys/blob/v0.7.0/artifacts/stream/timing.json)中，关闭结果缓存后连续评测 32 组不同的几何参数，平均每组 **36.18 ms**。固定走线，只移动采样时间窗，128 次查询平均每次 **2.21 ms**。两组数据都按 7 轮总耗时的中位数折算，包含 JSON 读写，不含进程启动。

直流分析还可以复用端口阻抗矩阵 `Z` 和采样传递矩阵 `H`。在共享回流试板上，首次提取约需 1.22 s。保持几何和材料不变，只改负载电流，评测 [10 万组电流](https://github.com/Eric98712/PCBPhys/blob/v0.7.0/artifacts/throughput.json)共用 **33.2 ms**，其中 82,528 组通过数值检查。

| 测试项目 | Python | C++17（`--core`） |
| --- | ---: | ---: |
| 嘉立创四层板，读板并完成四项分析 | 111.37 ms | **84.70 ms** |
| KiCad 双线，四端口 S 参数与直流压降 | 333.35 ms | **109.86 ms** |
| 六层供电结构，稳态电热耦合 | 15.95 s | **4.81 s** |

[以上测试](https://github.com/Eric98712/PCBPhys/blob/v0.7.0/artifacts/physics/reference.json)在 Windows x86-64 上运行，线性代数库使用单线程。前两项取预热后 5 次运行的中位数，电热算例为单次计时。均不含进程启动和报告写盘。

## 支持的物理分析

| 分析项目 | 计算结果 | 模块与文档 |
| --- | --- | --- |
| 信号完整性 | 特性阻抗、RLGC、S 参数、阶跃响应、TDR、PRBS7 眼高与眼宽 | [si](docs/si.md) · [eye](docs/eye.md) · [s4p](docs/s4p.md) |
| 电源完整性 | 自阻抗与转移阻抗、超限频段、谐振峰对 R/L/C 的灵敏度、地弹峰值 | [pdn](docs/pdn.md) · [planes](docs/planes.md) |
| 回流与换层 | 开槽增加的电感、孔筒段外电感、回流孔分流比、参考层连续性与过孔残桩 | [loop](docs/loop.md) · [transition](docs/multilayer.md) |
| 板上部分电感 | 从指定焊盘之间的直流分流提取部分自感、带符号互感，比较不同回流组合 | [磁场模型](docs/magnetic.md) · [四层双线示例](examples/board/magnetic.json) |
| 串扰与模拟采样 | 互容、互感、NEXT/FEXT、采样时间窗内的最大误差、最不利的负载电容 | [coupling](docs/coupling.md) · [caprange](docs/caprange.md) |
| 直流与稳态电热 | 压降、铜耗、电流密度、Kelvin 采样误差、各层温度分布和热阻矩阵 | [直流](docs/physics.md) · [取样](docs/analog.md) · [thermal](docs/thermal.md) |
| 器件与负载 | 无源负载比较、实测 S1P 单谐振拟合、按样本分组校准和验证 | [loads](docs/loads.md) · [devices](docs/devices.md) · [calibration](docs/calibration.md) |
| 读板与报告 | 筛选关键网络、定位走线和焊盘、导出 HTML 与 Touchstone 文件 | [board](docs/board.md) · [嘉立创](docs/jlceda.md) · [KiCad](docs/kicad.md) |
| EMI 初筛 | 估算小回路和短共模导体的远场辐射 | [emi](docs/transients.md) |

### 电热耦合示例

[两条并联铜带](examples/thermal/electrothermal.thermal)共承担 8 A 电流。给 A 支路额外加热 100 mW 后，铜温升高，电阻增大，一部分电流转到 B 支路。达到稳态时，最高温度为 **58.21 °C**，B 支路电流从 **3.922 A 增至 3.986 A**。

![并联铜带的温度分布、支路电流和焦耳损耗](docs/copper-heating.svg)

## 快速上手

建议使用 64 位 Python 3.11 或更新版本。安装依赖后，以下示例可以离线运行，无需安装 EDA 客户端、外部场求解器或 C++ 编译器。

```sh
git clone https://github.com/Eric98712/PCBPhys.git
cd PCBPhys
python -m pip install .
```

### 1. 批量评测与改版比较

```sh
python -m pcbphys.physics --root examples examples/physics.jsonl
python examples/compare_routes.py
```

第一条命令运行本页开头的八个任务，省略 `examples/physics.jsonl` 即可从标准输入读取请求。第二条命令[比较五个布线方案](examples/compare_routes.py)，输出如下。

```text
wide  ok  NEXT 8.225% -> 2.564% (lower)
slot  abstain  reference_gap on In1.Cu at (125, 76) mm
tighter  ok  receiver peak higher
segmented  abstain  load_reversal
wider  ok  receiver peak lower
```

### 2. 生成单板报告

```sh
python -m pcbphys.board examples/board/mixed.json -o run/mixed.json --html run/mixed.html --touchstone run/mixed.s2p
python -m pcbphys.board examples/board/kicad.json -o run/kicad.json --html run/kicad.html --touchstone run/kicad.s4p
```

当前源码还提供[带封装的四层板](examples/board/assembly/placed.json)。可以按 `J1.1` 这类位号和脚号选端点，直接从工程读取镀通孔、内层避空和走线。信号跨层或转弯时，可以单独评估一段有连续参考面的直线。[查看端点、自动选段与网格设置](docs/board.md)。

KiCad 工程里有重号焊盘、槽孔或弧线时，先查[物理端点和障碍位置](docs/engineering.md)。直流和磁场任务可加 `--auto-mesh 1600000`，在节点上限内重试并保留每次记录。

```sh
python -m pcbphys.board examples/board/assembly/placed.json -o run/placed.json --html run/placed.html
```

用浏览器打开 `run/mixed.html` 查看四层板，或打开 `run/kicad.html` 查看 KiCad 双线。`.s2p` 和 `.s4p` 文件分别保存二端口和四端口 S 参数。

**遇到转弯、分支或换层怎么办？** 当前源码里的 [`route`](docs/route.md) 能沿整条单端网查找可算区段，在原坐标上标出参考铜缺口和换层位置。比如[四层分支板](examples/board/assembly/tree.json)长 70.10 mm，其中 52.79 mm 可以分成 6 段计算阻抗和时延。余下部分可展开查看原因。

```sh
python -m pcbphys.board examples/board/assembly/tree.json -o run/tree.json --html run/tree.html
python -m pcbphys.board examples/board/assembly/via-route.json -o run/via-route.json --circuit --touchstone run/via-route.s2p
```

[六层试片](examples/board/assembly/via-route.json)显式给出了端口和过孔等效参数。导出的两端口响应只在这些假设下成立。实际工程缺少参数时仍可单独查看局部结果。原有 `si` 的整网判据保持不变。

<details>
<summary>嘉立创 EDA 专业版工程与电热算例</summary>

```sh
python -m pcbphys.jlceda solve examples/jlceda/step.jlc -o run/step.json --html run/step.html
python -m pcbphys.review --root examples --input examples/jlceda/review.jsonl --stats
python -m pcbphys.thermal examples/thermal/electrothermal.thermal --field -o run/thermal.json
```

`step.jlc` 是 PCBPhys 的任务文件，指定嘉立创工程、板名、网络和眼图要求。[批量检查](docs/review.md)含跨槽样例，预期退出码为 `3`。解压后打开 `artifacts/review/index.html`，可对照等宽线、线宽突变、共享电源、六层差分线和跨槽五块试板。最后一条命令输出电热算例的温度场。

</details>

## 数值验证与使用边界

![KiCad 四层板上两种线距的近端串扰曲线，实线为 PCBPhys，圆点为 openEMS 细网格结果](docs/spacing.svg)

[KiCad 双线](examples/coupling/boards/)平行 12 mm，两端按 50 Ω 匹配。净距从 0.27 mm 增加到 0.67 mm，PCBPhys 算出的近端串扰峰值从 **8.225% 降到 2.564%**，[openEMS](artifacts/coupling/reference/multiport.json) 细网格结果从 **8.545% 降到 2.636%**。两组仿真都以入射波为基准。

| 验证项目 | 结果 |
| --- | --- |
| [192 组改版比较](docs/coupling-validation.md) | 在相同的准 TEM 假设下，默认设置能判断其中 146 组的优劣，均与独立实现一致。其余 46 组未作判断。 |
| [矩形电源平面](docs/pdn-reference.md) | 与有限体积法对照 490 个复阻抗值，最大相对差约为 0.0635%。 |
| ngspice 眼图与采样窗 | 共用传输线参数。最细时间步下，三组眼图波形逐点最大差为 19.05 µV，24 个采样窗的判定一致。 |
| [C++17 与 NumPy](artifacts/pdn/adaptive.json) | 100 个合成任务中，106,258 个频点的判定和 125 个标记一致。 |
| [第三方实测数据](validation/README.md) | 用未参与拟合的 50 mm 传输线验证，0.1–6 GHz 内 S₂₁ 幅度和相位的平均绝对误差分别为 0.023 dB 和 1.60°。对 3 件未参与拟合的七匝线圈，校准后平均绝对百分比误差从 4.08% 降至 1.84%。 |

**PCBPhys 用于设计阶段的筛查和方案比较。** 公开实测数据只覆盖对应的结构和指标。项目自建试板尚无同板实测，不能据此保证其他板型的精度或完成硬件签核。

- **板型与通道。** 已有二、四、六层示例。眼图按准 TEM 模型计算，要求分段直线、连续参考面和匹配端接，未计入完整跨层通道、有源收发器与随机抖动，不能用于协议合规判定。
- **电源与辐射。** 嘉立创同板分析的投影端口限于相邻矩形平面对。[独立多边形任务](docs/planes.md)支持两面共有的内孔、反焊盘和封闭槽，要求两面的外轮廓和开孔一致。复杂封装和任意铺铜的整板全波分析超出范围，EMI 结果仅供初筛。
- **扫频与仿真时长。** 离散扫频可能漏掉窄峰。上图的 openEMS 双线仿真在约 3.75 ns 停止，剩余能量尚未降到设定的 −100 dB。

## 架构与文档导航

Python 负责读板、校验输入、调度求解和生成报告。默认使用 Python 参考实现，支持加速的命令可通过 `--core` 加载 [C++17 数值库](docs/native-core.md)。

- [使用手册](GUIDE.md) · [模块文档与 JSON Schema](docs/)
- [示例工程](examples/) · [离线报告](artifacts/) · [验证方法](docs/validation.md) · [复算步骤](docs/release.md)
- [软件检查](artifacts/quality.json) · [证据审计](artifacts/checks.json) · [贡献指南](CONTRIBUTING.md) · [反馈问题](https://github.com/Eric98712/PCBPhys/issues)

Copyright © 2026 PCBPhys contributors. 原创代码、示例和文档采用 GNU GPL v3.0 only，不提供担保。[第三方材料](THIRD_PARTY.md)保留各自许可。
