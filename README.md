# 回流探针 · PCBPhys

**面向 AI 设计循环与开源 EDA 的 PCB 快速物理评测器**

[English](README.en.md) · [v0.7.0 完整包](https://github.com/Eric98712/PCBPhys/releases/download/v0.7.0/PCBPhys-0.7.0.zip) · [快速上手](#快速上手) · [AI 接入](#接入-ai-设计循环) · [使用手册](GUIDE.md) · [验证记录](docs/v0.7.md) · [GPL-3.0-only](LICENSE) · #嘉立创EDA AI生态热身赛

把 12 mm 的平行走线拆成两段，远端干扰会降低吗？在下面的算例中，接收端为 0.5 pF 时，干扰峰值**上升约 59%**。换成 5 pF，同一次改线让峰值**下降约 28%**。

PCBPhys 读取嘉立创 EDA 专业版、KiCad 或显式几何，把铜皮、走线和过孔建模为无源网络。AI 通过 Python 或逐行 JSON 提交布局布线候选，获得信号完整性、电源完整性、回流和温升的定量结果。当参考面中断或负载改变优劣顺序时，求解器会**给出原因并拒判**（`abstain`）。原板只读，超标位置写入独立报告。

![四层试板的 SPI 时钟线中段为 78.33 Ω，接收眼高 0.880 V，2 A 压降 36.9 mV，采样端转移阻抗峰值 281.4 mΩ。](docs/board-feedback.svg)

在这块四层合成试板上，C++17 后端读板并完成四项分析的本机中位耗时为 **84.70 ms**。`status=ok` 表示计算完成，`verdict=fail` 表示设计未达标。这里四项都超限，共有 7 处标记。

[报告预览](docs/mixed.png) · [原始数据](artifacts/physics/mixed.json) · 解压后打开 `artifacts/physics/mixed.html`。图中各层叠放，线宽放大。

| 设计环节 | 要回答的问题 | 典型用途 |
| --- | --- | --- |
| EDA 规则检查 | 间距、连接、孔径是否满足设定规则？ | 排除几何与连接违规 |
| **PCBPhys** | 在相同激励、负载和预算下，哪次改动有可分辨的收益？ | 反复比较候选，保留超限与拒算证据 |
| 3D 全波与台架测量 | 有限平面、端头、封装和真实器件会引入多大偏差？ | 复核关键结构，检验模型假设 |

## 两种容易误判的改线决策

**A · 同一个接收端，哪版干扰更小？** 保持两条线的总长分别为 50 mm 和 80 mm，净距为 0.27 mm。把 12 mm 平行段拆成两个 6 mm 段，中间 16 mm 按理想隔离建模。每行的两版共用一个负载。表中给出受扰端电压与开路源幅值之比的峰值，频带为 1.85–2.15 GHz，共 61 点。

| 接收端 | 连续 12 mm | 两段各 6 mm | 改版后的远端干扰 |
| --- | ---: | ---: | --- |
| 1 MΩ 并联 0.5 pF | 8.17% | 13.00% | 增大 |
| 1 MΩ 并联 2 pF | 8.25% | 6.02% | 减小 |
| 1 MΩ 并联 5 pF | 2.10% | 1.52% | 减小 |

电容改变反射相位，两段耦合产生的电压可能相加，也可能抵消。只知道电容落在 0.5–5 pF 时，PCBPhys 返回 `load_reversal`，保留两种相反工况，整体方向留空。[频带与端接](docs/loads.md) · [逐点结果](artifacts/coupling/loads.json)

![左图的两条改版曲线交叉。右图中，0.30 mm 线距在约 2.79 pF 处超过 1 mV 预算，三处空心圆均在预算内。](docs/receiver-sweeps.svg)

**B · 参数有偏差时，还能满足采样预算吗？** 换一组模拟采样线，检查 3.15–3.25 ns 内的最坏干扰。0.30 mm 线距在 2、5、10 pF 下都满足 1 mV 预算。把 2–10 pF 作为连续范围搜索，约 2.79 pF 处却达到 **1.056 mV**。线距增至 0.80 mm，整个范围的最坏值降到 **0.394 mV**。[区间与电路对照](artifacts/stream/caprange-check.json)

按整个电容范围的最坏值选，宽间距胜出。若接收端恰好是 5 pF，反而是窄间距的误差更小。

**没有厂商模型时怎么办？** 先提取板级端口响应，把接收端留作变量。已知 RC 范围就比较同一负载下的候选，只知道端口无源时可在指定频点检查允许的反射范围。拿到实测 S1P 后可拟合单谐振模型。随包器件库含一个有公开依据的直流分流器和五个假设模型，程序不会猜测缺失的封装寄生。

## 快速上手

建议使用独立的 64 位 Python 3.11+ 虚拟环境。首次安装需要联网或已有依赖缓存。以下示例可离线运行，无需安装 EDA 客户端、外部场求解器或 C++ 编译器。

```sh
git clone https://github.com/Eric98712/PCBPhys.git
cd PCBPhys
python -m pip install .
python -m pcbphys.board examples/board/mixed.json -o run/mixed.json --html run/mixed.html --touchstone run/mixed.s2p
python examples/compare_routes.py
```

打开 `run/mixed.html` 查看[四层试板](examples/board/mixed.json)的曲线和标记。最后一条命令[现场比较五个候选](examples/compare_routes.py)，输出如下。

```text
wide  ok  NEXT 8.225% -> 2.564% (lower)
slot  abstain  reference_gap on In1.Cu at (125, 76) mm
tighter  ok  receiver peak higher
segmented  abstain  load_reversal
wider  ok  receiver peak lower
```

`slot` 的缺口位于 KiCad 的 `In1.Cu`。程序给出坐标，停止沿用连续参考面模型。若要估算矩形槽引入的局部额外电感，可另跑局部回流模型。

## 接入 AI 设计循环

### 每次只发一份候选板

启动[常驻比较器](docs/candidates.md)，固定基准、频带和近端串扰指标。所有候选都和原版比较，上一条结果不会改变下一条的基准。

```sh
python -m pcbphys.feedback.stream examples/coupling/partial-4.json --boards examples/coupling/boards --metric next
```

向标准输入每次写一行 UTF-8 JSON 并刷新，从标准输出读一行。下面是两条输入和对应回复的字段摘录，回复已换行以便阅读。

```jsonl
{"id":"wider-gap","board":"partial-4-wide.kicad_pcb"}
{"id":"slot","board":"partial-4-slot.kicad_pcb"}
```

```json
{
  "id": "wider-gap", "status": "ok",
  "result": {
    "metric": "next", "units": "1", "metrics": {"direction": "lower"},
    "scenarios": [{
      "baseline": {"readout": {"value": 0.08225380524110242}},
      "candidate": {"readout": {"value": 0.025635759042524606}}
    }]
  }
}
```

```json
{
  "id": "slot", "status": "abstain",
  "result": {
    "metrics": null, "reasons": ["candidate_abstained"],
    "scenarios": [{"candidate": {
      "reasons": ["reference_gap"], "affected_reference": "In1.Cu",
      "coordinates_mm": [125.0, 76.0]
    }}]
  }
}
```

只有 `ok` 才读取 `result.metrics.direction`。这里 `next` 的读数是无量纲幅值比，0.02564 约为 2.56%。拒算时保留原因、坐标或负载反例。对报告中的 `markers`，要区分超标线段和观测端口，后者只说明在哪里测到超限。

<details>
<summary>Python 接口、批处理与退出码</summary>

```python
import json
from pathlib import Path
from pcbphys.feedback.stream import CandidateStudy

base = Path("examples/coupling")
study = CandidateStudy(
    json.loads((base / "partial-4.json").read_bytes()),
    base_dir=base,
    boards=base / "boards",
    metric="next",
)
for line in (base / "candidates/boards.jsonl").read_bytes().splitlines():
    row = study.evaluate(line)
    result = row["result"]
    if row["status"] == "ok":
        print(row["id"], result["metrics"]["direction"])
    elif row["status"] == "abstain":
        print(row["id"], result["reasons"])
    else:
        print(row.get("id"), row["error"])
```

[请求 Schema](docs/feedback.stream.request.schema.json) · [回复 Schema](docs/feedback.stream.result.schema.json) · [附相反工况的回复](artifacts/coupling/candidates/sections.jsonl)

用 `--input` 从文件读取，`--stats` 将统计信息写到标准错误。以下两批都含拒算，预期退出码为 3。

```sh
python -m pcbphys.feedback.stream examples/coupling/contiguous.json --load examples/coupling/loads/band.load --input examples/coupling/candidates/sections.jsonl --stats
python -m pcbphys.review --root examples --input examples/jlceda/review.jsonl --stats
```

| 退出码 | `feedback.stream` 与 `review` |
| --- | --- |
| 0 | 全部完成，仍可能超出预算 |
| 3 | 输入有效，至少一条拒算 |
| 2 | 输入无效或批次为空 |

</details>

### 混合评测一批物理任务

```sh
python -m pcbphys.physics --root examples examples/physics.jsonl
```

[8 条请求](examples/physics.jsonl)覆盖 7 类任务。省略最后的输入文件即可常驻。这个入口逐行报告错误，进程退出码 0 也要检查[每条回复](artifacts/physics/responses.jsonl)。`status=ok` 表示完成计算，设置了预算的任务还要看 `result.verdict`。同板任务返回 `partial` 时逐项读取 `result.analyses`，不要把缺失的量填成零。

## 从信号到供电的三个工程案例

### 嘉立创 EDA 专业版的五块试板

解压后用浏览器打开 `artifacts/review/index.html`，可切换试板、定位走线与焊盘，或比较九组器件假设。

| 试板 | 设计约束 | 计算结果 |
| --- | --- | --- |
| 四层等宽线 | 5 Gb/s，中心眼高 ≥ 0.94 V | 0.960 V，通过 |
| 四层线宽突变 | 同一眼高要求，阻抗 50 ± 7 Ω | [中段 78.33 Ω，眼高 0.880 V](artifacts/review/step.png)，同时标出 20.32 mm 窄段和接收端 |
| 共享电源 | 负载到采样端的转移阻抗 ≤ 25 mΩ | [SENSE 端约 13.07 MHz 处达到 281.4 mΩ](artifacts/review/plane.png) |
| 六层内层差分 | 2.5 Gb/s，L3 信号参考 L2 与 L4 | 中心眼高 0.975 V，通过 |
| 四层跨槽 | 通道需要连续参考铜 | L2 在 (34.29, 24.13) mm 处缺铜，拒算眼图 |

[逐行回复](artifacts/review/review.jsonl) · [S2P](artifacts/physics/mixed.s2p) · [S4P](artifacts/physics/kicad.s4p)

### KiCad 双线，快速模型与 openEMS 对照

![四层 KiCad 板在两种净距下的近端串扰。实线为 PCBPhys，圆点为 openEMS 细网格结果。](docs/spacing.svg)

12 mm 平行段的净距从 0.27 增至 0.67 mm，50 Ω 匹配时，近端串扰峰值从 **8.225% 降至 2.564%**。openEMS 细网格对应 **8.545% → 2.636%**。两组均为仿真，按入射波归一化。0.25–2 GHz 共 141 个对照频点，图中每十点标一个圆点。[输入板](examples/coupling/boards/) · [四端口数据](artifacts/coupling/reference/)

### 电源板上的电流如何随温度重新分配

![两条并联铜带承担 8 A。铜带 A 额外加热 100 mW，稳态温度场峰值 58.21 °C，铜带 B 的电流增加约 64 mA。](docs/copper-heating.svg)

两条[并联铜带](examples/thermal/electrothermal.thermal)共承担 8 A，A 支路额外加热 100 mW。铜温上升后，求解器更新电阻、重算分流，再把焦耳热送回热模型。达到稳态后，B 支路从 **3.922 A 增至 3.986 A**。两条铜带和跨接电阻的总焦耳热增加约 8.8 mW。

<details>
<summary>复算温度场，以及三个容易遗漏的物理问题</summary>

```sh
python -m pcbphys.thermal examples/thermal/electrothermal.thermal --field -o run/thermal.json
```

- **采样参考点的极性。** 在[共享铜面的解析算例](docs/analog.md)中，从 B 端注入 1 A，近端偏移 −31.68 µV，远端 +7.98 µV。只看绝对值会丢掉极性。
- **误差出现的时刻。** [另一组采样试验](docs/sampling.md)中，接收电容从 2 增至 10 pF，全程峰值从 68.58 降至 31.55 mV，1.95–2.05 ns 窗内的最坏干扰却从 0.020 增至 1.594 mV。
- **多加一个地孔是否值得。** 单地孔改对称双孔，两种边界下的局部电感改善分别为 0.241 和 0.192 nH。要求至少改善 0.05 nH 时方向一致，要求 [0.22 nH](artifacts/loop/via-uncertain.json) 时拒判。

</details>

## 求解器与接口

```mermaid
flowchart LR
    A["嘉立创 · KiCad · JSON"] --> B["提取几何与端口<br/>检查模型适用性"]
    B --> C["Python 或 C++17<br/>复用截面、网格与通道"]
    C --> D["核对数值变化<br/>比较工况与预算"]
    B -->|结构不支持| E["拒算原因与位置"]
    D -->|方向无法分辨| E
    D --> F["指标与标记<br/>JSON · HTML · S2P / S4P"]
```

| 工程问题 | 入口 | 核心输出 |
| --- | --- | --- |
| 哪些网值得检查 | [`board`](docs/board.md) · [`jlceda`](docs/jlceda.md) | 候选网与理由、板文件摘要、对象 ID、坐标 |
| 反射和眼图余量 | [`si`](docs/si.md) · [`eye`](docs/eye.md) | 截面阻抗、RLGC、S 参数、阶跃、TDR、PRBS7 眼高与眼宽 |
| 串扰与敏感采样线 | [`coupling`](docs/coupling.md) · [`caprange`](docs/caprange.md) | 互容与互感、NEXT/FEXT、采样窗极值和达到该值的电容 |
| 直流、共地与 Kelvin 取样 | [`solve`](docs/contract.md) · [`ranges`](docs/ranges.md) | 压降、铜耗、电流密度、有符号误差及电流区间最坏值 |
| 回流与换层 | [`loop`](docs/loop.md) · [`transition`](docs/multilayer.md) | 开槽增量电感、孔筒段外电感、回流孔分流、参考层和残桩检查 |
| 电源平面与去耦 | [`pdn`](docs/pdn.md) · [`planes`](docs/planes.md) | 多端口自阻抗与转移阻抗、目标超限频段、谐振峰对 R/L/C 的灵敏度 |
| 稳态热与电热反馈 | [`thermal`](docs/thermal.md) | 分层温度场、热阻矩阵、热点与电流重分布 |
| 地弹与 EMI 风险 | [`bounce` / `emi`](docs/transients.md) | 给定 R/L 和激励下的地弹峰值，小回路和短共模导体的远场估计 |
| 负载或器件参数不全 | [`loads`](docs/loads.md) · [`devices`](docs/devices.md) | 同一未知负载下的比较、标注来源的模型卡、S1P 单谐振拟合 |
| 外部数据与误差校准 | [`s4p`](docs/s4p.md) · [`calibration`](docs/calibration.md) | 外部四端口对照、分组留出误差、逐件残差与外推拒绝 |

## 速度与复用

**只改电流。** 直流求解器从分层铜面和孔壁提取端口阻抗矩阵 $Z$ 与采样传递矩阵 $H$。固定铜形、材料、端接和探针后，换一组电流 $I$ 就能计算压降 $ZI$、采样偏移 $HI$ 和总耗散 $I^{\mathsf{T}} Z I$。共享回流试片完整提取约 1.22 s。复用矩阵评测同一块板的 [10 万组电流](artifacts/throughput.json)用时 **33.2 ms**，其中 82,528 组通过数值检查，其余拒算。

**改几何。** 二维场解给出截面参数，传输线级联得到通道响应。64 段等分通道改一段长度，可复用 63 段，只重做 6 次合并。改线宽须重算该截面，换板须核对连接与参考面。[统一 C++17 库](docs/native-core.md)负责主要数值计算，Python 负责工程解析、调度、校准和报告。

| 本机任务 | Python 参考 | C++17 加速 | 计时条件 |
| --- | ---: | ---: | --- |
| [只移动采样窗](artifacts/core/signal.json) | 1.085 ms | **0.834 ms** | 固定通道，31 次 |
| 改一段线宽 | 20.24 ms | **14.82 ms** | 复用其余结构，31 次 |
| [五端口 PDN，587 点](artifacts/pdn/backend.json) | 8.00 / 10.83 ms | **2.31 / 4.75 ms** | 复用 / 重建几何，各 61 次 |
| [嘉立创同板四项](artifacts/physics/reference.json) | 111.37 ms | **84.70 ms** | 含读板，5 次 |
| KiCad 双线四端口与直流 | 333.35 ms | **109.86 ms** | 含读板，5 次 |
| 六层供电结构稳态电热 | 15.95 s | **4.81 s** | 含网格与迭代，单次 |

特定试片，Windows x86-64，单线程线性代数。表内多次计时取预热后中位数，排除进程启动和输出写盘。[逐行往返时间](docs/review.md)另计。

<details>
<summary>启用 C++17 加速或直接调用原生库</summary>

```sh
python tools/build_core.py --fetch-eigen
python -m pcbphys.physics --core build/core/pcbphys_core.dll --root examples examples/physics.jsonl
```

第一条命令允许下载并校验 Eigen 3.4.0。已有头文件可用 `--eigen DIR`。Linux 和 macOS 使用构建输出的库路径，省略 `--core` 走 Python 参考实现。也可使用 C++17 和 C99 接口，见[独立调用示例](native/core/examples/line.cpp)。

</details>

## 哪些结论有独立证据

| 证据类型 | 对照对象 | 已观察到的结果 |
| --- | --- | --- |
| 独立数值实现 | [192 项改版比较](docs/coupling-validation.md)，共享准 TEM 假设 | 默认 146 项给出方向，全部同向。46 项拒判中，加密后另有 3 项同向 |
| 三维仿真 | [24 次 openEMS 端口激励](artifacts/coupling/reference/multiport.json) | 两种净距、三档网格，细网格与快速模型均显示增大净距后近端串扰降低 |
| 电路仿真 | ngspice 眼图与采样窗 | 共用提取参数。最细档三例眼图波形最大差 19.05 µV，24 个采样窗预算结论一致 |
| 独立空间离散 | [矩形 PDN 有限体积解](docs/pdn-reference.md) | 490 个复阻抗值的最大相对差约 0.0635% |
| 后端一致性 | [C++ 与 NumPy 扫频](artifacts/pdn/adaptive.json) | 100 个合成任务，共 106,258 次逐点判限、125 个标记一致 |
| 第三方实测 | 印制线圈按匝数整组留出 | 留出 7 匝组的 3 件样本，平均绝对百分比误差从 4.08% 降至 1.84%。拟合用的 3 匝组误差反而上升 |
| 第三方实测 | [公开 mTRL 套件](validation/README.md)留出 50 mm 线 | 0.1–6 GHz 内 S₂₁ 幅度与包裹相位的平均绝对误差为 0.023 dB、1.60° |

### 使用边界

- **实板证据有限。** 公开测量只检验对应结构和观测量。项目自建试板尚无同板实测，不提供跨板型精度保证或硬件签核。
- **几何有适用条件。** 已覆盖二、四、六层试样。关键网筛选只提供候选，端口、叠层、铜厚和激励须确认。嘉立创适配面向受控结构，复杂封装和任意铺铜的全板分析超出范围。
- **通道有明确假设。** 眼图采用连续参考面上的分段直线准 TEM 模型和匹配端接，未含完整跨层通道、有源收发器、随机抖动或协议合规判定。
- **电源平面与辐射。** 同板投影端口限于嘉立创相邻矩形平面对。独立多边形任务要求一对同轮廓无孔平面。灵敏度只说明局部变化，EMI 估计只供筛查。
- **离散扫频可能漏峰。** 上述 openEMS 双线试样保留端头，约 3.75 ns 时停止，尚未达到 −100 dB 剩余能量判据。

[复算方法](docs/release.md) · [软件检查](artifacts/quality.json) · [证据审计](artifacts/checks.json) · [贡献指南](CONTRIBUTING.md) · [反馈问题](https://github.com/Eric98712/PCBPhys/issues)

Copyright © 2026 PCBPhys contributors. 原创代码、示例和文档采用 GNU GPL v3.0 only，不提供担保。[第三方材料](THIRD_PARTY.md)保留各自许可。
