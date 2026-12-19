# 回流探针 · PCBPhys

**给 PCB 设计工具和 AI 助手用的 SI/PI 快速求解器**　[English](README.en.md) · [完整使用手册](GUIDE.md) · [下载与版本](https://github.com/Eric98712/PCBPhys/releases) · [GPL-3.0-only](LICENSE)

把一段走线收窄，接收端的眼高会下降多少？数字负载与模拟采样端共享电源时，哪个频段的干扰超过了预算？

PCBPhys 读取支持的嘉立创 EDA 专业版、KiCad 工程或显式几何，返回带单位的结果、超标位置和适用条件。可用 Python 或逐行 JSON 接入 AI 设计循环。**只读原板，标记保存在独立报告中。** 模型无法给出可靠结论时返回 `abstain` 和原因。

**开发版 · #嘉立创EDA AI生态热身赛**　[打开离线演示](artifacts/review/index.html) · [PDN 截图](artifacts/review/plane.png) · [五板复算](docs/jlceda.md) · [统一 C++17 求解器与性能](docs/native-core.md)

![四层试板的接收端眼图与超标位置。中段为 78.33 Ω，右端红圈是眼高观测点。](artifacts/review/step.png)

下载含上述文件的源码，解压后用浏览器打开 `artifacts/review/index.html`，无需安装。可切换五块合成试板、查看走线与焊盘 ID、比较九组器件假设。GitHub 文件页只显示网页源码。已发布的 [v0.6.0](https://github.com/Eric98712/PCBPhys/releases/tag/v0.6.0) 早于以下眼图、目标阻抗和嘉立创接入功能。

## 复算眼图、目标阻抗和位置

在这份源码的根目录使用 64 位 Python 3.11+。首次安装需联网或准备好依赖缓存。常规求解无需编译器、嘉立创客户端或商业软件。

```sh
python -m pip install .
python -m pcbphys.jlceda solve examples/jlceda/control.jlc -o run/control.json --html run/control.html
python -m pcbphys.jlceda solve examples/jlceda/step.jlc -o run/step.json --html run/step.html
python -m pcbphys.jlceda solve examples/jlceda/plane.jlc -o run/plane.json --html run/plane.html
python -m pcbphys.review --root examples --input examples/jlceda/review.jsonl --stats
```

| 任务 | 验收条件 | 示例结果 |
| --- | --- | --- |
| 四层等宽线 | 5 Gb/s，中心眼高 ≥ 0.94 V | 0.95954 V，通过 |
| 四层线宽突变 | 标称阻抗 50 ± 7 Ω，同一眼高要求 | 中段 78.33 Ω，眼高 0.88005 V。标出 20.32 mm 线段与远端观测点 |
| 共享电源 | 数字负载到采样端的转移阻抗 ≤ 25 mΩ | 约 13.071 MHz 处 281.41 mΩ，标出 SENSE 端口 |
| 六层内层差分 | 检查上下参考面，按差分端口测量 | 中心眼高 0.97540 V，通过 |
| 四层跨槽 | 参考铜必须覆盖信号 | L2 在 (34.29, 24.13) mm 处存在缺口，拒算眼图 |

最后一条是[逐行接口](docs/review.md)。[七条请求](examples/jlceda/review.jsonl)中有三条通过、三条超标、一条拒算，预期退出码 3。[结果样本](artifacts/review/review.jsonl)中先看 `status`，再读取 `verdict`、`metrics` 和 `markers`。接收端和电源观测点表示**在哪里测到超限**，单凭坐标无法认定根因。

## KiCad 双线耦合对照

![四层板外层平行 12 mm，两种净距的近端串扰曲线。实线来自 PCBPhys，圆点来自 openEMS 细网格。](docs/spacing.svg)

四层板的 12 mm 平行段，净距由 0.27 增至 0.67 mm。50 Ω 匹配时，快速模型的近端串扰峰值由 **8.225% 降至 2.564%**，openEMS 细网格由 **8.545% 降至 2.636%**。实线覆盖 0.25–2 GHz 的 141 个共同频点，圆点每隔 10 点显示一次。两组均为仿真。[输入板](examples/coupling/boards/) · [四端口数据](artifacts/coupling/reference/) · [复画曲线](tools/readme_figure.py)

### 复算双线对照

使用 64 位 Python 3.11 或更新版本，推荐在独立虚拟环境中安装。首次安装需要联网或已有依赖缓存。示例可离线运行，无需启动 KiCad 或安装外部场求解器。

```sh
git clone https://github.com/Eric98712/PCBPhys.git
cd PCBPhys
python -m pip install .
python examples/compare_routes.py
```

[示例程序](examples/compare_routes.py)会读取两份改版 KiCad 文件，再对三种显式走线计算同一个未知负载下的峰值。所有读数现场计算。

```text
wide  ok  NEXT 8.225% -> 2.564% (lower)
slot  abstain  reference_gap on In1.Cu at (125, 76) mm
tighter  ok  receiver peak higher
segmented  abstain  load_reversal
wider  ok  receiver peak lower
```

- **跨槽**　第二条改线在 `In1.Cu` 的 (125, 76) mm 处失去连续参考面。程序返回位置，停止对该段使用均匀传输线模型。
- **负载反转**　把连续的 12 mm 平行段拆成两段各 6 mm。接收端为 1 MΩ 并联 0.5 pF 时，远端电压峰值由 8.17% 升到 13.00%。两版都换成 5 pF 时，峰值由 2.10% 降到 1.52%。这组结果按开路源幅值归一化，频带为 1.85–2.15 GHz。[查看反例与端接](docs/loads.md)

**只想看图**　下载[完整发布包](https://github.com/Eric98712/PCBPhys/releases/download/v0.6.0/PCBPhys-0.6.0.zip)，解压后用浏览器打开 `artifacts/coupling/index.html`。可切换 195 个预计算布局、改变接收端、查看高阻漏峰，或复制当前 JSON 请求。GitHub 文件页显示 HTML 源码。

## 接到你的工具里

固定基准设计、频带、材料和负载，进程启动一次。每行只发送一个候选的 ID 和几何，读回一行结果。下面的例子比较同一接收端在 0.5–5 pF 范围内的改线效果。

```sh
python -m pcbphys.feedback.stream examples/coupling/contiguous.json --load examples/coupling/loads/band.load --input examples/coupling/candidates/sections.jsonl --stats
```

去掉 `--input` 即可从标准输入持续接收请求。仅在 `status=ok` 时读取 `result.metrics.direction`。本例包含一次弃权，预期退出码为 3。全部判定为 0，输入无效为 2。[请求](examples/coupling/candidates/sections.jsonl) · [完整响应](artifacts/coupling/candidates/sections.jsonl) · [Python API 与字段说明](docs/candidates.md)

| 你要比较什么 | 入口和输出 |
| --- | --- |
| 单端或差分眼图 | [`pcbphys.eye`](docs/eye.md) 输出 PRBS7 NRZ 的两 UI 眼图、眼高、眼宽、采样余量和阻抗超标段 |
| 电源平面对与去耦 | [`pcbphys.pdn`](docs/pdn.md) 输出多端口复阻抗、自阻抗和转移阻抗曲线、目标比及超标采样频段 |
| 嘉立创工程与批量反馈 | [`pcbphys.jlceda`](docs/jlceda.md) 读取 `.eprj3` 与 `.epcb2`，[`pcbphys.review`](docs/review.md) 混合接收眼图和 PDN 任务 |
| 阻抗、反射、耦合和采样 | [`si`](docs/si.md) 与 [`coupling`](docs/coupling.md) 计算截面、TDR、近远端串扰、指定采样窗和二端口或四端口 S 参数 |
| 供电压降、共地误差、Kelvin 取样 | [`solve`](docs/contract.md) 与 [`ranges`](docs/ranges.md) 计算直流端口电阻、功耗、有符号电压及电流范围内的最坏值 |
| 参考面开槽、换层和回流孔 | [`loop`](docs/loop.md) 与 [`transition`](docs/multilayer.md) 提供局部回流估计、参考面和残桩检查 |
| 器件参数缺失 | [`pcbphys.loads`](docs/loads.md) 复用四端口，比较同一未知并联 RC 或无源单端负载下的两版传递 |
| 批量任务与独立数据 | [`pcbphys.stream`](docs/stream.md) 混合评测多类任务，用 [`pcbphys.s4p`](docs/s4p.md) 对照外部四端口数据 |

## 用一个 C++17 库评测连续改版

固定叠层与材料，只改某一段的宽度或长度，可以复用其余截面和通道。只移动采样窗时，直接读取已通过检查的三组波形。改动板文件后，按内容重新核对网络、参考面和几何。结果仍会标出缺口、超标段或观测点。

已安装项目和 C++17 编译器后，在源码根目录运行。第一条允许下载并校验 Eigen 3.4.0 头文件。有本地副本时改用 `--eigen DIR`。下例按 Windows 编写，其他平台使用构建输出的库路径。

~~~sh
python tools/build_core.py --fetch-eigen
python -m pcbphys.stream --core build/core/pcbphys_core.dll --root examples --input examples/sampling-windows.jsonl --stats
~~~

[统一入口与计时](docs/native-core.md)覆盖直流稀疏有限元、二维截面、RLGC、传输线级联、阶跃、TDR、串扰、未知端接和模拟采样。省略 `--core` 可用 Python 参考实现。另有[直接调用 C++](native/core/examples/line.cpp)的示例。原始记录按[通道](artifacts/core/signal.json)、[截面](artifacts/core/field.json)、[负载](artifacts/core/loads.json)、[直流](artifacts/core/dc.json)分开。进程内计时不包含传输，原有常驻进程的[几何](artifacts/coupling/candidates-timing.json)与[负载](artifacts/coupling/loads-timing.json)记录另计往返开销。

## 速度与可信度

- **眼图与 S 参数**　[通道计算](docs/native-si.md)从截面参数得到二端口或四端口响应及完整 PRBS7 波形。使用统一库时，首次截面的二维场解也由 C++ 完成。[嘉立创往返计时](docs/review.md)包含读板、求解与 JSON 传输。
- **自适应扫频**　[六组 PDN 测试](docs/native.md)分别记录复用与重建几何的开销。五端口 587 点的摘要评测从 7.84 ms 降到 2.27 ms，每次重建几何为 10.62 → 4.55 ms。
- **独立 C++ 求解**　[`pcbphys::sweep`](native/pdn/adaptive.hpp) 无需 Python 即可从几何、材料和支路参数得到峰值、超标频段和观测坐标。[100 个合成任务](artifacts/pdn/adaptive.json)的判定与 NumPy 一致，共核对 106,258 次逐点判限和 125 个标记。[独立程序](artifacts/pdn/standalone.json)还比较了九组电容和安装电感假设。上述对照尚未覆盖实板测量。
- **适用范围**　已覆盖两层、四层和六层试样。直流模型假设等温欧姆导电。眼图采用连续参考面上的直线准 TEM 通道和匹配端接，未包含真实收发器、随机抖动或协议合规判定。PDN 限于完整重合的相邻矩形平面对和显式端接。嘉立创适配器目前面向受控试样，不能直接求解带复杂封装、过孔和任意铺铜的整板。
- **新模型复核**　[眼图与 ngspice 对照](docs/eye.md)共用提取出的传输线参数，最细档三例波形逐点最大差 19.05 µV。[PDN 与独立有限体积网格对照](docs/pdn-reference.md)包含 490 个复阻抗值，最大相对差约 0.0635%。两项均未做对应实板测量。
- **独立数值对照**　在[固定的 192 项改版比较](docs/coupling-validation.md)中，默认设置给出 146 项方向，均与共享准 TEM 假设的独立数值解同向。46 项弃权中，加密后新增 3 项同向。另有 ngspice 及 24 次 openEMS 端口激励对照。
- **证据边界**　三维试样保留端头，达到约 3.75 ns 时限时尚未满足 −100 dB 剩余能量判据。离散扫频可能遗漏窄峰。项目含[第三方公开测量复算](validation/README.md)，上图这组双线尚无实板测量。请勿把数值一致率当成硬件准确率或签核结论。

## 复现与贡献

[安装和复算](docs/release.md) · [软件测试](artifacts/quality.json) · [数值核对](artifacts/checks.json) · [贡献指南](CONTRIBUTING.md) · [反馈问题](https://github.com/Eric98712/PCBPhys/issues)

Copyright © 2026 PCBPhys contributors. 原创代码、示例和文档采用 [GNU GPL v3.0 only](LICENSE)，不提供担保。第三方数据保留各自的[许可与出处](THIRD_PARTY.md)。
