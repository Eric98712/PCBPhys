# 回流探针 · PCBPhys

**给 PCB 设计工具和 AI 助手用的 SI/PI 快速求解器**　[English](README.en.md) · [完整使用手册](GUIDE.md) · [下载与版本](https://github.com/Eric98712/PCBPhys/releases) · [GPL-3.0-only](LICENSE)

把两条线拉开 0.4 mm，串扰能降多少？如果接收端的输入电容拿不到，改线建议还可靠吗？

PCBPhys 从 KiCad 版图或显式几何提取无源模型，返回带单位的物理量、两版的差异和可定位的原因。通过 Python 或逐行 JSON 接入设计循环。模型无法分辨优劣时，保留原因并返回 `abstain`。

![四层板外层平行 12 mm，两种净距的近端串扰曲线。实线来自 PCBPhys，圆点来自 openEMS 细网格。](docs/spacing.svg)

四层板的 12 mm 平行段，净距由 0.27 增至 0.67 mm。50 Ω 匹配时，快速模型的近端串扰峰值由 **8.225% 降至 2.564%**，openEMS 细网格由 **8.545% 降至 2.636%**。实线覆盖 0.25–2 GHz 的 141 个共同频点，圆点每隔 10 点显示一次。两组均为仿真。[输入板](examples/coupling/boards/) · [四端口数据](artifacts/coupling/reference/) · [复画曲线](tools/readme_figure.py)

## 第一次运行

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
| 阻抗、反射、耦合和采样 | [`si`](docs/si.md) 与 [`coupling`](docs/coupling.md) 计算截面、TDR、近远端串扰、指定采样窗和二端口或四端口 S 参数 |
| 供电压降、共地误差、Kelvin 取样 | [`solve`](docs/contract.md) 与 [`ranges`](docs/ranges.md) 计算直流端口电阻、功耗、有符号电压及电流范围内的最坏值 |
| 参考面开槽、换层和回流孔 | [`loop`](docs/loop.md) 与 [`transition`](docs/multilayer.md) 提供局部回流估计、参考面和残桩检查 |
| 器件参数缺失 | [`pcbphys.loads`](docs/loads.md) 复用四端口，比较同一未知并联 RC 或无源单端负载下的两版传递 |
| 批量任务与独立数据 | [`pcbphys.stream`](docs/stream.md) 混合评测多类任务，用 [`pcbphys.s4p`](docs/s4p.md) 对照外部四端口数据 |

## 速度与可信度

在 Windows 11、i5-12490F、Python 3.13.9、线性代数库单线程下，常驻进程逐条收发。以下为本机中位往返时间，不含启动与基准建模。前三项每组 32 个不同候选、61 个频点。第四项固定两版，仅更换接收端条件，共 100 次、161 个频点。

| 改动 | 中位时间 |
| --- | ---: |
| 移动平行段，复用截面 | 8.20 ms |
| 改净距，重算截面 | 63.13 ms |
| 改净距并检查连续 RC 范围 | 73.67 ms |
| 仅修改接收端电容范围 | 1.77 ms |

同时检查裸铜和假设阻焊、将截面分辨率加倍并比较 RC 时，中位数为 957.26 ms。[几何计时](artifacts/coupling/candidates-timing.json) · [负载计时](artifacts/coupling/loads-timing.json)

- **适用范围**　已覆盖两层、四层和六层试样。KiCad 文件需保存可靠的叠层和铺铜。直流模型假设等温欧姆导电。双线模块针对局部平行直线和连续理想参考面，使用无损准 TEM 模型。未实现任意整板全波求解、宽带 PDN 目标阻抗、完整眼图、自动布线或稳压器闭环设计。
- **独立数值对照**　在[固定的 192 项改版比较](docs/coupling-validation.md)中，默认设置给出 146 项方向，均与共享准 TEM 假设的独立数值解同向。46 项弃权中，加密后新增 3 项同向。另有 ngspice 及 24 次 openEMS 端口激励对照。
- **证据边界**　三维试样保留端头，达到约 3.75 ns 时限时尚未满足 −100 dB 剩余能量判据。离散扫频可能遗漏窄峰。项目含[第三方公开测量复算](validation/README.md)，上图这组双线尚无实板测量。请勿把数值一致率当成硬件准确率或签核结论。

## 复现与贡献

[安装和复算](docs/release.md) · [软件测试](artifacts/quality.json) · [数值核对](artifacts/checks.json) · [贡献指南](CONTRIBUTING.md) · [反馈问题](https://github.com/Eric98712/PCBPhys/issues)

Copyright © 2026 PCBPhys contributors. 原创代码、示例和文档采用 [GNU GPL v3.0 only](LICENSE)，不提供担保。第三方数据保留各自的[许可与出处](THIRD_PARTY.md)。
