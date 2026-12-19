# PCBPhys 0.6 · 信号完整性快速评测

[打开离线实验台](../artifacts/si/index.html) · [采样窗口](../artifacts/stream/index.html) · [示例文件](../examples/si/) · [截面与端口](si-physics.md) · [验证与数据](si-validation.md) · [KiCad 输入边界](si-board.md)

四层、六层板可用 `stackup="from_board"` 按实际相邻参考面截取线路。详见[叠层、参考识别与通孔检查](multilayer.md)。

两条走线不等宽、端点错开、只在部分区间平行，或想先看不依赖端接的互容与互感时，使用[双线耦合模块](coupling.md)。本页的 `si` 命令保留单线、等宽对称双线和受扰端电路的功能。

本模块把连续参考平面上的走线转换为无源二端口或四端口网络。可以比较线宽、长度、间距和受扰端电路的影响。**只有 `status=ok` 且质量检查通过的数值才可参加模型内排序**。这是一套设计筛选工具。生产偏差、器件动态行为、三维不连续和跨板型硬件误差仍需独立验证。

离线页的“电路复核”可切换反射、远端串扰和高阻采样端，查看与 [ngspice 的逐点差异](../artifacts/si/reference/ngspice.json)。两套算法共用截面参数。另一个“实测对照”页使用[公开 VNA 数据](../validation/measurements/mtrl/)，可分开判断模型误差与算法差异。

遇到参考面开槽时，本模块继续拒绝输出普通传输线 S 参数。可将同一块 [split 试样](../examples/si/boards/split.kicad_pcb)交给[回流探针](loop.md)，单独计算局部外电感增量。[查看两种模型的适用范围](../artifacts/loop/index.html)。

## 先跑一个例子

在项目根目录打开 PowerShell。已安装对应版本可直接用 `pcbphys`。下面的独立环境只安装运行依赖，首次安装可能需要联网。

~~~powershell
python -m venv .venv-run
$py = ".\.venv-run\Scripts\python.exe"
& $py -m pip install .
& $py -m pcbphys si examples/si/step.json -o run/step.json --touchstone run/step.s2p
& $py -m pcbphys si examples/si/pair.json -o run/pair.json --touchstone run/pair.s4p
& $py -m pcbphys si examples/si/sampling.json -o run/sampling.json
& $py -m pcbphys si-compare examples/si/pair.json examples/si/wide.json examples/si/compare.json -o run/compare.json
& $py -m pcbphys si-batch examples/si/pair-wide.json examples/si/batch.json -o run/batch.json
& $py -m pcbphys si examples/si/split.json -o run/split.json
~~~

最后一个例子应返回退出码 **3**。它刻意跨过参考面开槽。退出码 0 表示当前结果通过声明的模型与数值检查，2 表示输入无效或文件错误，3 表示证据不足、模型越界或比较未定。错误写入 stderr，JSON 结果写入指定文件或 stdout。若指定 Touchstone 路径，只有成功时才写入。失败时旧文件可能仍在，必须检查退出码和文件头中的报告摘要。

在常驻 Python 进程中可避免重复启动和载入库。板文件路径相对于任务 JSON 的目录解析。

~~~python
from pathlib import Path
from pcbphys.si import solve_file
from pcbphys.si.export import accepted_arrays

root = Path("examples/si")
report = solve_file(root / "pair.json")
if report["status"] == "ok":
    f_hz, S = accepted_arrays(report)
    print(report["metrics"]["fext_peak_v"] * 1000, "mV")
    print(abs(S[:, 3, 0]).max())
else:
    print(report["quality"])
~~~

## 直接从结果回答工程问题

| 设计任务 | 输入和报告 | 预期现象 |
|---|---|---|
| 宽度变化反射 | [收窄段](../examples/si/step.json) · [等宽对照](../examples/si/control.json) · [比较](../artifacts/si/reflection.json) | 50 mm 线中间 20 mm 从 0.40 mm 收至 0.20 mm。0–6 GHz 内反射幅度峰值由 0.050 升至 0.376 |
| 耦合线 | [0.30 mm 间距](../artifacts/si/pair.json) · [0.80 mm 间距](../artifacts/si/wide.json) · [工况对照](../artifacts/si/compare.json) | 1 V 入射、280 ps 上升时间，远端串扰峰值约 43.3 与 18.6 mV |
| 高阻采样端 | [原设计](../artifacts/si/sampling.json) · [加宽间距](../artifacts/si/sampling-control.json) · [端接对照](../artifacts/si/sampling-compare.json) | 近端 50 Ω，远端 1 MΩ 并联 5 pF。远端干扰峰值约 47.9 与 20.6 mV |
| 带状线 | [均匀介质试验](../artifacts/si/stripline.json) | 偶、奇模传播时间相同。实际单端端接仍影响远端串扰 |
| 传输损耗 | [光滑铜与介质假设](../examples/si/lossy.json) · [结果](../artifacts/si/lossy.json) | 明确提供电阻率、等效电流面数、参考回路损耗系数和介质损耗角正切 |
| 评价顺序翻转 | [比较设置](../examples/si/reversal.json) · [结果](../artifacts/si/reversal.json) | 0.40 mm 和 0.32 mm 两条线在不同介电常数下互有优劣，整体拒绝排序 |
| 地平面开槽 | [原板](../examples/si/boards/split.kicad_pcb) · [定位结果](../artifacts/si/split.json) | 设计规则通过，板上 (125, 76) mm 处缺少参考铜。无 S 参数输出 |

全部数值是给定叠层和端接下的模拟。上述 1 V 是在给定阻抗上定义的入射波幅度。用匹配的戴维南源实现 1 V 入射需要 2 V 开路阶跃。上升时间采用高斯阶跃的 10% 到 90%。示例中 ADC 位置仅用无源小信号负载表示，结果没有给出实际 ADC 码值。

## JSON 和调用约定

[任务](si.task.schema.json) · [结果](si.result.schema.json) · [批量输入](si.batch.schema.json) · [配对比较输入](si.compare.schema.json)。执行 `pcbphys si-schema task` 可导出，也可以将最后一项改为 `result`、`batch` 或 `compare`。跨字段约束由输入模型和运行时校验执行。字段名携带单位。

- `stackup` 指定介质厚度、铜厚、相对介电常数和结构。微带线铜厚外侧为空气。带状线的上下介质厚度各为 `height_mm`。没有提供材料数据时，应给出明确的假设及来源，或停止评估。
- `segments` 按从近端到远端排列。单根线不填间距，双线的 `gap_mm` 是两铜边之间的距离。两根线等宽，关于中面镜像对称，每段等长。也可用 `kicad` 从已填充过的双层板读出结构。输入只允许二选一。
- `loss.model` 必须明确选择 `lossless` 或 `broadband`。无损线上的插入损耗可来自反射和邻线分流。频变损耗模型的 `faces` 和 `return_factor` 属于外部假设。没有封装和连接器损耗。
- `reference_ohm` 是所有单端口共同的实数参考阻抗。默认时域响应中其余端口匹配。可在双线任务中额外指定 `victim` 两端的并联 RC。两个条件的波形分别保存。
- `sweep` 生成等间隔频点。`edge` 可选，给出入射阶跃后单独求时域所需带宽。仅改变这个字段不影响频域 S 参数。频域检查合格而时域带宽过大时，整项保守返回未定。可以去掉 `edge` 单独评估频域。
- `sections` 含静态阻抗、有效介电常数、准静态单程时间、RLGC 样点、累计距离和进入该段的理想局部反射系数。KiCad 报告中的 `geometry.slices` 以相同下标关联走线坐标与源图元。往返时刻只作定位参考。
- `sweep.s_real` 与 `sweep.s_imag` 按频率、输出、输入排列。二端口按近端、远端排列。四端口为近端 1、近端 2、远端 1、远端 2。驱动端口 1 时，S21、S31、S41 依次是近端串扰、同线传输、远端串扰。反射与串扰的 `_abs` 指线性幅度。插入损耗用正号 dB，接近数值零点时限制到 300 dB 并拒绝评分。
- `sweep.through_group_delay_ps` 对相邻传输相位求差，位于两个采样频率的中点，深陷波和大相位跳变时为 null。它可以随频率和反射改变。`nominal_modal_flight_ps` 是准静态模态单程时间，`mode_skew_ps` 衡量奇偶模之间的差值，不能代替两根不等长走线的到达时间差。
- `time` 保存反射、传输、表观 TDR 阻抗、匹配端接下的串扰和独立加载的 `loaded_victim`。峰值指标取绝对值，`signed_peaks` 保留符号和时间。所有时间以入射波达到一半为零点。
- `metric_changes` 合计几项观测到的变化。它包括网格加密、扩大场域、频率插点或时间采样变化，适用时包括 FFT 周期加倍。数值仅作灵敏度筛查，未给出严格误差界、概率区间或硬件容差。对所有指标都要先读 `quality`。

对于明确给出受扰端 RC 的任务，可以用[混合评测](stream.md)的 `sampling_windows` 在同一次请求中评估多组时间区间，查看最坏电压、符号和预算。示例及 ngspice 双网格复核见[采样窗口](sampling.md)。

## 批量评测与配对比较

[批量任务](../examples/si/batch.json)可修改各段长度、参考阻抗、上升沿、入射幅值和受扰线端接。板文件决定的物理长度不能在批量任务中重写。单个进程缓存最多 256 个截面，同批只改幅度时按线性关系复用结果。查看 `total`、`accepted` 及 `unique_responses`。批量即使只有一条拒绝也返回 3，需要逐行读取。

[比较任务](../examples/si/compare.json)固定基材、分析条件和端接，在每组设定下对两条设计施加同样的参数变化。默认包含标称工况。指标越小越好，`margin` 是同单位的工程容差，例如 2 mV 填 0.002。令 $d=m_A-m_B$，令 $s$ 为双方该指标的观测变化量之和。若 $d+s<-margin$，则 A 较低。若 $d-s>margin$，则 B 较低。若 $|d|+s\le margin$，则视为等效。其余情况、数值未通过或任意工况的结论不同均返回 `abstain`。上面只判定列举的工况，不能推出整个连续参数区间的支配关系。

将结果交给 AI 时，应保留任务摘要、端口定义、阈值、选择的物理量、有效覆盖率与拒绝原因。禁止将缺失的指标补零。即便所有检查通过也只支持该模型内的工程比较。
