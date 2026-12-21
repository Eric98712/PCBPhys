# PCBPhys 使用手册

[项目首页](README.md) · [开源协议](LICENSE) · [数据与许可](THIRD_PARTY.md)

## v0.7.0 同板报告与批量物理评测

想先看结果，可以下载[完整发布包](https://github.com/Eric98712/PCBPhys/releases/download/v0.7.0/PCBPhys-0.7.0.zip)，解压后在浏览器中打开 `artifacts/physics/mixed.html`。要复算，使用 64 位 Python 3.11+，从源码根目录运行。

~~~sh
python -m pip install .
python -m pcbphys.board examples/board/mixed.json -o run/mixed.json --html run/mixed.html --touchstone run/mixed.s2p
python -m pcbphys.physics --root examples examples/physics.jsonl
~~~

[同板示例](docs/board.md)读取一份嘉立创工程，分别计算 S 参数、直流压降、眼图和电源阻抗。结果为 `status=ok`、`verdict=fail`，4 项都算完，7 个标记记录超限位置。关键网络候选需要工程师确认端口、叠层、激励、预算和实际负载。原板保持不变。

[8 行示例](examples/physics.jsonl)依次覆盖同板评测、[多边形平面与谐振灵敏度](docs/planes.md)、[稳态热与电热反馈](docs/thermal.md)、[地弹与 EMI](docs/transients.md)、[器件模型卡](docs/devices.md)和[实测校准](docs/calibration.md)。详见[逐行结果](artifacts/physics/responses.jsonl)和[13 项能力说明](docs/v0.7.md)。省略最后一个路径时从标准输入逐行接收任务。只在适用范围内比较同一工况下的量，部分完成与拒算需单独处理。

## 从实际工程选择端点

当前源码新增了[带器件的四层样例](examples/board/assembly/placed.json)。在工程目录之外保存任务和报告。嘉立创的 `.eprj3` 索引或 `.epcb2` 可直接使用，无需拆线。先查位号、脚号和层叠，再填写电流、镀厚和接触条件。

~~~sh
python -m pcbphys.jlceda inspect examples/board/assembly/Placed.epcb2 -o run/pads.json
python -m pcbphys.board examples/board/assembly/placed.json -o run/placed.json --html run/placed.html
~~~

`placed.html` 显示旋转焊盘经镀通孔到背面的压降，以及时钟线上指定区段的阻抗。要自动寻找合适的局部直线、读取同号焊盘或设置大面积铜网的局部加密，请参阅[工程入口说明](docs/board.md)。旧版发布包不含这个样例。

## 查看弯折、分支和换层

当前源码支持[沿线检查](docs/route.md)。在已有的整网单端 `si` 任务上加 `--route-review`，程序会在原结果旁追加一项 `.route`。原任务被拒算时，逐段查看新结果中的坐标、参考铺铜、阻抗和时延。也可以只写 `kind="route"`，不必先指定首段在哪一层。

~~~sh
python -m pcbphys.board examples/board/mixed.json --route-review -o run/combined.json --html run/combined.html
python -m pcbphys.board examples/board/assembly/tree.json --analysis path --window W1 --touchstone run/w1.s2p -o run/tree.json --html run/tree.html
python -m pcbphys.board examples/board/assembly/via-route.json --analysis path --circuit --touchstone run/conditional.s2p -o run/via-route.json
~~~

第一条命令预期退出 3，报告会标出不满足局部模型的部分。第二条只导出一段直线，第三条使用六层试片中明确给定的过孔模型。两种导出的参考面不同。旧版 v0.7.0 发布包不含这组入口。

## 眼图、目标阻抗和标记

以下示例使用自建的[嘉立创专业版文件夹工程](docs/jlceda.md)。可在浏览器打开[五板离线对照页](artifacts/review/index.html)，也可在项目根目录复算。

~~~powershell
python -m pip install .
python -m pcbphys.jlceda inspect examples/jlceda/Probe/Probe.eprj3 --pcb Step
python -m pcbphys.jlceda solve examples/jlceda/step.jlc -o run/step.json --html run/step.html
python -m pcbphys.jlceda solve examples/jlceda/plane.jlc -o run/plane.json --html run/plane.html
python -m pcbphys.review --root examples --input examples/jlceda/review.jsonl --stats
~~~

1. [眼图](docs/eye.md)用有限上升时间的 PRBS7 序列激励匹配通道。打开 [Step 截图](artifacts/review/step.png)，红线是标称阻抗 78.33 Ω 的窄段，红圈是眼高 0.88005 V 的接收端。两个限值独立比较。改用 `slot.jlc` 时，参考层缺口会让程序拒算并标示缺口。
2. [目标阻抗](docs/pdn.md)用一次多端口解算得到不同观测位置的电压与注入电流之比。[共享供电截图](artifacts/review/plane.png)标记的是模拟采样供电端。改变 C2 有效电容与安装电感后，13 MHz 单点会在通过和超标之间切换。九种假设在整个采样频段内都出现过超标。
3. [逐行接口](docs/review.md)返回量值、限值、可用坐标、原始图元 ID 和证据摘要。示例有一次拒算，退出 3。对批量调用，逐行检查 `status`。只有 `ok` 才能使用 `metrics`。评测接口不会移动元件或修改布线。
4. 用 `--core` 指定[统一 C++17 库](docs/native-core.md)，同一份库可供上述评测、直流、SI、耦合、采样和负载入口使用。也可用 `--eye-native` 指定独立[信号通道库](docs/native-si.md)，用 `--native` 指定独立[电源平面库](docs/native.md)。两种加载方式互斥。省略原生参数可复算 Python 参考路径。

## 双线耦合与改版比较

[双线耦合实验台](artifacts/coupling/index.html) · [改版对照](artifacts/coupling/index.html#compare) · [Python 和命令行](docs/coupling.md) · [验证与限制](docs/coupling-validation.md) · [逐行 JSON](docs/stream.md) · [安装与复算](docs/release.md)

**评估两条走线的耦合。** 给出叠层、铜形或支持的 KiCad 板，求互容、互感并定位耦合区间。只在明确给出端口和频带时计算四端口、近端和远端串扰。常驻评测器复用相同截面，每次改线都返回带单位的结果和数值敏感度。参考面不连续时提供原因及可用坐标。

~~~powershell
python -m pip install .
python -m pcbphys.stream --root examples --input examples/coupling/tasks.jsonl --stats
~~~

[十条输入](examples/coupling/tasks.jsonl)中 8 条出值，2 条因跨槽停止评分，预期退出码为 3。[逐行反馈](artifacts/coupling/evaluations.jsonl)可直接核对。若要让进程持续接收候选，省略 `--input` 即可。

**让 AI 只提交改线方案。** 用[常驻改版比较](docs/candidates.md)固定一份基准和同一个未知接收端。[三条候选](examples/coupling/candidates/sections.jsonl)依次缩小间距、拆分耦合段和增大间距。[返回结果](artifacts/coupling/candidates/sections.jsonl)分别为峰值升高、随负载反转、峰值降低。只有 `status=ok` 时才使用总体方向。基准未通过检查时会跳过候选求解，并明确标记 `candidate_evaluated=false`。

~~~powershell
python -m pcbphys.feedback.stream examples/coupling/contiguous.json --load examples/coupling/loads/band.load --input examples/coupling/candidates/sections.jsonl --stats
~~~

**反馈要多久？** [默认 Python 路径](docs/candidates.md)对 32 个不同候选逐条收发。裸铜、61 个频点，移动平行段比较近端串扰的中位往返时间为 15.46 ms，改变净距时为 107.07 ms。改变净距并比较连续 RC 范围为 137.88 ms。另用两版固定的四层试板，在 161 个频点上只改变接收电容范围，100 次往返中位数为 2.72 ms。均不含首次启动和基准建模。带膜截面加密计算另计。[统一 C++17 库](docs/native-core.md)的进程内计时另列，不含进程间传输。

| 设计问题 | 对照结果 | 能据此判断什么 |
|---|---|---|
| [四层板净距从 0.27 增至 0.67 mm](artifacts/coupling/index.html#layout) | 裸铜互容积分 0.09047 → 0.01944 pF，近端峰值 8.225% → 2.564% | 0–2 GHz、50 Ω 下两种已检查的阻焊情景均改善 |
| [保持耦合总长 12 mm，改成两段各 6 mm](artifacts/coupling/index.html#phase) | 静态积分相同，近端峰值 9.807% → 1.142% | 1.85–2.15 GHz 下两段贡献出现相位抵消 |
| [平行长度从 44 改为 46 mm](artifacts/coupling/index.html#compare) | 裸铜近端峰值降低 2.08 个百分点，假设有阻焊则升高 2.70 个百分点 | 排序反转，比较器保留两组读数并停止排序 |

~~~powershell
python -m pcbphys coupling examples/coupling/partial-4.json -o run/partial.json --touchstone run/partial.s4p
python -m pcbphys.feedback examples/coupling/partial-4.json examples/coupling/partial-4-wide.json --metric next --add-film 0.015 3.4 "Assumed 15 um"
~~~

上述案例使用无损准 TEM 假设。近端百分比相对入射波。两种阻焊情景分别为裸铜和假设的 15 µm、εr 3.4 矩形包覆。已有独立有限元、ngspice 和有限三维模型对照，尚无这组试板的硬件实测。[本机计时](artifacts/coupling/timing.json)分开记录只改长度、改变截面、带膜与重读板文件的开销。

**有多少改动能直接判断方向？** [固定测试集](docs/coupling-validation.md#固定测试集上的改版方向)对 16 个基准做 48 次改版，逐一检查四项指标。默认设置对 192 项中的 146 项给出方向，均与同一物理假设下的独立数值解同向。其余 46 项单独加密后又判定了 3 项。测试按预设几何组合，不能推算实板准确率。

**三维对照能支持什么结论？** [24 次 openEMS 仿真](docs/coupling-validation.md#5-三维有限端头对照)对两种净距分别使用三档网格，每档逐个驱动四个端口。细网格近端峰值为 8.545% → 2.636%，远端为 2.648% → 1.522%。快速模型与三维对照在 0.25–2 GHz 的 141 个共同频点上都支持增大净距。三维模型保留有限端头，在时间上限停止，未达到预设剩余能量判据。

**用外部四端口数据核对方向。** [核对方法](docs/s4p.md)支持为每版提供一份单端 `.s4p` 文件，明确端口映射、频率、参考面和误差依据。随包的[近端](artifacts/coupling/reference/spacing-next.json)与[远端](artifacts/coupling/reference/spacing-fext.json)示例使用独立的三维仿真数据。外部证据明确相反时标为 `contradicted`，误差未知或未能分辨时保留弃权。

~~~powershell
python -m pcbphys.s4p artifacts/coupling/partial-4.json artifacts/coupling/partial-4-wide.json artifacts/coupling/reference/spacing.capture --metric fext
~~~

![修改间距和长度，查看耦合及对应的 JSON 请求](artifacts/coupling/preview.png)

## 接收端参数不全时

[拖动电容看两版曲线](artifacts/coupling/index.html#loads) · [负载求解与限制](docs/loads.md) · [输入规范](docs/loads.task.schema.json) · [输出规范](docs/loads.result.schema.json)

**用同一未知负载判断两版的优劣。** 固定其他三个端接后，可指定连续电容范围，也可只要求接收端是无源单端负载。先求出走线的四端口，再改变端接，复用已有场解。这里测的是正弦电压相对信号源开路电压的幅值。

~~~powershell
python -m pcbphys.loads examples/coupling/contiguous.json examples/coupling/loads/band.load --candidate examples/coupling/separated.json
python -m pcbphys.loads examples/coupling/partial-4.json examples/coupling/loads/passive.load --candidate examples/coupling/partial-4-wide.json
~~~

- 第一组将连续的 12 mm 平行段拆为两段各 6 mm。受扰线近端接 300 Ω，远端为 1 MΩ 并联未知电容。取 0.5 pF 时干扰峰值从 8.17% 升至 13.00%，同样取 2 pF 时从 8.25% 降至 6.02%。评测器给出反例并返回 `abstain`，退出码为 3。
- 第二组将四层板净距从 0.27 增至 0.67 mm，其余三个端口各自匹配到 50 Ω。在快速模型所检查的频点，接同一无源负载时改版远端电压幅值不会更高。直流和短路可以相等。这个逐频点结论不含端头、器件非线性与硬件偏差。

**其他端口也失配时，求解器会更谨慎。** [36 组端接比较](docs/loads.md#其他端口失配时)共用上述两块试板。141 个频点时判定 17 组，频率加密到 1121 点时判定 20 组，给出的方向均与相应三维对照一致。受扰线近端接 10 kΩ 的 12 组始终弃权。[打开高阻漏峰示例](artifacts/coupling/index.html#resonance)。其中一组在 141 点时只捕捉到加密后三维电压峰值的约三分之一，不能把弃权记作零干扰。

把同一对走线固定在内存中，可用下列命令一次试四组端接。省略 `--input` 即可逐行提交新条件。[请求](examples/coupling/loads/requests.jsonl)与[响应](artifacts/coupling/loads.jsonl)中，第三条刻意要求过高的数值精度，第四条仍能出值。整批退出码为 3。

~~~powershell
python -m pcbphys.loads examples/coupling/partial-4.json --stream --candidate examples/coupling/partial-4-wide.json --input examples/coupling/loads/requests.jsonl --stats
~~~

[常驻计时](artifacts/coupling/loads-timing.json)分别记录首次建模与返回、进程内更换负载、双板比较和本地逐条往返。[独立场解与负载复核](artifacts/coupling/reference/loads-direct.json)和 [80 组 ngspice 仿真](artifacts/coupling/reference/loads-ac.json)可在本地核对。

## 多层板评测

[多层板实验台](artifacts/multilayer/index.html) · [多层使用说明](docs/multilayer.md) · [局部回流](artifacts/loop/index.html) · [AI 批量调用](docs/stream.md) · [采样窗口](artifacts/stream/index.html) · [局部任务与接口](docs/loop.md) · [物理模型](docs/loop-physics.md) · [三维全波对照](docs/loop-validation.md) · [安装与复算](docs/release.md)

**四层、六层板支持直流、直线段 SI 和换层检查。** 以保存了叠层与铺铜的 KiCad 板为输入，得到带坐标的评测结果。可以分别检查相邻参考面、同网回流孔、通孔残桩和模拟采样窗口。[多层验证记录](docs/multilayer-validation.md)区分了独立场解、电路积分和硬件证据。当前没有本组试板实测。

复杂封装、网络桥接等结构阻止整板导入时，可用[局部直线工具](docs/native-windows.md)选择窗口。五块 KiCad 示例工程中找到了 22 个外层窗口，可以直接[批量重放](artifacts/multilayer/native-tasks.jsonl)。内层窗口另用四层、六层受控试板核对。局部结果不代表全网通过。

![切换叠层、查看阻抗与时延](artifacts/multilayer/preview.png)

~~~powershell
python -m pcbphys stackup examples/multilayer/boards/buried-6.kicad_pcb
python -m pcbphys si examples/multilayer/buried-6.json -o run/line.json
python -m pcbphys transition examples/multilayer/transition-hop-6.json -o run/vias.json
python -m pcbphys.stream --root examples/multilayer --input examples/multilayer/evaluations.jsonl --stats
~~~

[混合样例](examples/multilayer/evaluations.jsonl)有 15 条请求，其中 11 条可出值，4 条因跨槽或参考面问题停止评分，预期退出码为 3。[逐行输出](artifacts/multilayer/evaluations.jsonl)可直接用于核对接入程序。六层试板上，将两线净距从 0.76 mm 增到 1.16 mm，给定 5 pF 远端负载与 300–650 ps 采样窗口，受扰线峰值从约 424 µV 降至 42 µV。完整网络还需单独检查引出和换层。

## 局部参考面与回流

输入 KiCad 试样或显式几何，获得带坐标、回流分配、数值检查和适用范围的 JSON。可批量提交多个设计，在相同工况下比较，也可用两份双端口文件复核改版差值。

**给 AI 评测器的入口**　安装下方 wheel 后，运行 `python -m pcbphys.stream --root examples --input examples/evaluations.jsonl --stats`。同一进程可以交替接收直流、SI、模拟采样与局部回流任务，逐行返回指标或拒算原因。[九行示例](examples/evaluations.jsonl)会得到[七个可用结果、两次弃权](artifacts/stream/examples.jsonl)，预期退出码为 3。第 5 条精确定位跨槽坐标，只在独立的局部诊断中提供电感，主通道保留弃权。

![参考面开槽的等流线和取样截面](artifacts/loop/preview.png)

| 改动 | 快速模型预测 | 物理量 |
|---|---:|---|
| [横向槽长从 6 mm 缩至 3 mm](artifacts/loop/slot-compare.json) | 1.918 → 1.164 nH | 穿越开槽比完整参考面多出的外电感 |
| [单地孔从 3 mm 移到 1 mm](artifacts/loop/via-compare.json) | 1.147 → 0.697 nH | 两内层参考面之间的均匀孔筒段外电感 |
| [再增加一个对称地孔](artifacts/loop/via-add.json) | 0.697 → 0.456 nH | 同一段的外电感，两个地孔各承担一半回流 |

开槽改短后，快速模型预测减少 0.754 nH，同为介质 4 格的 openEMS 等宽试样给出 0.745 nH。加入台阶和 35 µm 理想导体厚度、把 0.2 mm 介质细分到 8 格后，三维模型的开槽增量为 1.779 nH，快速薄片模型在这个条件下偏高 7.77%。[换激励复核](docs/loop-validation.md)中，4 组过孔改版差值满足设定的重复性条件，等宽与阶跃线的两组开槽对照未通过。上述 7.77% 只适用于列出的网格和提取方法。尚无这组试样的硬件测量。两类局部指标各自定义，不能相加得到整板电感。输出中 `abstain` 表示本次未能可靠判定。

**批量评测建议**　先用默认设置运行，分别统计可判定结果与弃权原因。给愿意多花时间复算的任务设置 `"settings":{"refine_on_failure":true}` 可在原容差下再加密一次。[112 个显式几何](artifacts/loop/reference/survey.json)中，默认有 86 个给出指标，加密后为 108 个。这个比率只适用于这组构造的数值测试。[公开 VNA 参考线对照](docs/loop-observe.md)还展示了两套校准彼此吻合时，换一种提取方法为什么仍会出现明显差异。

~~~powershell
python -m pcbphys loop examples/loop/slot.json --fields -o run/slot.json
python tools/loop_report.py run/slot.json -o run/slot.html
python -m pcbphys loop-compare examples/loop/via-near.json examples/loop/via-double.json examples/loop/via-add.json -o run/via-change.json
python -m pcbphys loop-observe artifacts/loop/slot-control.json artifacts/loop/observation/manifest.json -o run/replay.json
~~~

解压包中的 `tools/loop_report.py` 可以把自己的单次任务或已保存的结果转成离线交互报告。示例有[偏置开槽](artifacts/loop/reports/slot-offset.html)、[非对称地孔](artifacts/loop/reports/via-skew.html)和[缺少地孔](artifacts/loop/reports/via-missing.html)。页面包含任务标识及局部几何，分享前请检查敏感信息。

[测前封存与开盲演练](docs/loop-lab.md)把预测和测量清单分开，固定频点、试样顺序、重复次数和容差。随包示例用场仿真文件演练，可以在没有 VNA 的电脑上运行。

## 信号完整性与被动采样端

**没有厂商给出的准确输入电容时，可以按范围求最坏值。** [切换三点检查和连续范围](artifacts/stream/caprange.html)。近端 100 Ω、采样时刻 3.15–3.25 ns 时，只查 2、5、10 pF，两种线距的干扰都小于 1 mV。把远端电容视为 2–10 pF 内的连续未知量，0.30 mm 线距的最坏值约 1.056 mV，出现在 2.79 pF 附近。0.80 mm 线距约为 0.394 mV。两个设计的最坏值排序反转。[方法与边界](docs/caprange.md)给出传递函数、离散时域误差检查和十组 ngspice 对照。

~~~powershell
python -m pcbphys.caprange examples/si/near100-pair.range -o run/near100.json
python -m pcbphys.caprange examples/si/near100-wide.range -o run/wide100.json
~~~

**采样时刻会改变判断。** 在[六组采样试验](docs/sampling.md)中，0.30 mm 边距的受扰线把远端并联电容从 2 pF 改为 10 pF，全程峰值从 68.58 降至 31.55 mV，边沿后 1.95–2.05 ns 的窗内峰值却从 0.020 升至 1.594 mV。保持 10 pF，把边距加大到 0.80 mm 后，该窗口的峰值降至 0.742 mV。[拖动时间窗查看两种线距](artifacts/stream/index.html)。六种工况均为无源 RC 假设，未模拟实际 ADC 开关。

[打开信号完整性实验台](artifacts/si/index.html) · [SI 使用说明](docs/si.md) · [公开实测与独立对照](docs/si-validation.md) · [安装与复算](docs/release.md)

给出连续参考面、叠层与走线，求单线或对称双线的阻抗、传播延迟、反射、插入损耗、近远端串扰和无源 RC 采样端干扰。可以加载[双层板](docs/si-board.md)和[多层板](docs/multilayer.md)的受支持结构，或显式指定微带线及上下介质不同的带状线。`si` 对开槽仍会弃权，`loop` 可以独立分析其中符合条件的单个矩形槽。

![线宽、TDR 和反射对照](artifacts/si/preview.png)

50 mm 耦合线、1 V 入射、280 ps 上升时间、50 Ω 匹配端接。将边距从 0.30 mm 增至 0.80 mm，示例远端串扰峰值由 43.33 mV 降至 18.61 mV。若改成远端 1 MΩ 并联 5 pF，模型预测为 47.92 和 20.63 mV。**这些是给定条件的计算值**。地平面跨槽、带宽超出筛查范围或排序受工况影响时，工具可返回 `abstain`。未做自建板硬件签核。

~~~powershell
python -m pcbphys si examples/si/step.json -o run/step.json --touchstone run/step.s2p
python -m pcbphys si-compare examples/si/pair.json examples/si/wide.json examples/si/compare.json -o run/si-compare.json
~~~

## 直流供电与模拟取样

**把版图转换成可重复测试的无源多端口模型。** 给出铜形、层叠、接触和取样定义，PCBPhys 求出供电压降、公共回流引入的模拟取样偏差、Kelvin 误差、过孔分流和焦耳损耗。负载电流可以逐项给定，也可以给出独立上下限。

[C0 交互对照与验证证据](artifacts/index.html) · [连续电流与电位分布](artifacts/shared-return.html) · [验证结果与局限](docs/validation.md) · [区间与预算](docs/enclosure.md) · [任务接口](docs/contract.md)

**0.2 加入了两种可选的区间复核。** 以共享回流试片为例，功率端单独注入 100 mA，附近差分电压的[高阶区间](artifacts/bounds/return_coupon_adaptive.json)约为 −5.266 至 −5.251 µV。换模拟端注入同样的电流，变为 +5.251 至 +5.266 µV。两路等大同向时，区间横跨零，保留极性未定。

给定 POWER 50 至 100 mA、ANALOG −20 至 +20 mA，[自适应复核](docs/adaptive.md)把附近最坏绝对偏移收紧到约 **6.304 至 6.317 µV**。可判定示例 6 µV 预算超出，10 µV 预算满足。[独立三维顶面注流](docs/c0-quadratic.md)复核了极性和参考点排序。若器件只知道有限的直流阻值范围，可以用[电阻区间求解](docs/resistors.md)在固定版图上找出易被忽略的混合偏差组合。

![功率回流怎样改变同一地网上的模拟取样](artifacts/shared-return.png)

在上图中，2 A 仅经过功率回路。选远端地作参考时，ADC 地与参考点相差 **2501.55 µV**。把参考点移到 ADC 附近后，差值为 **65.35 µV**。两个参考点仍在同一张地平面上。打开本地 HTML 可以改变两路电流、切换电位与电流密度，也可以观察正负驱动接近抵消时的弃权。

## 三分钟复现

需要 64 位 Python 3.11 或更新版本。已在 Windows 11、CPython 3.13.9 验证。PowerShell 从项目根目录运行。常规求解不需要 KiCad、场求解器或商业许可证。首次安装依赖需联网或使用本地软件包缓存。

~~~powershell
python -m venv .venv
$py = ".\.venv\Scripts\python.exe"
& $py -m pip install .
& $py -m pcbphys solve examples/shared_return.json -o run/return.json
& $py -m pcbphys batch run/return.json examples/batch.json -o run/batch.json
& $py -m pcbphys ranges run/return.json examples/ranges/shared_return.range -o run/worst.json
& $py -m pcbphys solve examples/coupon/four_wire_shell.json -o run/coupon.json
& $py -m pcbphys enclose examples/return_coupon/return_coupon.json -o run/c0.json
& $py -m pcbphys limits run/c0.json examples/ranges/return_coupon.range -o run/limits.json
& $py -m pcbphys enclose examples/return_coupon/return_coupon.json --adaptive-steps 8 -o run/high.json
& $py -m pcbphys limits run/high.json examples/ranges/return_coupon.range -o run/high-limits.json
& $py -m pcbphys resistor-basis examples/bridge.json examples/ranges/bridge.resistance -o run/basis.json
& $py -m pcbphys resistor-limits run/basis.json examples/ranges/bridge.resistance -o run/bridge.json
~~~

交付包内也可直接安装 `dist/pcbphys-0.7.0-py3-none-any.whl`。安装后命令行入口为 `pcbphys` 和 `python -m pcbphys`。在 Linux 或 macOS 使用 `.venv/bin/python` 代替 Windows 路径。详见[接口、字段与退出码](docs/contract.md)。

| 想回答的问题 | 输入 | 运行结果 |
|---|---|---|
| 简单直条的电阻是否与方阻公式相符 | [直条](examples/strip.json) | [端到端和四线读数](artifacts/strip.json) |
| 两个功能模块共用一片地会有多大偏移 | [两路回流](examples/shared_return.json) | [多端口报告](artifacts/shared_return.json) · [电流范围内的最坏值](artifacts/ranges/shared_return.json) |
| 有旁路时，分流器取样误差该除以哪一路电流 | [Kelvin](examples/kelvin.json) | [支路和误差](artifacts/kelvin.json) · [范围结果](artifacts/ranges/kelvin.json) |
| 器件容差能否使差分读数超标 | [电桥与阻值范围](docs/resistors.md) | [最坏组合](artifacts/bounds/bridge_limits.json) · [理想器件的实测反例](artifacts/bounds/resistor_check.json) |
| 三层铜和并联过孔怎样分流 | [内层抽头](examples/via_pair.json) | [分段有向电流](artifacts/via_pair.json) |
| 如何导入设计文件，周向孔壁电流是否重要 | [KiCad 板](examples/kicad/dc_via.kicad_pcb) | [等势孔环](artifacts/dc_via.json) · [薄壳孔壁](artifacts/dc_via_shell.json) |
| 模拟参考点的偏移是否会随负载方向反转 | [C0 试片](docs/return-coupon.md) | [八种工况](artifacts/return_coupon.json) · [72 组设计与接触假设](docs/return-sweep.md) |
| 能否满足给定电流范围下的微伏预算 | [连续电流](examples/ranges/return_coupon.range) | [6 µV 常规加密后仍未定](artifacts/bounds/return_limits_6uv.json) · [高阶复核确认超出](artifacts/bounds/return_limits_6uv_adaptive.json) |
| 在某个取样点加宽地线是否有用 | [两种比较器](docs/compare.md) | [1 µV 判别门槛](artifacts/bounds/compare_1uv.json) · [5 µV 判别门槛](artifacts/bounds/compare_5uv.json) |
| 两个设计差异有多大才允许排序 | [四种铜形](docs/reference.md) | [差异明确](artifacts/compare/result_left_lower.json) · [无法区分](artifacts/compare/result_abstain.json) |
| 网格不足时会发生什么 | [故意欠分辨](examples/underresolved.json) | [弃权原因与坐标](artifacts/underresolved.json) |

## 怎样接入 AI 设计循环

1. 固定端子、观测极性、额定工况或电流范围、温度、材料依据和工程预算。保留设计文件与任务。用 `solve` 提取每种候选铜形的响应。显式 JSON 支持多层，KiCad 只读导入器支持[标准多层叠层和通孔](docs/kicad.md)。
2. 先判断 `status`。`ok` 表示通过当前模型的数值筛查，`abstain` 表示仅供诊断，`invalid` 表示任务或几何无效。退出码依次为 0、3、2。弃权应计入覆盖率，避免把不确定结果当成优质候选。
3. 固定结构后用 `batch` 更换电流，逐行读 `accepted`。只知道电流范围时用 [`ranges`](docs/ranges.md) 求最坏线性读数和对应工况。必须按符号做判断时先核对 `observation_sign_resolved`。电压预算、数值分辨率与硬件合格是三件不同的事。
4. 对进入复核的候选，用 [`enclose`](docs/enclosure.md) 求多端口能量矩阵上下界。`batch` 可以复用区间矩阵。`limits` 按电流范围判断预算。`compare-limits` 对每个取样目标的最坏绝对电压独立排序。只要一项无法区分，整体保留弃权标志。
5. 只需对符合条件的平面板比较总功率时，可用[流函数比较器](docs/compare.md)。更改铜形、叠层、取样定义、材料或接触几何后需重新建模。改变厚度、接触等工艺假设时，按相同假设逐对比较。只改已声明的正值集中电阻时，可以使用 `resistor-basis` 与 `resistor-limits` 复用基准。
6. 单层连通且仅有理想或均匀端接、无过孔和集中电阻时，可按需用 `enclose --adaptive-steps 8` 收紧区间。在 [45 组配对复核](artifacts/bounds/adaptive_summary.json)中，共享铜段从 1 mm 加宽到 3 mm 后远端最坏偏移都减小，附近最坏偏移在 1 µV 门槛下均等效。高阶方法的适用范围和全宽检查见[复核说明](docs/adaptive.md)。

`Z` 是端口电阻矩阵，`H` 是有符号取样转移矩阵。固定条件下 $V_{\mathrm{port}}=ZI$，$V_{\mathrm{sense}}=HI$，$P=I^\mathsf{T}ZI$。一个网格只需分解一次主导电系统，多列单位电流同时求解。大批量评测的时间与重新划分网格、重新求解的时间分别记录在[计时文件](artifacts/throughput.json)。

## 可信度和使用范围

当前版本为研究原型。常规直流入口支持等温欧姆直流，使用分层薄铜面、轴向或周期薄壳孔壁、显式接触和集中电阻。厂商没有提供的寄生参数不会自动补齐。若输入采用名义铜厚或假设的端接，结论也只对这些假设成立。

离散误差区间假定模型正确且连续场满足边界条件。浮点实现含残差诊断和舍入余量，不提供严格浮点证明。未计入制造批差、温升或模型偏差。九件公开低频测量上，场解与简单长宽公式的平均绝对百分比误差分别为 3.91% 和 3.86%。[C0](docs/return-coupon.md) 与 [D0](docs/coupon.md) 尚未加工或测量。本项目没有硬件签核结论。

- [物理方程](docs/physics.md) · [网格](docs/mesh.md) · [接触](docs/contacts.md) · [功率上下界](docs/bounds.md) · [通量跳量](docs/flux.md) · [局部反例](docs/resolution.md)
- [有符号模拟取样解析对照](docs/analog.md) · [外部数值软件对照](docs/external.md) · [三维过孔对照](docs/via3d.md)
- [九件公开低频测量](docs/windings.md) · [实际开源线圈的导入与弃权](docs/assembly-evidence.md) · [立项前公开实测复算](validation/README.md)
- [试片与工艺敏感性](docs/coupon.md) · [按试件封存和开盲](docs/blind.md) · [C0 单源六项接线](examples/return_coupon/wiring.md) · [D0 三通道接线](examples/coupon/wiring.md)

自建 KiCad 试片已做原生设计规则检查，嘉立创试片已做文件格式校验。这些试片尚未加工或测量。没有建立跨板型的硬件误差保证。SI 模块的灵敏度检查与直流互补能量区间有不同的数学依据。眼图限于被动匹配通道，电源平面限于相邻重合的矩形铜面。此版不计算温升、任意三维过孔与平面缝隙的高频场、主动开关器件或 ADC 内部行为。不能据此签核电流能力、信号完整性或热可靠性。

## 开发和复算

~~~powershell
$py = ".\.venv\Scripts\python.exe"
& $py -m pip install -e ".[dev,si-reference]"
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
& $py -m pytest -q
& $py -m ruff check src tests benchmarks tools examples/coupon/generate.py examples/return_coupon/generate.py examples/si/boards/generate.py examples/loop/boards/generate.py examples/multilayer/boards/generate.py
& $py -m ruff format --check src tests benchmarks tools examples/coupon/generate.py examples/return_coupon/generate.py examples/si/boards/generate.py examples/loop/boards/generate.py examples/multilayer/boards/generate.py
& $py -m tools.replay --benchmarks
& $py -m tools.si_replay --references
& $py -m tools.loop_replay --references --timing
& $py -m tools.stream_replay --timing
& $py -m tools.multilayer_replay --references --timing
& $py -m tools.coupling_replay --references --feedback --timing --fullwave --multiport
& $py -m tools.loads_replay --timing --multiport
& $py -m tools.candidate_replay --timing
& $py -m tools.coupling_view
& $py -m tools.audit
~~~

`tools.replay` 会更新示例、对比决策和离线演示，带 `--benchmarks` 时还会运行独立有限体积、公开数据、工艺角点、孔壁、模拟采样和性能测试。外部三维软件、历史复算和原生 KiCad 检查按[验证说明](docs/validation.md)单独运行。分发与文件校验见[交付说明](docs/release.md)。历史第三方测量数据保留原有许可与出处，未附第三方论文全文。
