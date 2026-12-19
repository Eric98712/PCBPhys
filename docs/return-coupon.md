# C0 公共回流与模拟参考试片

[KiCad 板文件](../examples/return_coupon/return_coupon.kicad_pcb) · [任务](../examples/return_coupon/return_coupon.json) · [求解报告](../artifacts/return_coupon.json) · [原生 DRC](../examples/return_coupon/return_coupon.drc-report) · [接线页](../examples/return_coupon/wiring.md) · [回归测试](../tests/test_return_coupon.py)

**同一张连续的 GND 铜面上，保持取样点和表笔极性不变，仅交换载流支路，局部差分电压就可能反号。** C0 用两个载流入口、一个公共回流端和两组共正端的高阻取样点检验这个现象。板上没有 ADC、传感器或放大器，ADC 是电压表正端所在节点的名称。所有数字均来自仿真，尚未加工或取得实物读数。

![C0 正面布局渲染](../examples/return_coupon/top.png)

## 几何与测量定义

板框 56 × 34 mm，左上角 (100, 60)，右下角 (156, 94)。坐标与 KiCad 一致，以 mm 为单位，向右、向下为正。按双层板建模，仅正面布铜，背面空白，无孔。六个测试点各有一个 1 号贴片焊盘，开阻焊窗，不开钢网。最近两焊盘中心距大于 10 mm，仍需按夹具尺寸确认实际净空。

| 位号 | 名称 | 中心 mm | 外部接法 |
|---|---|---|---|
| TP1 | STAR | (105, 77) | `power` 和 `analog` 的 F−，`opposed` 时不接触 |
| TP2 | POWER | (151, 70) | `power` 和 `opposed` 的 F+ |
| TP3 | ANALOG | (151, 84) | `analog` 的 F+，`opposed` 的 F− |
| TP4 | REMOTE | (114, 68) | `remote` 的 S− |
| TP5 | ADC | (141, 86) | 两组观测共同的 S+ |
| TP6 | LOCAL | (141, 68) | `local` 的 S− |

左右汇流铜带宽 6 mm，中央 1 mm 宽的窄线中心段由 (118, 77) 到 (132, 77)。两侧 6 mm 宽走线的半圆端帽伸入窄段，不能把全长 14 mm 都计作 1 mm 宽的等截面导体。右侧上下支路宽 3 mm，接入 4 mm 宽竖向铜带。三条 0.4 mm 取样支线将铜面电位引出到小焊盘。TP5 和 TP6 的引出点分别接近同一横截面的下缘与上缘，TP4 在窄段左侧。这里的“近”和“远”取决于铜面上的取样路径。

命名为 `power` 和 `analog` 的两个端口电流分别由 TP2 和 TP3 流入，TP1 流出两者之和。每个 3 × 3 mm 载流焊盘都视为理想等势，即使相应电流设为零也会约束该焊盘。每个 1.5 × 1.5 mm 小焊盘只观测面积平均，完全不加载。两项读数始终为 $V_{\rm ADC}-V_{\rm REMOTE}$ 和 $V_{\rm ADC}-V_{\rm LOCAL}$。

## 设计态预测

名义铜厚 35 µm，统一 20 °C，电阻率 $1.724\times10^{-8}$ Ω·m。最大单元边长逐档为 0.65、0.325 和 0.1625 mm，最终 33,245 个面内节点、63,488 个三角形，使用求解器默认容差。三档计算通过现有数值筛查。载流端为面积接触，默认流函数区间不适用。另用[互补能量法](enclosure.md)独立对齐面积探针，给出[原档区间](../artifacts/bounds/return_coupon.json)和[加密区间](../artifacts/bounds/return_coupon_fine.json)。

[独立三维复核](c0-solid.md)把三块载流焊盘的等势约束限制在铜的顶面，完整保留 35 µm 铜厚。该计算也复现了附近反号和反向组合时的排序变化。

以 mΩ 表示，端口顺序为 `power`、`analog`，高阻观测行顺序为 `remote`、`local`。四线读数由 $HI$ 给出。

$$
Z \approx \begin{bmatrix}8.11315&6.84886\\6.84886&8.11324\end{bmatrix},
\qquad
H \approx \begin{bmatrix}6.016934&6.069705\\-0.052767&0.052771\end{bmatrix}.
$$

| 工况 | power，mA | analog，mA | 远端差分，µV | 本地差分，µV |
|---|---:|---:|---:|---:|
| `power_only` | +100 | 0 | +601.693 | −5.277 |
| `analog_only` | 0 | +100 | +606.970 | +5.277 |
| `both` | +100 | +20 | +723.087 | −4.221 |
| `balanced` | +100 | +100 | +1208.664 | 接近 0，极性未定 |
| `opposed` | +100 | −100 | −5.277 | −10.554 |

任务还包括前三个工况的完全反向。表中激励仅用于数值展示，不构成硬件载流建议。单路激励时，大部分回流穿过公共窄段，远端参考包含该段压降。上下入口改变横向电流分布，本地取样随之翻转。两路等大同向时，本地读数算得约 +0.37 nV，低于 20 nV 的数值绝对容差项，`observation_sign_resolved.local=false`。等大反向时，流经 STAR 的净电流为零，远端读数绝对值反而小于本地。**某个参考点在全部可能工况下更优的结论，不能从单路测试推广得到。**

## 加密和端接敏感性

- 将 `settings.levels` 改为 4，其他参数保持不变，得到 129,977 个面内节点，状态仍为 `ok`。远端两列约 6.020956 和 6.073611 mΩ，本地两列约 −52.653 和 +52.655 µΩ。各列相对三档结果的绝对变化均小于 0.22%。这是相邻网格变化量。
- 把三块载流端的理想接触范围都缩小到焊盘中心 1 × 1 mm，实际铜形保持不变。默认三档下，`power` 驱动点阻值由 8.11315 升至 8.44811 mΩ，四项 $H$ 相对变化均小于 0.01%。[接触面积回归](../tests/test_return_coupon.py)保留了这组对照。两种接触都没有模拟探针厚向扩散、氧化、焊锡和温差电势。
- 单独驱动时若移除另一路未使用的理想等势约束，保留焊盘铜面，本次复算该列 $H$ 最大绝对变化小于 0.00002 µΩ。小于网格变化的差别只作模型敏感性诊断，不能用于声称仪表可分辨这一级差异。

## 一台电流源就能检验参考点排序

固定电压正端 TP5。用一个可换向电流源分别连接以下三对焊盘。每次移除第三个载流端的等势约束，只保留它的实际铜面。这样能区分两个容易混淆的边界条件。双端口模型的闲置电极净电流为零，但夹具仍可在焊盘内部提供低阻旁路。单源任务中闲置焊盘不接夹具，允许其电位随位置变化。三维对照用的是原来的三电极模型。

| 正向电流路径 | 悬空 | 100 mA 时远端，µV | 100 mA 时附近，µV | 离散误差复核 |
|---|---|---:|---:|---|
| [TP2 → TP1](../examples/return_coupon/return_power.json) | TP3 | +601.693 | −5.277 | [附近 −7.775 至 −2.747 µV](../artifacts/bounds/return_power.json) |
| [TP3 → TP1](../examples/return_coupon/return_analog.json) | TP2 | +606.970 | +5.277 | [附近 +2.762 至 +7.759 µV](../artifacts/bounds/return_analog.json) |
| [TP2 → TP3](../examples/return_coupon/return_opposed.json) | TP1 | −5.277 | −10.554 | [远端 −7.007 至 −3.516 µV，附近 −12.185 至 −8.858 µV](../artifacts/bounds/return_opposed.json) |

第三行正向电流从 TP2 进入、经 TP3 流出，直接检验等大反向注流。以读数绝对值越小越好为准，第三行远端优于附近，前两行附近优于远端。三项结论在上述模型内都能由不相交的数值区间区分。最难分辨的是第三行，常规区间按绝对值仅隔约 1.85 µV。保留原始方向比较时，应按各自实测电流换算为转移电阻。不要把第三行当作额外的独立试件。

### 盲测采用的高阶预测

前表保留三档主解和常规复核，便于诊断网格变化。按试件封存时，C0 取[高阶能量区间](adaptive.md)的中点折算为转移电阻。下表以 100 mA 表示，区间向外显示到 0.001 µV。原始主解不一定落在更精细网格给出的区间内。

| 载流方向 | 远端区间，µV | 附近区间，µV |
|---|---:|---:|
| [TP2 → TP1](../artifacts/bounds/return_power_adaptive.json) | [602.317, 602.343] | [−5.270, −5.247] |
| [TP3 → TP1](../artifacts/bounds/return_analog_adaptive.json) | [607.577, 607.600] | [+5.248, +5.269] |
| [TP2 → TP3](../artifacts/bounds/return_opposed_adaptive.json) | [−5.268, −5.249] | [−10.524, −10.510] |

第三行远端和附近中点约为 −5.259 µV、−10.517 µV，高阶区间按绝对值相隔约 5.24 µV。这个差值仍未计入制造、接触、模型和测量误差。

## 怎样实际检验

先按板厂工艺复核铜厚、线宽、表面处理、夹具位置和待测试件编号。测量前固定允许的激励、温漂与等待条件、微伏量程和误差预算。优先用清洁的无焊接夹具和独立高阻差分电压表。焊锡会改变铜截面、旁路与接触热电势。实际夹具与等势假设的差异须记入试验记录。

1. 按[盲测工具](blind.md)冻结上述三个单源任务与 `remote`、`local` 的六种组合。保管人使用[POWER](../artifacts/return_power.json)、[ANALOG](../artifacts/return_analog.json)、[反向组合](../artifacts/return_opposed.json)各自的报告。只交给测量人空白表、[接线页](../examples/return_coupon/wiring.md)和同目录的 `top.png`，本页与主报告由保管人留存。
2. 对每个入口，保持电压表正端接 TP5，负端依任务接 TP4 或 TP6。固定表笔做正、反、恢复正向三次读数，用 $(V_+-V_-)/(I_+-I_-)$ 抵消稳定的热电偏置。低微伏读数须另外检查零漂、温度梯度、接触复现性和仪表噪声。若计及不确定度后用户关心的极性仍无法判别，记录为未分辨。
3. 可先用三个单源结果检查各取样位置的 `H_opposed − (H_power − H_analog)`。每次夹持的焊盘不同，这个残差中还包含接触变化。若要严格检查相同边界条件下的线性叠加，应保持三个载流端的接触都不变，在两路输出已核定隔离、换向与回流能力后，分别实测两组单路系数和双路读数。用两路实际有符号电流计算预期组合电压，与双路直接测量相减。`blind` 命令只冻结单列，双路原始数据须另行保存。

## 复算和板级检查

在项目根目录运行。最后一个命令仅重新生成板文件和本地焊盘库，输出至独立目录。

~~~powershell
$py = ".\.venv\Scripts\python.exe"
$env:PYTHONPATH = "src"
$env:OPENBLAS_NUM_THREADS = "1"
& $py -m pcbphys solve examples/return_coupon/return_opposed.json -o run/c0-opposed.json
if ($LASTEXITCODE -ne 0) { throw "请先核对求解结果" }
& $py -m pcbphys enclose examples/return_coupon/return_opposed.json --adaptive-steps 8 -o run/c0-high.json
if ($LASTEXITCODE -ne 0) { throw "请先核对区间" }
& $py -m pcbphys.blind freeze run/c0-opposed.json run/c0-opposed-local --enclosure run/c0-high.json --port opposed --observation local --board-family C0 --batch-id demo --specimen-id demo01 --variant local --task-id opposed --role dry_run
& $py -m pytest -q tests/test_return_coupon.py
& $py examples/return_coupon/generate.py run/c0-regenerated
~~~

KiCad 10.0.8 原生 DRC 在此 KiCad 8 格式独立板上报告 0 个违规、0 个未连接，默认忽略的检查见[原始记录](../examples/return_coupon/return_coupon.drc-report)。保留板文件同目录的 `fp-lib-table` 和 `ReturnPads.pretty`。复算时可替换本机 CLI 路径。

~~~powershell
$kc = "D:\eda\bin\kicad-cli.exe"
$board = "examples/return_coupon/return_coupon.kicad_pcb"
& $kc pcb drc --format json --severity-all --exit-code-violations -o run/c0.drc-report $board
& $kc pcb render -w 1280 --height 820 --quality high --side top --zoom 1.15 -o run/c0.png $board
~~~

未做原理图一致性、板厂规则、装夹、温升和仪表实测检查。接触与制造参数仍属假设，直流结果不能代表开关噪声或实际 ADC 转换误差。
