# 给取样电压、Kelvin 误差和总功率划定区间

[复核求解器](../src/pcbphys/enclosure.py) · [互补场重构](../src/pcbphys/_dual.py) · [批量与预算](../src/pcbphys/limits.py) · [解析回归](../tests/test_enclosure_analytic.py) · [试片对照](../artifacts/index.html)

在固定铜形、层叠、材料、温度和端接后，`enclose` 从电势与电流两侧估计连续模型的解。它可以分开回答三个问题。

- **方向**。电压区间是否完全位于零的一侧？
- **精度**。区间总宽度是否小于任务给定的数值容差？
- **使用条件**。给定电流范围内，最坏绝对偏移是否落在工程预算以内？

例如，C0 功率端单独注入 100 mA 时，附近取样的方向可以判断为负。加密一档后范围约为 −6.23 至 −4.29 µV，仍不够分辨 1% 的幅值差。对另一项规定的连续电流范围，却足以判断满足 10 µV 的示例预算。这三种结论可以同时成立。

本页介绍常规 P1 / RT0 路径。单层、连通且仅有均匀或理想接触的无过孔铜形，还可以使用[自适应 P2 / BDM1](adaptive.md)。两种方法共用矩阵区间、批处理和预算接口。

## 复现 C0

在安装过项目的环境中，从项目根目录运行。`enclose` 包含一次常规 `solve`。`--extra-levels` 仅加密区间复核所用网格，默认值为 0。以下命令不会改动随附的报告。

~~~powershell
$task = "examples/return_coupon/return_coupon.json"
$spec = "examples/ranges/return_coupon.range"
pcbphys enclose $task -o run/c0.json
pcbphys enclose $task --extra-levels 1 -o run/c0-fine.json
pcbphys limits run/c0-fine.json $spec -o run/limits.json
pcbphys batch run/c0.json examples/batch.json -o run/batch-intervals.json
pcbphys compare-limits artifacts/bounds/c0_width_1.json artifacts/bounds/c0_width_3.json $spec --margin-v 1e-6 -o run/comparison.json
$LASTEXITCODE  # 3，只有远端能分出优劣
~~~

[原网格](../artifacts/bounds/return_coupon.json)与[加密一档](../artifacts/bounds/return_coupon_fine.json)分别有 63,552 和 254,208 个复核三角形。取样焊盘电位按接触范围内铜面的面积平均，正端恒为 TP5。下表为加密后的近似显示值，单位 µV。决策使用 JSON 中未截短的数值。

| POWER / ANALOG 电流 mA | 远端 TP5 − TP4 | 附近 TP5 − TP6 | 可判断的现象 |
|---|---:|---:|---|
| +100 / 0 | [601.321, 603.350] | [−6.229, −4.289] | 附近为负，绝对偏移较小 |
| 0 / +100 | [606.588, 608.601] | [+4.296, +6.222] | 附近为正，读数方向翻转 |
| +100 / +100 | [1208.028, 1211.831] | [−1.818, +1.818] | 附近极性未定 |
| +100 / −100 | [−5.946, −4.573] | [−11.175, −9.861] | 远端绝对偏移较小 |

[D0 四线试片](coupon.md)的 B 路含两次换层。`all_forward` 时，100 mA 四线读数在[轴向孔壁](../artifacts/bounds/four_wire.json)下约为 [916.50, 919.35] µV，在[周期薄壳](../artifacts/bounds/four_wire_shell.json)下约为 [923.40, 926.05] µV。两者区间分开说明在这里可以辨认**模型选择**的影响。两个任务协议不同，不能据此把同一块实物排出两种优劣，也不能推断哪一个数值更接近成品。

## 适用条件和状态

`enclose` 支持理想边或面电极、均匀边或面注流、有限比接触电阻、集中电阻、多层与多岛、等势孔环及周期薄壳孔壁。高阻探针只读电位，不把焊盘短成一片等势体。面积探针边界会作为复核网格的几何约束。主计算保留原先的网格，因此主报告读数不等于复核区间中心，区间也没有义务覆盖另一套离散网格上的近似读数。

普通二维点取值在 $H^1$ 能量空间中没有通用的连续性上界，理想点注流可产生对数奇异性。含点探针的目标记录为 `null`，整个请求 `abstain`。可以使用 `--ports-only` 只取驱动功率，或重复 `--observation ID` 指定支持的观测。例见[直条端口](../artifacts/bounds/strip.json)与[只选端头的 Kelvin 任务](../artifacts/bounds/kelvin_terminal.json)。需要现场可复现的面积观测时，应显式给出实际焊盘或探针接触区。

- `status=ok` 表示基础报告通过且成功构造了所选区间。检查每个 `observation_sign`、`kelvin_error_sign`，其中 `1`、`−1` 和 `null` 分别表示正、负和无法严格区分。即使确认精确零也无正负方向。
- `observation_width_within_tolerance`、`kelvin_width_within_tolerance` 和 `power_width_within_tolerance` 检查**全宽**。电压限为 $a\|I\|_1+r|V_{\rm mid}|$，功率限为 $a\|I\|_1^2+r|P_{\rm mid}|$。$a$ 是绝对容差（Ω），$r$ 是相对容差。字段为假仍可能足以判断方向或预算。
- 基础报告弃权或请求了不支持的点读数时返回 3，保留诊断数据。数值求解失败也返回 3，可能仅有 `pcbphys.dc.error/1` 和原因。非法输入、文件不一致、超出计算规模等返回 2。不要把缺失量替换成零。
- 复核上限为 256 列、650,000 个三角形和 5,000,000 个三角形乘列数，仍受任务 `max_nodes` 限制。每档三角形数乘四。`extra_levels` 可取 0 到 3。大规模任务先选少量关键观测。缺少工艺数据时单独扫描可解释的情景。

## 为什么可以给有符号 H 划区间

### 将观测写成独立虚拟激励

令 $a(u,v)$ 是铜面、孔壁、界面和电阻的耗散双线性型。固定每个物理岛的一个电位基准，两端差分激励的总电流自动平衡。端子电压、均匀权重平均电压都是线性泛函。把每个差分观测作为一列等量反向的**虚拟单位注流**，不会改变原来各驱动的物理边界。Kelvin 误差对应的泛函为

$$
\ell_K(u)=\ell_{\rm sense}(u)-\frac{R_{\rm ref}}{R_{\rm shunt}}(u_+-u_-).
$$

这里的 $u_+,u_-$ 是分流器两个实际电极的电位。存在旁路时仍按分流器支路电流计算。各列按驱动、所选观测、所选 Kelvin 误差排列。精确能量矩阵 $G$ 对称半正定，驱动主块是 $Z$，观测与驱动的交叉块是 $H$。

### 下界由连续分片线性电位给出

给定任意列组合 $b$ 与可容许的试电位 $v$，有 $2b(v)-a(v,v)\leq P$。设 $B$ 为增广载荷矩阵，$X$ 为各列 P1 电势，$Q$ 由单元梯度、界面压差和支路损耗独立积分，则

$$
L=B^\mathsf TX + X^\mathsf T B-Q\preceq G.
$$

### 上界由守恒的 RT0 电流场给出

在每个三角形上取最低阶 Raviart–Thomas 电流场。设面积为 $A$，面电导 $g=\sigma t$，重心 $x_c$，给定源电流总量 $S$，界面从外侧流入的总量 $j$。三条边的平均电位组成 Crouzeix–Raviart 插值 $\lambda$。形函数为 $1-2N_i$，其中 $i$ 为对顶点。取

$$
K=-g\nabla\lambda+\frac{S+j}{2A}(x-x_c),\qquad
F_i=-(G_T\lambda)_i+(S+j)/3.
$$

$G_T$ 为边形函数的梯度刚度矩阵，$F_i$ 为外向积分电流。每条边的法向通量为常数。内部共边要求各侧外流之和为零，孔壁内层接点允许三片共边。周期接缝共享边自由度。理想电极或轴向孔环仅约束合计电流，均匀边端子按实际边长分配注入。等势面内部的铜损为零。

三角形径向校正项为 $k(S+j)^2$，其中 $k=\sum_i\|x_i-x_c\|^2/(48gA)$。有限接触另有 $\rho_c j^2/A$。消去界面电流得到

$$
j=\frac{U-\tfrac13\sum_i\lambda_i-kS}{\rho_c/A+k}.
$$

$U$ 表示外部端子电位。上式保留面积观测与接触相交时的 $kS$ 项。将所有片内 $\int |K|^2/g$、界面损耗、集中电阻和孔筒项相加得到互补能量矩阵 $U_b$。可容许通量给出 $G\preceq U_b$。对照关系来自最小耗散原理，要求边界条件与主问题一致。

### 从矩阵界到电压区间

记 $M=(U_b+L)/2$，$D=(U_b-L)/2$。由于 $-D\preceq G-M\preceq D$，任意列组合 $x,y$ 有

$$
|x^\mathsf T(G-M)y|\le
\sqrt{(x^\mathsf TDx)(y^\mathsf TDy)}.
$$

取 $x=e_k$，$y$ 为只在驱动列非零的电流向量，即得到观测 $k$ 的中心与半宽。不同物理岛相互独立，只保留该观测所在岛的电流。不能直接把 $L$ 与 $U_b$ 的非对角元素当成 H 的上下限。总功率用驱动子块的两个二次型直接计算，避免两个大数相减误判微小的净功率。

### 复核和数值边界

程序另算 P1 电流残差、逐边与电极的总电流残差，以及超圆恒等式的偏差。理想算术下 $U_b-L$ 应等于由 $\int |K+g\nabla u_h|^2/g$ 和相应界面、支路差项组成的 Gram 矩阵。前两项残差按单位激励的 A 检查，后一项按每对自阻的几何平均归一化，三个门槛均为 $10^{-7}$。极弱列使用全局对角最大值的 $10^{-10}$ 作归一化下限。上界按观测到的恒等式谱范数偏差和 $10^{-10}$ 对角余量扩展，下界减去 $10^{-10}Q$。功率组合另按未相消的尺度留浮点余量。

这些操作有助于发现错误，**没有实现严格的浮点向外舍入证明**。几何多边形化、接触位置、铜厚、温升、材料、未知器件参数和三维建模偏差均在区间之外。[独立余弦级数](../benchmarks/pad_reference.py)对矩形区域的均匀面积载荷使用 Parseval 余项给出另一对矩阵界。[回归测试](../tests/test_enclosure_analytic.py)检查该级数与解析条带、非对称激励、负转移电压和带旁路的 Kelvin 误差。

## 复用区间矩阵

~~~python
import json
from pathlib import Path
from pcbphys.limits import EnclosedNetwork, enclosed_ranges, compare_voltage

def read(path):
    return json.loads(Path(path).read_bytes())

a = read("artifacts/bounds/c0_width_1.json")
b = read("artifacts/bounds/c0_width_3.json")
spec = read("examples/ranges/return_coupon.range")
net = EnclosedNetwork.from_report(a)
print(net.ports, net.columns)
batch = net.batch([[0.1, 0], [0, 0.1], [0.1, 0.1], [0.1, -0.1]])
k = net.columns.index(("observation", "local"))
print(batch.voltage_interval_v[:, k, :] * 1e6, batch.voltage_sign[:, k])
print(enclosed_ranges(a, spec)["targets"])
print(compare_voltage(a, b, spec, margin_v=1e-6)["targets"])
~~~

`batch` 自动区分普通报告与区间报告。后者的 `voltage_interval_v` 形状为工况数 × 增广列数 × 2，末维为下限、上限。`voltage_sign` 用整数 0 表示未定，±1 表示严格正负。`voltage_width_within_tolerance` 按工况与列，功率字段按工况。`status=ok` 表示区间已算出，调用方需读取具体门槛。每批工况数乘列数不得超过 1200 万。对照[批量输出](../artifacts/bounds/batch.json)。

## 连续范围的预算和排序

`limits` 读取与 [`ranges`](ranges.md) 相同的电流区间和观测列表，在给定物理模型内估计 $\max_I |hI|$ 的下界和上界。每个固定的线性行都有一个最坏角点，故当变化的电流不超过 12 路时可逐角点求区间，将每个区间距零的最小值取最大作为下界、绝对值上限取最大作为上界。超过 12 路时对各系数使用各自误差上限再求和得到保守上界，下界来自中心行的两个可行极点。该方法保留 `lower_bound_witness_a` 及其电压范围。见证电流未必是精确模型的唯一最坏电流。网格变化与相对容差的差值可能在内部最大，`ranges` 中的这一问题须另行处理。

[电流范围](../examples/ranges/return_coupon.range)为 POWER +50 至 +100 mA，ANALOG −20 至 +20 mA。按加密后的[原板结果](../artifacts/bounds/return_limits_fine.json)，远端最坏绝对电压约 [722.678, 725.030] µV，附近约 [5.480, 7.142] µV。上界不超过预算为 `within`，下界严格超出预算为 `exceeded`。因此 500 µV 远端预算超出，10 µV 附近预算满足。附近预算改为 [6 µV](../artifacts/bounds/return_limits_6uv.json) 会得到 `undecided`，退出 3。任何预算之外的硬件裕量仍未知。

高阶复核后，这一 [6 µV 预算](../artifacts/bounds/return_limits_6uv_adaptive.json)的最坏值约为 6.304 至 6.317 µV，可以判为超出。两个报告都保留。所有 `limits` 目标还用 `width_check` 单独检查连续范围内的数值全宽，[全宽规则](adaptive.md)不改变预算退出码。

`compare-limits` 在同协议、同代码、同电流范围下对各目标的最坏绝对偏移分别比较。差值固定为左减右。只有差值区间严格落在工程等效带的一侧才分出胜负，完全落在带内才标为 `equivalent`，其余为 `abstain`。各目标分别保留两边预算状态。协议不一致时不会计算差值。详见[两种比较器](compare.md)与 [72 组情景](return-sweep.md)。
