# 器件只有阻值范围，怎样评估最坏误差

[电桥任务](../examples/bridge.json) · [电阻与电流区间](../examples/ranges/bridge.resistance) · [输入 Schema](dc.resistance.schema.json) · [快速更新实现](../src/pcbphys/tolerance.py) · [角点结果](../artifacts/bounds/bridge_limits.json) · [逐板与公开数据对照](../artifacts/bounds/resistor_check.json)

**只给有依据的参数设上下限。** 固定板上铜形、接触、器件引脚与温度，对 1 至 10 个集中电阻给定独立、有限、严格正的区间。器件可表示直流分流器、已知引脚之间的欧姆支路，或事先注明范围的等效串联电阻。电阻范围可以来自手册或测量，也可以专用于敏感性试验。`source` 必须说明来源。未声明范围的器件保持任务给定值。

此方法没有识别未知寄生的能力。不知道阻值也没有可信上下限时，只能列明假设或保留判断。它不处理随偏置变化的电阻、自热、非线性器件、控制环路、开关瞬态或频变寄生。改变电阻两端接触面、PCB 铜形或孔铜时需要重建模型。

## 先看一个会漏报的例子

[合成电桥](../examples/bridge.json)的两条支路并联，每条从公共供电端依次经过上臂电阻、10 mm × 2 mm 的均匀铜条、1 mΩ 下臂电阻再回到公共回流端。两铜条均为 35 µm 厚，20 °C，方阻约 0.49257 mΩ。分别在每条铜条正中取 1 mm × 2 mm 的面积平均电位，计算 A 减 B。第二个观测读取上臂 A 的端电压，并用**实际流过 A 的电流**乘固定 1 mΩ 作参考。

上臂 A 和 B 的阻值各自在 0.9 至 1.1 mΩ 内独立变化。驱动电流范围为 0 至 2 A，取 2 A 时闭式解如下。

| A 上臂 mΩ | B 上臂 mΩ | 两个铜条中点差分 µV | A 相对固定参考的 Kelvin 误差 µV |
|---:|---:|---:|---:|
| 0.9 | 0.9 | 0 | −100.000 |
| 0.9 | 1.1 | +100 | −102.241 |
| 1.1 | 0.9 | −100 | +97.759 |
| 1.1 | 1.1 | 0 | +100.000 |

只查所有阻值同时偏高或偏低，会把差分误差始终看成零。令每条铜带电阻为 $R_c$，下臂电阻为 $R_d$。上臂分别为 $R_A,R_B$，两路总电阻为 $T_i=R_i+R_c+R_d$。由分流定律 $I_A=I T_B/(T_A+T_B)$，$I_B=I-I_A$，易得

$$
V_{AB}=(I_A-I_B)(R_d+R_c/2),\qquad
e_A=I_A(R_A-R_{\rm ref}).
$$

程序在整个给定范围内算出的最坏绝对差分电压约 [99.99899, 100.00101] µV。示例 80 µV 预算超出，110 µV 的 A 端 Kelvin 误差预算满足。另有四个阻值角点和三个内部阻值组合各自重新建模，相对上述闭式解的绝对偏差均小于 $10^{-13}$ V。这个极小差值来自矩形铜条的线性解析解恰可由一次单元表示。

## 两步使用

~~~powershell
$spec = "examples/ranges/bridge.resistance"
pcbphys resistor-basis examples/bridge.json $spec -o run/bridge-basis.json
pcbphys resistor-limits run/bridge-basis.json $spec -o run/bridge-limits.json
pcbphys schema --resistance -o run/dc.resistance.schema.json
~~~

`resistor-basis` 对每个待变化电阻采用其区间上端，另加一列与该电阻正负端完全一致的虚拟驱动。在这个基准下执行多档网格主解与 [`enclose`](enclosure.md)。原任务和板文件不变。虚拟端口用于构造矩阵，实际工况中无外部注流。`--extra-levels 1` 可追加一档区间复核。

[保存的基准](../artifacts/bounds/bridge_basis.json)含原输入摘要、原阻值、基准阻值、物理与虚拟端口、完整区间报告和自身摘要。`resistor-limits` 只需该基准和范围文件。可以改电流、预算、阻值下限和上限，但新上限不得超过基准阻值。需要相同的变化器件集合和物理端口，可从已复核的观测中选取子集。可以通过把上下限设为相同值固定某个支路。

~~~python
import json
from pathlib import Path
from pcbphys.tolerance import prepare_resistor_file, resistor_limits

spec = json.loads(Path("examples/ranges/bridge.resistance").read_bytes())
model = prepare_resistor_file("examples/bridge.json", spec)
if model["status"] != "ok":
    raise RuntimeError(model["reasons"])
for tolerance in (0.01, 0.05, 0.10):
    span = [0.001 * (1 - tolerance), 0.001 * (1 + tolerance)]
    spec["resistance_ohm"] = {"RA": span, "RB": span}
    r = resistor_limits(model, spec)
    print(tolerance, r["targets"][0]["worst_abs_interval_v"], r["targets"][0]["budget"])
~~~

- 输入 `pcbphys.dc.resistor-range/1` 的 `operating` 为[电流范围](ranges.md)协议。`resistance_ohm` 按器件标识索引，数组顺序为最小和最大电阻。这里不允许 0 Ω、负阻、无穷大或器件开断。
- 输出 `pcbphys.dc.resistor-limits/1` 的 `targets` 与输入顺序一致。`worst_abs_interval_v` 包含全域最大绝对值，`signed_outer_interval_v` 包含全域有符号读数。`lower_bound_witness_ohm` 与 `lower_bound_witness_a` 给出已找到的可行组合。每一阻值角点的证据另存于 `corners`。
- `within` 表示上限不超预算。`exceeded` 表示至少存在一个组合超过预算，其他组合仍可能正常。`undecided` 表示区间跨预算，整体退出 3。未给预算时为 `null`。输入无效或使用错误基准时退出 2。
- 测试器允许至多 10 个待变化集中电阻，物理与虚拟端口合计至多 128 个。角点、目标和电流见证组合的计算规模上限为 200 万，另限制矩阵更新规模。超过 12 个可变电流时沿用 `limits` 的保守可分离上界。大量器件不能靠这一实现绕开指数增长。

## 为什么不需要每个角点重划网格

采用最大阻值 $R_i^0$ 作为基准，任意目标阻值对应非负新增电导 $d_i=1/R_i-1/R_i^0$。令增广响应矩阵为 $G$，令 $E$ 的第 $i$ 列在虚拟端口位置取 $\sqrt{d_i}$，其余为零。实际电导变化等价于在端口上并联导电支路，得到

$$
F(G)=G-GE(I+E^\mathsf TGE)^{-1}E^\mathsf TG.
$$

这一步只需对待变电阻数量大小的矩阵求解。等价地，对任意载荷向量 $x$ 有

$$
x^\mathsf T F(G)x=\min_q\big[(x-Eq)^\mathsf TG(x-Eq)+q^\mathsf Tq\big].
$$

设基准响应的能量界为 $L\preceq G\preceq U$。右边对每个固定的 $q$ 均保持矩阵序，取最小值之后仍有 $F(L)\preceq F(G)\preceq F(U)$。程序在最小点直接相加耗散项，减少相近大数相减。这里保留原区间对浮点残差的限制，仍没有严格舍入保证。网格敏感性筛查只在基准模型及额外驱动上执行，各阻值组合的区间通过矩阵序传递。

若 Kelvin 参考阻值固定且其实际电阻在变化，原误差列已经减掉 $R_{\rm ref}/R_i^0$ 倍端压，还要额外减掉 $R_{\rm ref}d_i$ 倍更新后的端压。若未指定参考阻值，定义随实际阻值变化，扣减的始终是该器件端压，系数为 1。

## 为什么检查全部阻值角点就够

固定其他电导，只改变某支路电导 $y$。接地后的导电算子发生秩一变化 $A+ybb^\mathsf T$。在给定区间内取正电导参考点，利用秩一更新公式，任意有符号电压都是该电导的线性分式 $(a+by)/(c+dy)$，分母在区间内不为零。同一条变化支路的电流等于 $y$ 乘支路压差，支路压差分子可写为常数，因此支路电流与固定参考 Kelvin 误差同样为线性分式。其一阶导数符号在这一维固定，极值可取在端点。依次对各变量选端点，可将全域的有符号最大、最小值移至角点，最大绝对值随之确定。不同坐标的单调方向可能相反，不能只看全高和全低。

这个结论依赖电阻和电流形成独立笛卡尔积。若电阻共温漂、同批相关或电流共用总功率限，独立区间可作保守外包。违反组合必须另行确认实际可达。不能由有限网格或几个角点推断概率，也不能推广到相对误差比值、局部峰值或非线性电路。

## 真实器件资料能支持到哪一步

Marcus O’Sullivan 的 [ADI 公开试验](https://www.analog.com/media/en/analog-dialogue/volume-46/number-2/articles/optimize-high-current-sensing-accuracy.pdf)第 1 页给出 ULRG3-2512-0M50-FLFSLT，0.5 mΩ、±1%。第 2 页表 1 提供 25 °C、20 A、通电后 1 秒内读取的五种布局结果。将该器件建成理想两端电阻，区间取 [495, 505] µΩ，则端头压降只能在 9.90 至 10.10 mV 内。这个对照刻意省略器件内部电流扩散、焊料和实际布局，只检查**所有取样点等价于理想端头**的假设。

[转录的十个读数](../validation/results/kelvin.csv)中，九个 Kelvin 点位有七个低于该范围。另一个主电流焊盘读数为 12.28 mV，高于范围。只有 C-X 的 9.90 mV 和 D-X 的 10.06 mV 落在范围内。没有给测量误差另加假设。十个点位不是十件独立样品。这个结果揭示理想两端模型无法解释某些实测取样位置，不能解释成 PCBPhys 已复现这些焊盘几何，更不能把差额全部归因于焊料。

[复核脚本](../benchmarks/resistors.py)对控制组使用与电极相连的两段示例铜条，电压直接读取理想电阻两端。铜条会改变驱动端的电压，未参与该端头读数。运行 `python -m benchmarks.resistors` 可更新全部结果。原论文及历史计算边界见[公开测量记录](../validation/README.md)。
