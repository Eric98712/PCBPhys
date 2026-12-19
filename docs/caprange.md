# 只知道输入电容的范围，怎样评测采样线

[交互对照](../artifacts/stream/caprange.html) · [窄间距输入](../examples/si/near100-pair.range) · [宽间距输入](../examples/si/near100-wide.range) · [独立计算与电路结果](../artifacts/stream/caprange-check.json) · [采样时刻定义](sampling.md)

**三个典型电容值都满足预算，仍可能漏掉区间内部的超标工况。** 如果只能合理声明输入电容的上下限，就把远端并联电容作为一个连续的未知参数，在同一无源传输线和同一采样窗口上寻找最大干扰。每个候选都使用同一组参数范围和其他固定条件。这个办法需要一个有依据的范围。没有依据时可以做带标签的假设试验，不能给具体器件签核。

## 1. 一个会反转排序的例子

两条微带线平行 50 mm，宽 0.40 mm、厚 35 µm、介质高 0.20 mm，$\epsilon_r=4.2$。入射 1 V，10% 到 90% 上升时间 280 ps。激励线两端 50 Ω。受扰线近端取 **100 Ω**，远端取 1 MΩ 与未知的 2–10 pF 并联。采样区间为入射边沿中点后 **3.15–3.25 ns**，示例预算 1 mV。这里有意换了近端端接和观察时刻，与[近端 50 Ω 的试验](sampling.md)分开解读。

| 线距 | 2 pF | 5 pF | 10 pF | 连续电容范围的最坏峰值 | 接近最坏值的电容 | 1 mV 预算 |
|---|---:|---:|---:|---:|---:|---|
| [0.30 mm](../artifacts/stream/caprange-pair.json) | 0.3520 | 0.2318 | 0.2777 | 1.055885–1.055977 | 2.791 pF | 存在超标工况 |
| [0.80 mm](../artifacts/stream/caprange-wide.json) | 0.1397 | 0.3580 | 0.3733 | 0.393988–0.394078 | 5.859 pF | 当前模型全范围预算内 |

表中电压均为 mV，区间端点向外取整。两条曲线上三点最大值分别为 0.352 和 0.373 mV，按此排序会选较窄间距。把中间的电容也纳入后，较窄间距的最大干扰升到约 1.056 mV，宽间距约为 0.394 mV。两种线距的局部最坏点出现在不同的电容值。**这是比较各设计在声明范围内的最坏表现**。例如 5 pF 时仍是窄间距的窗内电压较低，不能宣称宽间距在每个电容上都占优。

固定近端 100 Ω 后，负载引起的反射会返回受扰线。远端电容改变反射的幅度和相位，在指定时间区间内可能增强、抵消或移动局部峰值。整个系统在每一组固定参数下都线性，并不意味着输出相对电容是线性或单调的。这组条件是在查看过多种端接和时间窗以后找到的反例，不是盲测，也没有估计实际产品中这种问题出现的概率。

## 2. 在自己的设计上运行

安装[发布包](release.md)后，命令行或 Python 均可调用。常规运行不依赖 ngspice。

~~~powershell
python -m pcbphys.caprange examples/si/near100-pair.range -o run/near100.json
python -m pcbphys.caprange examples/si/near100-wide.range -o run/wide100.json
~~~

~~~python
from pcbphys.caprange import solve_file

result = solve_file("examples/si/near100-pair.range")
if result["status"] == "ok":
    m = result["metrics"]
    print(m["worst_case_budget"], m["peak_upper_v"], m["peak_witness_pf"])
else:
    print(result["quality"]["reasons"])
~~~

[输入规范](caprange.request.schema.json)与[结果规范](caprange.result.schema.json)使用 JSON Schema。输入中的 `task` 是带入射边沿及 `victim` 的[双线 SI 任务](si.md)，支持显式几何或受支持的 KiCad 试样。板路径相对输入文件目录。用字典时调用 `pcbphys.caprange.evaluate(request, base_dir=...)`。数值按标明的单位输入，不能用字符串代替。

- `min_pf`、`max_pf` 是**远端全部并联电容**的范围。两者严格递增，允许下限为零。`task.victim.far.capacitance_pf` 是区间内标称值。不要再次把标称值加到上下限上。`source` 写清范围依据和是否为假设。
- `window` 取一个[采样窗口](sampling.md)，可查询近端或远端，起止相同表示单点。无论查哪一端，未知量始终是远端电容。时钟、板材、入射边沿和两端电阻均固定。
- `resolution_v` 是搜索停止的电压分辨率，默认 1 µV。`max_intervals` 是末级子区间数上限，默认 1024，可设为 2–4096。上游 SI 检查未通过、记录不够长、区间细分资源用尽或数值条件不足时，返回 `abstain`，`metrics` 为空。结构或文件错误返回退出码 2，弃权为 3，完成计算为 0。
- `peak_lower_v` 和 `peak_upper_v` 夹住**最大值**的搜索结果，两者不代表曲线的最低值和最高值。`peak_witness_pf`、`peak_at_ps` 给出已试到的接近峰值的工况。它们不保证连续最优解唯一，也没有规定电容位置误差。
- `worst_case_budget` 为 `within` 表示全范围的保守筛查值都在预算内，`exceeded` 表示找到了至少一个明确超标点，`uncertain` 表示无法在数值变化下分辨。没有给预算时为 `not_requested`。退出码 0 也可能得到 `exceeded` 或 `uncertain`。
- `points` 保存所有自适应试点。`intervals` 保存相邻电容、弦线偏差估计和各段上限。`provenance` 含任务、板文件及代码摘要。`result_sha256` 覆盖除摘要字段本身外的结果。`hardware_validation` 始终为 `not_established`。

## 3. 为什么可以检查连续区间

在每个频点，四端口电路对受扰端的出射波满足
$$
(I-S_{vv}\Gamma)b_v=S_{va},\qquad
V_v=(I+\Gamma)b_v.
$$

端口顺序为激励近、受扰近、激励远、受扰远。近端负载固定。记电容数值 $c$ 以 pF 为单位，远端归一化导纳 $y=Z_\mathrm{ref}(R^{-1}+j\omega 10^{-12}c)$，反射系数 $(1-y)/(1+y)$。将二阶方程的行列式和分子同时乘 $1+y$，任一受扰输出的单位入射传递函数都能写为

$$
H(c)=\frac{\alpha+\beta c}{a+bc},\quad D(c)=a+bc .
$$

[求解代码](../src/pcbphys/caprange/transfer.py)对每个频点单独寻找线段 $D([l,h])$ 到原点的最小距离 $d$。若 $b\ne0$，把 $-\mathrm{Re}(a\bar b)/|b|^2$ 限制到 $[l,h]$ 即可。若 $b=0$，取 $|a|$。报告的 `quality.determinant_floor` 取各网格及频点的最小下限。对整个电容范围，若原方程行列式模的下限 $d/\max|1+y|$ 小于 $10^{-7}$，停止计算。

用 $L(c)$ 表示 $H(l)$ 与 $H(h)$ 的线性插值。直接通分可得

$$
|H(c)-L(c)|=
\frac{|b(\alpha b-\beta a)|\,|(c-l)(c-h)|}
{|D(l)D(c)D(h)|}
\le
\frac{|b(\alpha b-\beta a)|(h-l)^2}{4\,|D(l)D(h)|\,d}.
$$

正频率 $k$ 的两端偏差取较大者 $e_k$，按照原 SI 的有限离散高斯阶跃合成。因正负频率成对且减去了触发前初值，单位入射下的时域弦线偏差不超过

$$
e=\sum_{k>0}\frac{4\exp(-\omega_k^2\sigma^2/2)}{N\Delta t\,\omega_k}\,e_k .
$$

直流项与电容无关，按原求解器保留。观测时间上的分段线性插值不放大这个上限。若窗内峰值函数为 $M(c)$，入射幅度为 $A$，则 $M(c)\le\max(M(l),M(h))+Ae$。这一步用到绝对值与最大值的凸性，不需要知道哪个时间点或极性取得最大值。

[搜索程序](../src/pcbphys/caprange/search.py)先在上下限和标称电容求值。对可能改变全局最大值、含变化量的最大值或数值筛查结论的子区间二分。每个试点复用截面和频域参数，重新计算两端电压。计算结束后，用原 SI 求解器独立重算取得最高读数的试点。

## 4. 区间分辨率与模型误差

分别计算主网格、粗网格、小外域和半周期的弦线偏差 $e_m,e_c,e_x,e_s$。比较两条波形时，将两侧的偏差相加。两相隔点重采样对主网格的偏差变化至多为 $2e_m$。以原采样接口的网格、外域、降采样和周期变化之和为 $u(c)$。这里额外用最大电容时全部通道的周期变化作为周期项下限，避免遗漏与电容无关的通道。每个子区间按下式筛查

$$
M(c)+u(c)\le\max_{z\in\{l,h\}}\{M(z)+u(z)\}
+A\,[e_m+(e_m+e_c)+(e_m+e_x)+2e_m+(e_m+e_s)] .
$$

- `screened_ceiling_v` 取各段右侧的最大值。`screened_floor_v` 取所有已算试点 $M-u$ 的最大值并计入计算余量，最低为零。窄间距的下侧筛查值约 1.0496 mV，宽间距的上侧筛查值约 0.4074 mV。
- 电容无关的上游检查在最大电容处执行，静态 RC 时间尺度随电容递增。两端波形的触发前残留、末尾、周期、两种截面变动与隔点插值在整个子区间筛查。隔点变化检查全波形，可能比单点接口只查全程峰值更严格。
- 公式约束的是固定的有限频点、有限带宽、离散时间与分段线性波形模型。每项弦线误差在单位入射下另加 $5\times10^{-12}$ 的数值余量。实际代码用双精度，未用向外舍入的区间算术。上述搜索精度不覆盖浮点误差的严格证明，也不覆盖模型误差。网格与时窗变化是诊断量，不能当成硬件测量的误差界。
- 只允许一个远端并联电容连续改变。若近端阻抗也未知，可用多组固定值分别求解并保留拒算项。没有同时覆盖任意近端阻抗、器件非线性、走线制造偏差、ADC 采样开关或周期性码型。若没有可以辩护的端接范围，建议报告敏感性，不输出器件合格结论。

## 5. 复核和重跑

[第二条计算路径](../benchmarks/caprange_check.py)直接联立端口方程，将正频率逐项求和，使用独立的时间窗端点插值。它和主算法共享四端口和频率定义。检查两条曲线的所有搜索节点、每个末级区间的中点以及每隔 0.05 pF 的 161 个等距位置。去重后分别为 323 和 381 个工况，合计 704 个。所有复核点都在各自的上限内。检查这些点可以发现实现错误，覆盖点间的依据是前述解析公式。

[测试](../tests/test_caprange.py)还覆盖八种分段线路和观察端组合，改变线长、材料、近端 RC、远端阻值、参考阻抗和入射幅度。包含微带线、带状线、无损和宽带损耗模型。每组再用混合接口单点复算六个电容值。最高试点分别出现在下限、上限或内部。这部分只检查软件与不同输入下的数值一致性。

[ngspice 记录生成器](../benchmarks/external/caprange_spice.py)分别在两块板上取五个电容值，包含初步搜索后选出的内部点。每个点用 80、160 段 LC 链积分，保留[原生波形与网表](../artifacts/stream/ngspice-caprange.npz)。两档电路和四端口时域峰值对 1 mV 的判断在 10/10 个工况上一致。相对 160 段的最大绝对差约 0.414 µV，两档电路之间的最大差约 1.132 µV。电路共用同一组准静态 L、C。这是离散电路对照，不能证明每个连续电容值的实物性能。

安装[开发依赖](release.md)后，默认从已保存的波形复算。第一条命令只在重新执行电路仿真时需要，会改写原生记录。请在单独副本中执行。

~~~powershell
python -m benchmarks.external.caprange_spice --library "D:\eda\bin\ngspice.dll"
python -m tools.caprange_replay --timing
python -m tools.audit
~~~

[计时记录](../artifacts/stream/caprange-timing.json)包含两种几何各七次重算。每次清空截面缓存，从读取任务和 KiCad 文件到完整 Python 结果，包含自适应搜索和原 SI 复核。不含进程启动、JSON 排版、写盘与独立电路仿真。
