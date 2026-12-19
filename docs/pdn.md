# 目标阻抗与电源平面多端口评测

这个入口回答两个问题。在指定位置注入 1 A 小信号时，该点本身看到多大的复阻抗？同一电流会在另一个观测点产生多大的电压？对模拟采样供电而言，后者对应干扰源与敏感点之间的转移阻抗。

程序接受一对连续、重合的矩形铜面及显式端接。适合比较配电平面、端口位置和器件假设。开槽、任意形状覆铜、多组相互耦合的平面、过孔电磁场、封装与芯片需要更多模型。没有实物对照时，请把它当作指定条件下的筛查结果。

## 运行三个例子

在项目根目录安装 `python -m pip install .`，随后执行以下命令。

```sh
python -m pcbphys.pdn solve examples/pdn/shared.pdn -o run/pdn/shared.json --html run/pdn/shared.html
python -m pcbphys.pdn solve examples/pdn/budget.pdn -o run/pdn/budget.json --html run/pdn/budget.html
python -m pcbphys.pdn solve examples/pdn/cavity.pdn -o run/pdn/cavity.json --html run/pdn/cavity.html
```

| 输入 | 问题 | 可复算结果 |
| --- | --- | --- |
| [共享供电](../examples/pdn/shared.pdn) | 数字负载注入，负载与采样端同时观测 | 约 13.064 MHz，负载 301.18 mΩ。约 13.084 MHz，采样端 281.09 mΩ，目标 25 mΩ |
| [低频预算](../examples/pdn/budget.pdn) | 保留同一平面与端接，改用 10 kHz–3 MHz 和分段目标 | 两个探针都通过，最大比值分别约 0.412 和 0.656 |
| [裸板谐振](../examples/pdn/cavity.pdn) | 无端接，观察有限平面对的谐振 | 转移阻抗幅值在约 744.91 MHz 达到 17.77 Ω |

[嘉立创工程案例](jlceda.md)直接从另一对铜面和独立焊盘提取几何，尺寸有差异，采样端峰值约为 281.41 mΩ。不要混用两组数字。[独立有限体积、解析长线与 ngspice 核对](pdn-reference.md)给出了网格、频点和复数误差。

## 输入约定

`.pdn` 是严格 UTF-8 JSON。导出输入和结果结构可运行 `python -m pcbphys.pdn schema task` 或 `python -m pcbphys.pdn schema result`。几何覆盖、端口重叠及引用一致性由运行时继续检查。

- `plane` 声明电源网、回流网、两层名称、矩形最小坐标与尺寸。`dielectric_mm` 是两铜面间净距离，`copper_um` 按电源、回流顺序给出厚度。`rho_ohm_m` 是工作温度的电阻率。`er` 和 `tan_delta` 在分析频带内按常量处理。用 `source` 写明参数来源。
- `ports` 最多 16 个矩形双端口投影，`at_mm` 为中心，`size_mm` 为实际注入和读出区域的长宽。每个端口都是电源面与回流面之间的一个端口。不可重叠。在同一点接多条支路时复用同一个端口 ID。
- `shunts` 最多 128 条并联到端口的支路。关断独立源后的 `source` 仅保留串联 R、L。`decap` 采用串联 R、L、C。`r_mohm` 含接触损耗，`l_nh` 含安装电感，`c_nf` 应尽量给出偏压下的有效电容。没有输入时不补齐任何厂商寄生值。使用 `[]` 表示裸平面对。
- `probes` 最多 32 组。每组 `drive` 和 `observe` 相同时输出自阻抗，不同时输出转移阻抗。可在同一次解算比较多个注入点和多个受扰点。各个激励独立，不进行未知相位的多源叠加。
- 每组限值可用 `budget_mv / step_a`，例如 40 mV ÷ 0.8 A = 50 mΩ。也可用固定的 `target_mohm` 或一列递增的 `{"hz":10000,"mohm":15}` 节点。曲线必须覆盖频带，按频率和阻抗的双对数进行线性插值。这个预算是频域设计约束，不能直接用来预言某次负载跳变的时域最低电压。
- `sweep` 指定起止频率与每十倍频程的初始采样数。支持 1 Hz 到 10 GHz 内的正频率，仍受电气厚度、空间模态、频率点数与模型条件约束。直流压降请用[原有 DC 入口](contract.md)。

## 读结果

`status=ok` 表示能给出结论。`verdict=fail` 表示至少有一项确认超标，命令仍正常退出。`verdict=pass` 仅说明所查采样点都通过。数值余量覆盖门限、薄层条件不满足或求解异常时可能返回 `abstain`。如某个探针已确认超标、另一个尚未分清，整项为 `fail`，各探针保留自己的判定。

- `frequency_hz` 为共享频率轴。每条 `probes[].curve` 给出 `real_mohm`、`imag_mohm`、`abs_mohm`、`target_mohm` 和 `spatial_bound_mohm`，顺序一致。`--summary` 省略整组频率与曲线数组，不能同时生成 HTML。
- `peak_mohm` 和 `peak_hz` 是幅值峰，`worst_ratio` 和 `worst_hz` 是最大幅值与目标比及其对应频率。分段目标下两者可能相距很远。`peak_stable=false` 时，已有的明确超标点仍可作为反例，最高点数值需加密复查。
- `sampled_excess_bands` 按连续的名义超标采样点分组，列出组内峰、相邻未超标点和可确认超标点数。区间端点没有插值成精确交点。
- `markers` 只输出扣除空间截断上界和数值余量后仍超标的观测端口。`at_mm` 是观测中心，`drive_mm` 是注入中心。`root_cause=null` 表明这里没有元件级归因。某一颗电容的参数变化会影响全板多个端口。
- `status=abstain` 时不要把数值当作有效奖惩。CLI 无法建模时退出 3，输入或文件错误为 2，有可用结论为 0。面向 AI 的[逐行接口](review.md)会隐藏弃权任务的指标。

```python
from pcbphys.pdn import impedance, load_task, solve

task = load_task("examples/pdn/shared.pdn")
matrix = impedance(task, [1e6, 13e6])
assert matrix.accepted
indices = {p.id: i for i, p in enumerate(task.ports)}
z = matrix.z_ohm[:, indices["SENSE"], indices["LOAD"]]
print("LOAD to SENSE, mΩ", abs(z) * 1e3)
print(solve(task, include_curves=False)["markers"])
```

`impedance` 的数组下标依次为频率、观测、注入，单位 **Ω**。JSON 曲线使用 **mΩ**。矩阵接口返回指定频率下的复数值、`truncation_ohm` 和网络检查，不执行自适应扫频或门限判定。端口的几何形状与顺序固定时，进程会复用空间展开。源码更新后应重启进程。

## 计算方法和适用范围

采用 $e^{j\omega t}$ 约定，介质厚度 $h$、铜箔厚度 $t_i$ 使用米。忽略外部边缘场与辐射，两片铜的内表面承载等量反向的面电流。有限厚导体采用单面磁扩散，单位方块串联阻抗与单位面积并联导纳为

$$
\gamma_c=\sqrt{j\omega\mu_0/\rho},\qquad
z=j\omega\mu_0h+\sum_i \rho\gamma_c\coth(\gamma_c t_i),\qquad
y=\frac{\omega\epsilon_0\epsilon_r}{h}(\tan\delta+j).
$$

平面对电压满足 $(-\nabla^2+zy)V=zJ$，磁壁边界对应零法向面电流。长宽为 $a,b$ 的矩形上用正交归一余弦基。$k_{mn}^2=(m\pi/a)^2+(n\pi/b)^2$，$\phi_{mn,i}$ 是该基在端口 $i$ 矩形内的面积平均，解析积分带 sinc 因子。用同一分布注入和读出，裸端口矩阵为

$$
Z^0_{ij}=\frac{1}{aby}+\sum_{(m,n)\ne(0,0)}
\frac{z\,\phi_{mn,i}\phi_{mn,j}}{k_{mn}^2+zy}.
$$

第一项是均匀的平面电容及介质损耗。将其保留为独立的电流守恒方程，可避免低频时对两个很大的电容阻抗做差。若 $S$ 表示非均匀项，$Y$ 是端接对角导纳，$u$ 是均匀电位，多个激励右端同时求解

$$
(I+SY)V-\mathbf{1}u=SI_{\rm in},\qquad
\mathbf{1}^TYV+abyu=\mathbf{1}^TI_{\rm in}.
$$

**空间截断。** 默认最长边最高模态序号为 384，另一边按尺寸缩放。动态低阶模态直接求和，远高于工作波数的模态复用 5 项几何级数矩。对漏掉的尾项，用 Parseval 等式得到矩形端口尚未纳入的能量，再用首个遗漏的 $k^2-|zy|$ 除该能量。高阶级数另加余项。Cauchy–Schwarz 给出裸板误差的逐元素估计 $|E|\le uu^T$，这里 $u$ 表示端口误差因子。

对端接后的近似解 $Z$，记 $R=I-ZY$，误差 $D=RE(R^T-YD)$。令 $v=|R|u$，可得逐元素上界 $|D|\le vv^T/(1-u^T|Y|v)$。分母非正时不再给出有限上界，JSON 记为 `null`。该推导针对理想模型的空间截断和级数截断。它不包含浮点舍入、元件差异或实物误差。判定另留 $10^{-8}+10^{-9}\max(|Z|,Z_\text{target})$ mΩ 的数值余量，式中两个阻抗均以 mΩ 计。对每个频点还检查矩阵互易性、耗散及方程残差。

**频率采样。** 对数网格加入目标曲线折点、裸腔模、支路串联谐振和近似等电位平面的 LC 本征频率。随后全带半步复算，并在局部峰、两端、快速相位变化及越限交界处加密。快速相位旋转时用 $1/Z$ 的局部线性近似预测峰值位置，在新频率重新求解完整模型。除了最大值变化，还检查峰顶与两侧相邻点幅值差。默认相对容差 0.5%。[回归测试](../tests/test_pdn.py)含一个原始疏网格会漏峰的极低阻尼 LC 反例。算法没有证明连续频带内不存在更窄的峰。

**筛查条件。** 平面短边至少为净间距的 20 倍，端口两边至少为一个净间距，且 $|\sqrt{zy}|h\le0.3$。这些是本项目选择的模型使用条件，不是制造规范。超出时停止计算。若端口相对板面很小，可提高 `settings.modes` 并检查门限余量。没有依据时不要为了得到通过结果而放宽限值。

## C++17 可选后端

[构建、基准和调用方法](native.md)提供 C++17 静态库、C 接口和 Python 封装。默认使用 NumPy。选择新编译的本机共享库后，`solve` 由 C++ 完成几何预计算、端接、选频、峰值复算及判限，Python 根据返回曲线再次核对结论和观测点。结果中的 `quality.frequency_backend` 为 `cpp17_adaptive_v1`。指定频率的 `impedance` 仍可调用原有的 C++ 频率块接口。两种扫频路径可能选到略有差别的频率，核对曲线时应使用同一组频点。

器件参数没有定值时，可用同一后端多次提交不同的支路假设。固定布局的[九组算例](../artifacts/pdn/standalone.json)逐组重新寻找谐振峰。高阻抗峰可能随电容和安装电感一起移动，单个频率通过不能替代其他频点的检查。重复调用只复用空间模型，不沿用上次的支路、目标或判定。
