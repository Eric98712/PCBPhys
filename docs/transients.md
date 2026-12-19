# 地弹与辐射风险

[共享回流任务](../examples/bounce/shared.json) · [辐射任务](../examples/emi/return.json) · [数值对照](../artifacts/physics/reference.json) · [独立电路](../benchmarks/external/return_spice.py)

## 从两路电流看到安静端地弹

~~~sh
python -m pcbphys.bounce examples/bounce/shared.json -o run/bounce.json
python -m pcbphys.emi examples/emi/return.json -o run/emi.json
~~~

两个数字端共用一段回流，另一个端口 ADC.GND 不注入电流。0.12 A 与 0.08 A 两路同时在 1 ns 内上升。示例给定共享回流 4 mΩ、0.35 nH，另有各自的局部分支。相对 J1.GND，ADC.GND 在 2.5014 ns 的正峰值为 **105.401 mV**。预算 70 mV，报告标出 B.Cu 的 (18, 16) mm。把第二路的开关时刻都推迟 1.5 ns，最大绝对值低于 65 mV。这里只改变电流假设，板文件保持原样。

~~~python
from pathlib import Path
from pcbphys import bounce
from pcbphys.contract import decode

task = decode(Path("examples/bounce/shared.json").read_bytes())
for shift_ns in [0, 1.5]:
    if shift_ns:
        for point in task["ports"][1]["drive"]["points"][1:-1]:
            point["time_ns"] += shift_ns
    result = bounce.solve(task)
    adc = result["probes"][2]
    print(shift_ns, result["status"], result["verdict"], adc["worst"], adc["contributions"])
~~~

### 端口约定

每行和每列按 `ports` 顺序排列。电流正方向为流入本地地端，远端参考吸收电流之和，报告给出有符号的 `reference_current_a`。矩阵描述相对同一远端地的回流电压，必须互易、半正定。允许负互感及完全共享的奇异矩阵。被动电源平面对的差模阻抗没有独立定义本地地相对远端的位移，不能直接用作这里的矩阵。

- 电压满足 $v_{mV}=R_{mΩ}i_A+1000 L_{nH}\,di_A/dt_{ns}$。输入可来自独立提取、夹具去嵌测量或明确的假设。示例的 R、L 均为假设。求解器没有从板图反推开关回路电感。
- 输入为同一时窗内的 `linear` 或 `smoothstep` 电流。后者在相邻端点间采用 $3u^2-2u^3$。程序合并各路转折时刻，直接平移每段多项式。每段分别检查两端点和导数实根。线性边沿的导数突变会在同一时刻产生左右两个极限，结果中的 `side` 保留这一差别。
- `include_waveform=true` 返回 `knots_ns` 和按区间、端口、升幂存放的 4 个 mV 系数。区间内 $u=(t-t_0)/(t_1-t_0)$。可直接重建波形，无需猜测采样率。
- 核对峰值的各路电阻、电感贡献之和。独立积分输入功，扣除焦耳损耗和两端磁能差。输出的能量以 nJ 计。线性模型只保留 R 与 L，不含平面谐振、趋肤效应、非线性开关、端口负载变化。任何非恒定输入边沿短于声明的 `min_transition_ns` 时只给诊断和 `abstain`，不发超限标记。该阈值由模型提供者定义。

最多 32 端口，合并后最多 4096 段。输入的第一个和最后一个时刻界定观察窗，窗外不外推。在这个有限维模型里不存在 FFT 时窗截断或采样漏峰。它也不预测窗外或未给出的开关事件。

## 在指定方向检查辐射风险

`pcbphys.emi/1` 用电流和三维顶点描述已知路径。可输入含显式回流边的闭合小回路，或由两个端点定义的短共模导体有效长度。共模电流须单独提供。不能把负载总电流自动映射成线缆共模电流。

输入使用米制，顶点和观察点为绝对坐标 mm，频率 Hz。逐频相量为 RMS A 和相位度，时间约定 $\exp(+j\omega t)$。也可输入首尾电流相等的一整周期波形，仅计算给定的正整数次谐波。电流的傅里叶系数由分段多项式积分得到，去掉常量分量，单边正频系数乘 $\sqrt 2$ 转为 RMS。可用 `pcbphys.emi.from_return(task, "IO1")` 复用地弹任务中的输入波形，调用者另行指定实际导体路径。

对于观察方向 $\hat n$，程序对每条直线段的均匀电流解析积分，保留各导体到观察点的相位差。每个源的相位原点是其包围盒中心。相对该中心的源坐标为 $r'$，观察距离为 $r$。自由空间远场采用

$$
E=-j\eta k\frac{e^{-jkr}}{4\pi r}(I-\hat n\hat n^T)
\int I_\mathrm{rms}\,e^{jk\hat n\cdot r'}\,d\ell .
$$

`coherent` 按相位叠加 XYZ 复矢量。只有相位参考一致时才适用。`upper_bound` 对同一频点的各源场强模求和，作为该模型内相位未知时的上界。不同频率各自比较，避免将不相关的谐波相干相加。输出 `screened_uv_m` 和工程预算以 µV/m 为单位。正的 `margin_db` 表示有余量，场为零时留空。风险标记给出该方向与频点下最大单源贡献的几何中心。

只有导体总长不超过最短波长的 1/10，且每个观察距离至少是最长波长的 2 倍时才计算。退化回路、越界长度和近场请求返回 `abstain`。示例边向观察点 300 MHz 上界为 **146.55 µV/m**，预算 70 µV/m。这里按预设方向、频点和工程预算筛查。未求解机箱、镜像地、线缆谐振、近场或法规接收机检波。始终返回 `compliance=not_assessed`。

## 独立复核

- 用 ngspice 的两路行为电流源、各自 R/L 和共享 R/L 显式搭建电路。最大步长 5、2、1 ps 分别得到三处正峰最大差 0.00701、0.00160、0.00041 mV。1 ps 时全时域最大点差 0.158 mV，均方根差 0.00196 mV。两种求解共用声明的元件值，无法验证未测的寄生参数。
- 对矩形环沿边观察和短电流元横向观察，分别用标量闭式解与独立数值积分复核三频点的复场，最大相对差均小于 $10^{-8}$。两种计算使用相同的自由空间假设。
- `--core` 启用 [C++17 共享核](../native/transients/pcbphys_transients.h)，覆盖 R/L 投影和极值、周期频谱、远场积分、器件阻抗。复算可用 `python -m benchmarks.external.return_spice --library PATH_TO_NGSPICE --core PATH_TO_CORE -o run/return.json`。
