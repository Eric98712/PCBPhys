# C++17 未知负载与模拟采样误差

用同一组未知端接比较两版走线。给定电阻和输入电容范围，可以检查整个电容区间内的串扰峰值。如果只知道接收端无源，可以用反射系数圆盘检查逐频点的幅度关系。指定采样窗口后，还能搜索使窗口内残余干扰最大的远端电容。

| 评测问题 | 输入 | 输出与边界 |
| --- | --- | --- |
| 固定四端口，更换接收端假设 | [部分平行线](../examples/coupling/partial-4.json)与[负载条件](../examples/coupling/loads/spacing.load) | 指定频点上相对源开路电压的峰值 V/V、对应频率和电容 |
| 两版走线使用同一个未知接收端 | [原版](../examples/coupling/contiguous.json)、[分段版](../examples/coupling/separated.json)和[电容范围](../examples/coupling/loads/band.load) | 排序随电容反转时返回 `load_reversal` 及两组反例，方向留空 |
| 只知道端接无源 | [反射系数半径](../examples/coupling/loads/passive.load) | 在每个被检查的频点考虑同一个负载反射系数，允许直流和短路时两版相等 |
| 在采样窗口搜索最坏电容 | [近端 100 Ω、远端 2–10 pF](../examples/si/near100-pair.range) | 在 3150–3250 ps 内得到约 1.056 mV，见证点约 2.791 pF，超过 1 mV 预算 |

## 从源码复算

以下命令在仓库根目录运行，Windows 使用 `.dll`，Linux 或 macOS 换成对应的 `.so` 或 `.dylib`。已安装 Eigen 时可改用 `--eigen` 指向包含 `Eigen/Sparse` 的目录。

~~~sh
python -m pip install ".[dev]"
python tools/build_core.py --fetch-eigen
python -m pcbphys.loads examples/coupling/partial-4.json examples/coupling/loads/spacing.load --candidate examples/coupling/partial-4-wide.json --core build/core/pcbphys_core.dll
python -m pcbphys.loads examples/coupling/partial-4.json --candidate examples/coupling/partial-4-wide.json --stream --input examples/coupling/loads/requests.jsonl --stats --core build/core/pcbphys_core.dll
python -m pcbphys.caprange examples/si/near100-pair.range --core build/core/pcbphys_core.dll
~~~

第一组比较返回 `lower`。第二组逐行任务包含一次刻意收紧的数值门限，预期三项有判断，一项弃权，退出码 3。第三组得到有效的超标判断，退出码 0。省略 `--core` 可复算 Python 参考路径。

~~~python
import json
from pathlib import Path

from pcbphys.core import NativeCore
from pcbphys.loads import LoadStudy

root = Path("examples/coupling")

def read(name):
    return json.loads((root / name).read_bytes())

core = NativeCore("build/core/pcbphys_core.dll")
with core.activate():
    a = LoadStudy(read("contiguous.json"), base_dir=root)
    b = LoadStudy(read("separated.json"), base_dir=root)

report = a.compare(b, read("loads/band.load"))
print(report["backend"], report["status"], report["quality"]["reasons"])
for row in report["quality"]["diagnostics"]["witnesses"]:
    print(row["c_pf"], row["direction"], row["delta_window_v_per_v"])
~~~

`LoadStudy` 在构造时绑定后端、几何和频率网格。离开 `activate()` 后仍使用同一个负载内核，可以重复计算不同负载。不同后端或不同代码版本生成的两份对象不能直接比较。原板修改后应重新构造对象。替换求解器源码或共享库后需要重启进程。频域报告中的 `backend` 和时域报告中的 `provenance.backend` 记录统一共享库的标识和内容摘要。

## 计算与拒算条件

- **准备一次四端口。** 原生路径直接保留本次耦合求解的标称、粗网格、缩小计算域三套复数矩阵。每套矩阵都含相邻频点之间的中点。主报告仍检查无源性、互易性、能量和各段贡献。拒算任务不保留可用矩阵。改变已知端接时重新消去三个已知端口，仅更换未知电容区间或反射系数半径时复用消元结果。
- **检查电容区间。** 端口传递写成 $H(C)=n/(u+Cv)$。对每个频点检查分母模的区间最小值，覆盖区间内部的极值。比较两版时共同细分电容区间，保留误差范围和排序反转的见证点。预算耗尽仍无法分离时返回 `load_direction_unresolved`。
- **检查无源端接。** 通过分式线性映射计算圆盘最大幅值，并反求得到该幅值的接收端反射系数。两版逐频点比较会抵消公共因子，传播两组数值扰动。系数接近零、分母接近极点或无法证明方向时不宣称改善。
- **检查时域采样。** 在两端联合求解带载四端口，构造远端电容的仿射分式。每个电容点复用同一逆变换计划。半周期复核采用偶次谐波对应的时域折叠，同时保留独立的半周期插值余量。逐段计算弦线误差、网格与计算域变化、周期回绕、前驱、末端残余和两种抽取相位的变化。整段覆盖后，另用普通带载 SI 求解器复算见证点。
- **保留适用条件。** 频域结果只覆盖报告列出的频率与中点。时域结果针对声明的有限频谱、线性并联 RC 和分段线性时间插值。上述方法不包含 ADC 开关采样、器件非线性、板材误差或未声明的负载变化。硬件精度仍需测量校准。

## 独立接口与验证

[公开 C 接口](../native/loads/pcbphys_loads.h)接收独立的频率和矩阵缓冲区，可从 C 或 C++ 调用。`pcbphys_loads_reduce` 消去已知端接，`pcbphys_loads_rc`、`pcbphys_loads_disk` 给出单板结果，`pcbphys_loads_compare_rc`、`pcbphys_loads_compare_disk` 比较共享负载，`pcbphys_loads_caprange` 执行时域区间搜索。复数数组以实部、虚部交错存储，长度单位为双精度数。调用后检查返回码，非零时丢弃全部输出。

[独立 C 算例](../native/loads/tests/test_loads.c)包括解析可知的内部极值、无串扰采样、拒绝过短缓冲区和无源幅度比较。[Python 测试](../tests/test_load_native.py)还会直接求解四端口电压方程，核对三套复数矩阵、区间覆盖、报告摘要、并发调用、时域见证点与拒算原因。

~~~sh
python -m pytest -q tests/test_load_native.py
python -m benchmarks.load_native --library build/core/pcbphys_core.dll --trials 31 --out run/load-timing.json
~~~

[配对计时程序](../benchmarks/load_native.py)分别统计冻结四端口后更换电容范围、反射系数半径或源阻抗，改变耦合段位置或间距，以及时域连续电容搜索。每个输入交替安排两种后端的先后顺序，计时结束后复核方向与数值。布局变更使用 61 个报告频点，固定四端口使用 161 个。计时包含 Python 接口和数值检查，排除进程启动、首次准备、输出文件与进程间传输。时域搜索最多取 9 组，改变间距最多取 31 组。输出路径须为新文件。

[频域算法边界](loads.md) · [时域电容区间](caprange.md) · [耦合模型](coupling.md) · [采样窗口](sampling.md)
