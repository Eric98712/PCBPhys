# C++17 信号通道与 PRBS7 眼图

从走线截面的电感、电容、介质能量占比、铜厚和损耗条件出发，C++ 可以独立计算多段通道的复数 S 参数、标称阻抗、传播时间和完整接收波形。输入支持单根线或镜像对称线对。差分激励取奇模，接收端报告两根线的电压差。

需要把结果定位到 PCB 时，使用 `pcbphys.eye`、`pcbphys.jlceda` 或 [`pcbphys.review`](review.md)。Python 读取板文件，核对参考层与几何，按统一数值门限判定并标记。使用本页独立通道库时，由 Python 求解二维截面。改用 [`--core` 统一库](native-core.md)后，[二维场解](native-field.md)也交给 C++。两种入口都保留原始布局布线。

## 先跑一个例子

从源码根目录运行，需要 Python 3.11+ 和 C++17 编译器。以下按 Windows 命名，Linux 将 `.dll` 改为 `.so`，macOS 改为 `.dylib`，可执行程序去掉 `.exe`。使用自编译的可信库，架构须与 Python 一致。

~~~sh
python -m pip install .
python tools/build_si.py
python tools/build_si.py --example
python -m pcbphys.eye solve examples/eye/step.eye --native build/si/pcbphys_si.dll --html run/si/step.html -o run/si/step.json
python -m pcbphys.jlceda solve examples/jlceda/pair.jlc --native build/si/pcbphys_si.dll --summary
build/si/si_example.exe step
python -m pcbphys.eye sections examples/jlceda/step.jlc | build/si/si_example.exe stdin
~~~

- [两层 KiCad 窄段](../examples/eye/step.eye)应得 67.5813 Ω、眼高 0.923791 V、眼宽 0.990721 UI。独立程序的 `step` 内置了这块板的三套冻结截面。
- 最后一行换成[嘉立创四层板](../examples/jlceda/step.jlc)，其窄段与介质不同，得到约 78.33 Ω、眼高 0.880050 V。独立程序只读数值截面，输出没有板上坐标。
- 省略 `--native` 可用 Python 参考实现。启用原生库时，`provenance.backend` 含 `cpp17/si1:` 和库文件 SHA-256。常驻进程用 `--eye-native`，其 `--native` 留给[电源平面](native.md)。任务 JSON 不能选择库。

~~~python
from pcbphys.eye import solve_file
from pcbphys.eye.native import NativeEye

solver = NativeEye("build/si/pcbphys_si.dll")
result = solve_file("examples/eye/buried-6.eye", solver=solver, include_waveform=False)
if result["status"] == "ok":
    print(result["verdict"], result["metrics"], result["markers"])
else:
    print(result["quality"]["reasons"])
~~~

## 独立运行和外部调用

[原生工程](../native/si/CMakeLists.txt)可单独编译。MinGW 环境可在第一条命令末尾加 `-G "MinGW Makefiles"`。多配置生成器的产物一般位于 `Release` 子目录。

~~~sh
cmake -S native/si -B build/si-cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build/si-cmake --config Release
ctest --test-dir build/si-cmake -C Release --output-on-failure
~~~

- 静态库 `pcbphys_channel` 提供[原生 C++ 接口](../native/si/channel.hpp)。`network` 返回每个模态的左反射、传输、右反射，`port` 转换到单端端口，`eye` 接收三组截面和激励。只读旋转表在首次使用相应采样密度时构建。每次调用均重新计算传输和时域响应。
- 共享库 `pcbphys_si` 的 [C ABI 1](../native/si/pcbphys_si.h) 用 `pcbphys_si_make_plan` 确定采样密度和频率上限。`pcbphys_si_eye` 写入逐段阻抗和时延、数值变化、采样判决和 127 × 每 UI 点数个双精度电压。调用方持有所有输入、输出缓冲，长度按元素数给出，数组不得相互覆盖。非零状态应丢弃输出。见[纯 C 调用](../native/si/test_api.c)。
- `pcbphys_si_network` 接受 1–65,536 个 0–1 THz 频点。输出按 `[频率][出端][入端][实部,虚部]` 连续排列。单线顺序为近、远，线对为近 1、近 2、远 1、远 2。零起始时 `S[:,1,0]` 与 `S[:,3,0]` 分别为线对的 NEXT 和 FEXT。这个低层接口不检查 PCB 的准 TEM 频率范围。
- 独立程序 [`si_example`](../native/si/example.cpp) 支持 `step`、`buried-6`、`lossy`、`closed` 和 `stdin`。加 `--csv` 输出完整周期，时间零点已前移标称传播时间。加 `--matrix` 输出标称通道在所有保留谐波上的物理端口响应。默认输出以 `scope=prepared_channel_only` 开头的数值摘要。以上都写入标准输出。

### 分段参数格式

`python -m pcbphys.eye sections` 读取眼图任务，完成几何、截面与采样前置检查。输入不合法时退出 2，模型排除时退出 3，均不输出段数据。输出不包含项目路径、网络 ID 或判限条件。独立程序可由其他工具直接提供同样的空白分隔数字。以下是理想单线的示范，后三行特意使用相同的理论参数，只适合核对解析解。

~~~text
pcbphys.si.sections/1
1 1 50 0
0 0 0 0 0 0
5000000000 100 1 256
50 0.4 0.035 2.5e-7 1e-10 8e-11
50 0.4 0.035 2.5e-7 1e-10 8e-11
50 0.4 0.035 2.5e-7 1e-10 8e-11
~~~

| 行 | 字段顺序 |
| --- | --- |
| 1 | 固定标识 `pcbphys.si.sections/1` |
| 2 | 段数 1–128、模态数 1 或 2、每根线的参考电阻 Ω、有效导电面数 0/1/2 |
| 3 | 电阻率 Ω·m、回流系数、损耗角正切、参考频率、低截止、高截止，频率单位 Hz。无损时面数和这六个值都为零 |
| 4 | 码率 bit/s、10%–90% 边沿 ps、入射全摆幅 V、每 UI 最少采样数 |
| 5 起 | 三组各 N 段，依次为标称、粗网格、缩小计算域。每行先给长度、线宽、铜厚，单位 mm，再按模态给外电感 H/m、电容 F/m、介质能量贡献 F/m。线对先偶后奇 |

三组物理尺寸必须一致。独立接口只核对参数与数值，无法由这些数字推断参考铜是否连续、线对是否对称或原板位置。带板级标记和 `pass/fail/inconclusive` 的结果由上层依据[眼图约定](eye.md)生成。限值附近若数值变化足以影响结论，保留不确定判定。未通过适用性检查的模型不输出波形。

## 计算和复核

按 `exp(+jωt)` 约定，每段独立计算模态二端口，再逐段级联。无损线使用三角函数，等间隔谐波可用相位递推，每 16 点重新锚定。宽带模型包含介质松弛和导体磁扩散，在直流处保留有限串联电阻。无源性用每个模态的二阶 Hermitian 功率矩阵最大特征值检查，无损能量残差转换回单端基底。互易性由对称传输项直接保证。

一个周期含 127 位，每 UI 有 N 个样点。针对样点 `127s+b` 和频谱索引 `r+qN`，先汇总有限带宽内的正负频率项，再做 N 点实逆变换。N 取 64–4096 的二次幂。这样可保留整周期和直流分量。标称、两种截面扰动与缩窄带宽共做四次逆变换，另外复核两种采样相位。六次测量使用同一标称时钟。

[原生复核记录](../artifacts/eye/native.json)包含 12 个输入，其中 9 个可计算、3 个参考铜缺口拒算。两套实现比较 292,608 个波形样点、三组截面合计 102,228 个复数 S 参数、34 项限值和 10 个标记。最大电压差为 2.17 × 10⁻¹⁵ V，复数 S 参数差小于 2.67 × 10⁻¹⁴。另用四线程复算 48 组 1–128 段的通道，与 ABCD 级联及反向接入的结果对照。三种特性阻抗的独立高斯脉冲与多次回波积分最大差约 14.53 nV。

[ngspice 对照](eye.md)用另一种激励与时域算法，三个无损样例在每 UI 256 点时最大波形差约 19.05 µV。与 Python 的逐点差衡量软件一致性。ngspice 复用了相同截面参数，仅检验通道响应。两类检查均未校准真实板材、发射器、接收器或连接器。

## 本机耗时

Windows x86-64，数学库单线程。每格为 Python / C++ 的中位数，单位 ms，均使用每 UI 256 点。通道计算包含激励、三组网络、四次逆变换、六次测量和数值检查。摘要再包含几何、判限、位置和结果摘要哈希。首次提取列每次清空几何和场解缓存，已加载模块与本机库。该列每组 21 个码率，另两列每组 101 个码率，围绕标称值上下浮动 5%，交替后端顺序。每对测量结束后再对照结果，记录中保留逐次耗时。未计进程启动、完整波形 JSON 序列化与绘图时间。

| 样例 | 已提取截面的通道计算 | 预热摘要 | 重新提取和求解截面后的摘要 |
| --- | ---: | ---: | ---: |
| 两层窄线 | 11.14 / 3.74 | 12.77 / 6.38 | 53.20 / 46.02 |
| 四层表面线对 | 9.39 / 2.56 | 12.14 / 5.21 | 70.25 / 65.98 |
| 六层内层线对 | 9.55 / 2.30 | 12.24 / 5.16 | 116.44 / 112.08 |
| 显式有损单线 | 9.20 / 2.51 | 10.35 / 3.41 | 24.49 / 18.53 |

以六层板为例，预热后的 101 次配对评测均由原生路径先完成。清空几何和场解缓存后，21 次中有 19 次原生耗时更短，另外 2 次 Python 路径更快。全新板型和重复修改激励的耗时应分别估算。

KiCad 眼图每次都读取板文件，按文件内容的 SHA-256、网络、参考面、叠层、损耗及数值配置复用最近 32 项成功的几何提取。缓存不保存最终判定。改动文件内容、净空或选层会触发重新提取，读取与解析遇到不同快照时拒算。可调用 `pcbphys.eye.analysis.clear_geometry_cache()` 清除这层缓存。底层二维截面另有独立缓存。嘉立创工程每次重新解析，[端到端往返计时](review.md)还计入进程间传输。

### 重跑

~~~sh
python -m pip install ".[dev]"
python -m pytest -q tests/test_eye_native.py
python -m benchmarks.eye_native --library build/si/pcbphys_si.dll --program build/si/si_example.exe --trials 101 --ngspice D:/eda/bin/ngspice.dll --out run/si-benchmark.json
~~~

将 ngspice 库路径换成本机路径。省略 `--ngspice` 可只做数值对照和性能测试。输出文件须为新路径。复现计时前将 `OPENBLAS_NUM_THREADS`、`OMP_NUM_THREADS`、`MKL_NUM_THREADS` 设为 1。
