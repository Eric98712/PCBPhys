# C++17 求解内核与性能复核

项目提供两个独立的 C++17 库。[信号通道库](native-si.md)计算多段传输线、S 参数和 PRBS7 眼图。本页介绍矩形电源平面对的建模、扫频、峰值加密、无源性与互易性检查、逐点判限和超标位置。两个库可以在[同一常驻进程](review.md)中使用。

| 使用环境 | 入口 | 返回内容 |
| --- | --- | --- |
| Python、嘉立创工程或常驻 JSONL | `--native` 指向可信共享库 | 与默认接口相同的报告格式，另有原生后端标识 |
| 独立 C++17 程序 | [`PlanePair::evaluate`](../native/pdn/plane_pair.hpp) 或 [`pcbphys::sweep`](../native/pdn/adaptive.hpp) | 指定频率的复矩阵，或各探针的自适应曲线、频段和标记 |
| C 或其他语言 | [`pcbphys_pdn_scan`](../native/pdn/pcbphys_scan.h) | 可复用的模型、独立结果和逐探针判定 |

工程解析、二维线路截面求解、输入校验与报告渲染仍由 Python 提供。独立电源程序直接接收平面对、端口和支路参数，不读取 EDA 文件。所有路径只做评测，不改板。当前电源模型仅覆盖相邻、重合、无开槽的矩形平面对和线性无源端接，详见[模型条件](pdn.md)。

## 快速使用

需要一套可用的 C++17 编译器。Windows 可使用 MinGW-w64，或在 Visual Studio 的开发者终端里选择 `--compiler cl`。Linux 可用 GCC 或 Clang。第一次运行先安装 `python -m pip install .`。在源码根目录执行以下命令。

```sh
python tools/build_pdn.py
python -m pcbphys.pdn solve examples/pdn/shared.pdn --native build/pdn/pcbphys_pdn.dll --summary
python -m pcbphys.jlceda solve examples/jlceda/plane.jlc --native build/pdn/pcbphys_pdn.dll --html run/pdn/native.html -o run/pdn/native.json
python -m pcbphys.review --root examples --input examples/jlceda/review.jsonl --native build/pdn/pcbphys_pdn.dll --stats
```

第一行会打印生成库的绝对路径。后面是 Windows 示例，Linux 改用 `build/pdn/pcbphys_pdn.so`，macOS 对应 `.dylib`。最后一条含一个故意跨槽的任务，预期退出码 3。默认不加载任何本机动态库。请只选择自己编译或信任的二进制，任务 JSON 无权指定动态库或命令。共享库与 Python 进程需要相同的 CPU 架构。

```python
from pcbphys.pdn import load_task, solve
from pcbphys.pdn.native import NativeTermination

backend = NativeTermination("build/pdn/pcbphys_pdn.dll")
report = solve(load_task("examples/pdn/shared.pdn"), include_curves=False, solver=backend)
print(report["backend"], report["verdict"], report["markers"])
```

`backend` 包含基础 ABI 版本和本地库的 SHA-256。新版库在 `quality.frequency_backend` 中标记 `cpp17_adaptive_v1`。老的 ABI 2 库未提供扫频扩展时，自动保留 Python 选频、C++ 分块求解。可传入 `NativeTermination(path, adaptive=False)` 做相同对照。扩展版本不匹配会明确报错。普通 Python 安装无需编译器。构建时可用 `--directory` 指定单独的输出目录。

同一个后端最多缓存 8 个原生平面模型。键包括几何、端口位置与顺序、材料、频带上限和模态预算。支路、探针与目标逐次传入，切换 C、ESR、ESL 时会重新扫频。模型只读，可以并发调用。`backend.clear_cache()` 释放缓存。每个 JSONL 请求仍重新读取并核对板文件。

## 独立 C++ 接入

可直接编译 [CMake 工程](../native/pdn/CMakeLists.txt) 和[两块完整算例](../native/pdn/example_plane.cpp)。以下使用系统默认生成器，在仅有 MinGW 的 Windows 环境中，第一行可追加 `-G "MinGW Makefiles"`。

```sh
cmake -S native/pdn -B build/pdn-cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build/pdn-cmake --config Release
ctest --test-dir build/pdn-cmake -C Release --output-on-failure
```

运行构建目录下的 `pdn_example shared --adaptive` 或 `pdn_example cavity --adaptive`。多配置生成器通常把它放在 `Release` 子目录内。示例静态链接 `pcbphys_plane`，无需单独的 PCBPhys 动态库。CTest 覆盖单端口解析解、带去耦的端接、无效输入、16 端口对称性、极窄 LC 峰、频变目标和参数组。有 C 编译器时还会从 C 直接检查模型与结果的生命周期。

若已安装 Python 和 C++ 编译器但没有 CMake，可使用以下命令在 Windows 构建单个可执行文件。构建脚本只调用编译器，运行时不需要 Python、NumPy 或单独的 PCBPhys 动态库。Linux 和 macOS 将命令中的 `.exe` 去掉。

~~~sh
python tools/build_pdn.py --example
build/pdn/pdn_example.exe shared --adaptive
build/pdn/pdn_example.exe cavity --adaptive-csv
build/pdn/pdn_example.exe shared --variants
~~~

示例取自 [shared.pdn](../examples/pdn/shared.pdn) 和 [cavity.pdn](../examples/pdn/cavity.pdn)。所有输出写到标准输出，确认超限也表示计算完成，返回 0。模型无法判定时自适应摘要返回 3。调用者应读取 `verdict`。

| 选项 | 输出 | 阻抗单位 |
| --- | --- | --- |
| `--adaptive` | 峰值与频率、最大目标比及频率、确认超标点、驱动与观测坐标、采样频段 | mΩ |
| `--adaptive-csv` | 每个频点和探针的实部、虚部、空间误差界、目标和判定 | mΩ |
| `shared --variants` | 固定布局，C2 的 9 组电容和安装电感假设，单点和频带结果并列 | mΩ |
| 无选项 | 线性固定网格的转移阻抗摘要 | mΩ |
| `--csv`、`--matrix` | 固定网格的转移阻抗及判定，或所有端口对的复矩阵 | 阻抗及误差界用 Ω，目标用 mΩ |

例如将 C2 假设为 140 nF、1.2 nH，13 MHz 处 LOAD → SENSE 只有 13.73 mΩ，低于目标 25 mΩ。10 kHz–30 MHz 扫频在 8.981 MHz 发现 141.48 mΩ 的峰。九组中只有这一组单点通过，九组都在频带内超限。这些是同一块合成试样上的离散假设，不能推出参数范围内的连续最坏值或超标概率。嘉立创示例的尺寸不同。

~~~cpp
#include "adaptive.hpp"

int main() {
    pcbphys::Plane plane{10, 10, 64, 44, 0.15, 4.1, 0.016, 35, 35, 1.724e-8};
    std::vector<pcbphys::Port> ports{{16, 32, 3, 3}, {58, 25, 1.6, 1.6},
                                    {52, 46, 1.6, 1.6}, {21, 28, 2, 2}, {56, 29, 1.6, 1.6}};
    pcbphys::PlanePair model(plane, ports, 30e6);
    const std::vector<pcbphys::Shunt> loads{
        {0, 8, 1.8, std::nullopt}, {3, 16, 1.1, 10000}, {4, 10, 0.48, 100}
    };
    auto sense = model.evaluate({1e6, 13e6}, loads).at(1, 2, 1); // Ω
    auto result = pcbphys::sweep(model, loads, {
        {1, 1, pcbphys::Target::budget(40, 0.8)},  // 40 mV / 0.8 A
        {2, 1, pcbphys::Target(25)}                // LOAD → SENSE
    }, {1e4, 64, 0.005});
    const auto& probe = result.probes.at(1);
    const auto& peak = result.at(probe.peak, 1);  // mΩ
    return probe.marker && peak.magnitude_mohm > 25 &&
           sense.compare_mohm(25) == pcbphys::Limit::above ? 0 : 1;
}
~~~

在 CMake 项目中通过 `add_subdirectory(native/pdn)` 加入，应用目标链接 `pcbphys_plane`。平面参数依次为原点、尺寸、净间距（mm）、相对介电常数、损耗角正切、两层铜厚（µm）和电阻率（Ω·m）。端口是中心和尺寸（mm），支路依次为零起始端口序号、电阻（mΩ）、电感（nH）、可选电容（nF）。省略电容表示电压源关断后的串联 RL。

`evaluate` 的 `at` 依次索引频点、观测端、驱动端，最多 4096 个指定频率。`sweep` 的 `at` 索引频点和探针，支持 1–16 个端口、最多 128 条支路、1–32 个探针、每探针最多 64 个目标折点和整次最多 24,576 个频率。扫频选项依次为起始频率、每十倍频程点数、相对收敛容差和可选频点上限。超出物理或计算条件会抛出 `ModelError`。参数错误抛出 `std::invalid_argument`。两者都应停止判限。

`peak` 索引最大幅值，`worst` 索引最大目标比。`marker` 只在扣除误差和保护余量后仍超限时给出。其坐标是观测位置，不能据此认定具体元件有故障。`bands` 保存名义超限的首尾采样序号和其中确认超限的点数。误差带跨门限或峰未收敛且无确认超限点时返回 `inconclusive`。

### 扫频与误差检查

从对数网格、目标折点、腔模和支路串联谐振出发，程序还在等电位无损近似下寻找反谐振的初始频率。令 $x=\omega^2$，$C_0$ 含平面对电容和零电感的电容支路。非零源电感与各串联 LC 支路满足

$$
C_0-\frac{\sum_s 1/L_s}{x}+\sum_j\frac{C_j}{1-xL_jC_j}=0 .
$$

各极点间函数单调递增，C++ 在每个变号区间二分求根。重复极点仅需一个起点。NumPy 使用等效本征值问题，两种算法的浮点起点、最终点数可有差别。随后对全带加半步点，追踪幅值峰、目标比峰、相位急转和频带端点。局部用 $1/Z$ 预测值得复算的频率。最终阻抗和目标判定均来自有损分布模型的实算点。

峰顶变化与相邻点落差同时检查，默认容差为 0.5%。越限交界再加密至多 4 轮。自适应采样仍可能漏峰，`continuous_band_proof=false`。单个确认超限点可以证明该模型在此点超限，所有采样点均通过也只适用于已求解的频点。

每个频点检查方程残差、互易性与耗散。C++ 对加入数值余量的 Hermitian 耗散矩阵做 Cholesky 分解，质量记录使用 `passivity_check=shifted_hermitian_cholesky`。NumPy 直接计算最小特征值。通过 Python 调用时，还会从返回的实虚部、目标及空间误差界重新计算判定，核对不确定点数和确认超标点。若有冲突，整次请求返回 `native_limit_mismatch`，不发布任何探针标记。

### 独立程序与 NumPy 的同频对照

两份实现分别计算几何展开、铜箔扩散、介质导纳和端接，核对 91,029 个复矩阵元素和 7,002 次转移阻抗逐点判定。[核对程序](../benchmarks/pdn_standalone.py) · [记录](../artifacts/pdn/standalone.json)

| 模型 | 线性频点 | 转移幅值峰 | 最大复数绝对差 | 明确超限 / 无法判定 |
| --- | ---: | ---: | ---: | ---: |
| 五端口共享供电 | 3,001 | 13.08564 MHz，281.0893 mΩ | 1.45 × 10⁻¹⁵ Ω | 1,795 / 1 |
| 两端口裸板 | 4,001 | 745 MHz，17.7672 Ω | 1.78 × 10⁻¹⁴ Ω | 200 / 0 |

固定网格上裸板的幅值峰在 745 MHz，最大目标比在 744.75 MHz。改用自适应采样后，这两个频率分别为 744.913056 和 744.869889 MHz。共享供电例从 228 点加密至 587 点，两个探针的幅值峰分别在 13.063573 MHz 和 13.084226 MHz。另对两例的 `--adaptive-csv` 复核 1,342 次逐点判定，并核对九组支路参数下的两种检查结果。

[100 个合成任务](../artifacts/pdn/adaptive.json)包含 1–16 端口、64 组材料与支路变化、开路与带载条带、4 种采样密度的窄峰、临界目标和模型排除。对两套搜索分别比较结果，随后在 C++ 选定的频点上用 NumPy 复算。36 项通过，58 项超标，3 项处于门限保护带，另 3 项超出模型条件。共核对 243 个探针、106,258 次逐点判定和 125 个超标位置。极低阻尼 LC 例在 6.096536 MHz 附近出现窄峰，四次均检出。它用于测试峰值搜索，参数不代表实际器件。

以上同模型比较检验实现一致性。两种条带还可用有限端口解析解独立计算。13,329 个复数值的最大相对差约为 0.00034%。[有限体积和电路对照](pdn-reference.md)另行记录。这些数值尚未经过实板校准。以下命令需先安装 Python 包，并给出本机可信的程序和共享库。

~~~sh
python -m benchmarks.pdn_standalone --program build/pdn/pdn_example.exe --out run/native-grid.json
python -m benchmarks.pdn_adaptive --library build/pdn/pcbphys_pdn.dll --out run/native-sweeps.json
~~~

### 低层 C 接口

[自适应扩展](../native/pdn/pcbphys_scan.h)使用 `pcbphys_pdn_scan_abi()==1`。调用方将模型指针置空，调用 `pcbphys_pdn_model_new`，每次以新的支路和探针数组调用 `pcbphys_pdn_scan`。结果结构首次使用必须清零。输入数据仅在调用期间借用，返回快照与模型独立。用 `pcbphys_pdn_scan_free` 释放每份快照，最后一个调用结束后用 `pcbphys_pdn_model_free` 释放模型。卸载库之前两者都要释放。可参考[纯 C 调用与释放示例](../native/pdn/test_scan.c)。

`samples` 的维度依次为频点、探针、四个 mΩ 值，最后一维依次为实部、虚部、空间误差界和目标。正无穷误差界表示未能得到有限空间上界。`summaries` 中 `decision` 为 0 通过、1 超标、2 待复核。`witness=-1` 表示没有确认超标点。函数返回 0 表示成功取得结果，返回 10–16 表示模型或数值检查未通过。任何非零返回都不能当作超限判定。

[C 头文件](../native/pdn/pcbphys_pdn.h)定义 ABI 2。`pcbphys_pdn_terminate` 接收已经计算好的非均匀阻抗、各端口并联导纳和均匀平面的总导纳。`pcbphys_pdn_block` 还接收低阶空间基和高阶矩，在原生代码中完成整个频率块及误差传播。调用方负责持有这些数组，数组行优先、连续、互不重叠，复数采用双精度实虚交替排列。频率块最多 4096 点、端口数 1–16。返回非零值时丢弃整个输出。函数无全局可变状态。

## 计时与数值一致性

本次在 Windows x86-64、Python 3.13.9、NumPy 2.3.5、MinGW-w64 GCC 8.1.0 `-O3` 下运行，数学库单线程。[计时记录](../artifacts/pdn/backend.json)包含中位数和第 95 百分位。每种组合预热 3 次，再轮换顺序各测 61 次。分块和完整扫频使用同一份动态库。两者的区别是由谁负责建模、选频和数值检查。

表中耗时均为毫秒中位数。点数按 NumPy / 完整 C++ 列出。中间三列为模型可复用时的摘要评测，倍率为 NumPy 除以完整 C++。最后一列在每次测量前清空几何缓存，顺序为 NumPy / 分块 / 完整 C++。

| 示例 | 端口 | 频点 | NumPy | 分块 | 完整 C++ | 复用时倍率 | 每次重建几何 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 低频预算 | 5 | 421 / 421 | 4.67 | 3.98 | 1.72 | 2.71× | 7.45 / 6.78 / 3.89 |
| 裸板谐振 | 2 | 168 / 168 | 3.97 | 2.76 | 0.55 | 7.20× | 6.01 / 4.61 / 1.25 |
| 共享供电 | 5 | 587 / 587 | 7.01 | 5.64 | 2.21 | 3.17× | 9.72 / 8.25 / 4.27 |
| 合成单端口 | 1 | 706 / 706 | 4.07 | 3.10 | 0.88 | 4.65× | 5.59 / 4.62 / 1.42 |
| 合成八端口 | 8 | 764 / 762 | 14.42 | 10.84 | 5.41 | 2.67× | 17.34 / 13.74 / 9.85 |
| 合成十六端口 | 16 | 793 / 776 | 46.83 | 36.56 | 22.96 | 2.04× | 50.98 / 41.25 / 37.75 |

每项含扫频、复矩阵数值检查、判限、位置、结构化摘要和散列。未计入进程启动、文件读写、完整曲线序列化和 HTML 渲染。以共享供电为例，复用几何时完整 C++ 相对分块实现加速 2.55 倍。十六端口每次重建几何时相对分块实现加速 1.09 倍。重复评测同一布局与每次改变布局时，应分别看对应列。

固定 620 点的六组复矩阵最大绝对差小于 $1.1\times10^{-13}$ Ω。另测端口数 1 到 16，逐组计算 37 个频点，共 55,352 个复矩阵元素，并对同一后端实例做了 16 次交错的多线程请求。它们验证两份实现的一致性。物理方程另见[独立对照](pdn-reference.md)。

复算时先将 `OPENBLAS_NUM_THREADS`、`MKL_NUM_THREADS` 和 `OMP_NUM_THREADS` 设为 1，并选用新的输出文件。

```sh
python -m benchmarks.pdn_backend --trials 61 --library build/pdn/pcbphys_pdn.dll --out run/bench-local.json
python -m pytest -q tests/test_pdn_native.py
```

## 从板文件到 AI 反馈

把读取工程、验证原始文件和 JSON 传输也算进去，嘉立创五端口试板上 61 个电容假设的[完整往返](review.md)中位数从 10.83 ms 降至 5.60 ms，第 95 百分位为 6.93 ms。该试板与上表的共享供电示例尺寸不同。客户端拿到反馈的时间仍包含 Python 的解析和检查。

[眼图计时](native-si.md)分别列出已准备截面的计算、预热摘要、重新读板和求解截面的开销。当前构建记录来自 Windows，其他平台的动态库仍需在对应机器复测。
