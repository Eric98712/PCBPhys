# C++17 求解内核与性能复核

有两种接入方式。在现有 Python 工具中，`--native` 把频率块交给 C++17，Python 负责工程解析、几何预计算、自适应选频、检查和报告。直接集成到 C++ 应用时，可用 `pcbphys::PlanePair` 从平面尺寸、材料、端口及支路出发，完成固定频点的建模、求解、无源性和互易性检查及逐点判限，全程无需 Python。

两条路径共用 ABI 2 频域内核。当前独立 C++ 接口不解析 EDA 文件，不包含自适应扫频、眼图与 HTML。用户应明确指定频点和端口，固定网格仍可能漏掉窄峰。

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

`backend` 包含 ABI 版本和本地库的 SHA-256。示例仓库只分发源码与数值证据，普通 Python 安装无需编译器。

## 独立 C++ 接入

可直接编译 [CMake 工程](../native/pdn/CMakeLists.txt) 和[两块完整算例](../native/pdn/example_plane.cpp)。以下使用系统默认生成器，在仅有 MinGW 的 Windows 环境中，第一行可追加 `-G "MinGW Makefiles"`。

```sh
cmake -S native/pdn -B build/pdn-cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build/pdn-cmake --config Release
ctest --test-dir build/pdn-cmake -C Release --output-on-failure
```

运行构建目录下的 `pdn_example shared` 或 `pdn_example cavity`。多配置生成器的可执行文件通常在 `Release` 子目录内，需和 CMake 生成的共享库放在一起。CTest 覆盖单端口解析解、带去耦的端接、无效输入、16 端口对称性和两例峰值。

若已安装 Python 和 C++ 编译器但没有 CMake，可使用以下命令在 Windows 构建单个可执行文件。构建脚本只调用编译器，运行时不需要 Python、NumPy 或单独的 PCBPhys 动态库。Linux 和 macOS 将命令中的 `.exe` 去掉。

~~~sh
python tools/build_pdn.py --example
build/pdn/pdn_example.exe shared
build/pdn/pdn_example.exe cavity
build/pdn/pdn_example.exe shared --csv
~~~

默认输出驱动与观测坐标、峰值、最大目标比、越界及不确定采样点数。`--csv` 输出转移阻抗实部、虚部、空间截断上界、目标和逐频判定，`--matrix` 输出所有端口对的复数矩阵。两种模式都将数据写到标准输出。程序内置两个可审阅的示例，材料和端口取自 [shared.pdn](../examples/pdn/shared.pdn) 和 [cavity.pdn](../examples/pdn/cavity.pdn)。自定义几何可直接调用[开发接口](../native/pdn/plane_pair.hpp)。

~~~cpp
#include "plane_pair.hpp"

int main() {
    pcbphys::Plane plane{10, 10, 64, 44, 0.15, 4.1, 0.016, 35, 35, 1.724e-8};
    std::vector<pcbphys::Port> ports{{16, 32, 3, 3}, {58, 25, 1.6, 1.6},
                                    {52, 46, 1.6, 1.6}, {21, 28, 2, 2}, {56, 29, 1.6, 1.6}};
    pcbphys::PlanePair model(plane, ports, 30e6);
    auto result = model.evaluate({1e6, 13e6}, {
        {0, 8, 1.8, std::nullopt}, {3, 16, 1.1, 10000}, {4, 10, 0.48, 100}
    });
    auto sense = result.at(1, 2, 1);  // 13 MHz, SENSE <- LOAD
    return sense.compare_mohm(25) == pcbphys::Limit::above ? 0 : 1;
}
~~~

在 CMake 项目中通过 `add_subdirectory(native/pdn)` 加入，应用目标链接 `pcbphys_plane`。平面参数依次为原点、尺寸、净间距（mm）、相对介电常数、损耗角正切、两层铜厚（µm）和电阻率（Ω·m）。端口是中心和尺寸（mm），支路依次为零起始端口序号、电阻（mΩ）、电感（nH）、可选电容（nF）。省略电容表示电压源关断后的串联 RL。`at` 的三个序号依次是频点、观测端、驱动端，`ohm` 是复数 Ω。模型可复用，单次最多 4096 个频率和 16 个端口。输入错误、模型越界与数值失败抛出异常，调用方需停止判限。

### 独立程序与 NumPy 的同频对照

两份实现分别计算几何展开、铜箔扩散、介质导纳和端接，核对 91,029 个复矩阵元素和 7,002 次转移阻抗逐点判定。[核对程序](../benchmarks/pdn_standalone.py) · [记录](../artifacts/pdn/standalone.json)

| 模型 | 线性频点 | 转移幅值峰 | 最大复数绝对差 | 明确超限 / 无法判定 |
| --- | ---: | ---: | ---: | ---: |
| 五端口共享供电 | 3,001 | 13.08564 MHz，281.0893 mΩ | 1.86 × 10⁻¹⁵ Ω | 1,795 / 1 |
| 两端口裸板 | 4,001 | 745 MHz，17.7672 Ω | 1.78 × 10⁻¹⁴ Ω | 200 / 0 |

两例判定逐点一致。裸板的幅值峰在 745 MHz，随频率变化的目标比峰在 744.75 MHz。固定网格与 Python 自适应搜索的峰值存在采样差异。以上结果反映实现一致性，不能替代[独立网格复核](pdn-reference.md)或实测。以下命令需先安装 Python 包，并给出本机可信可执行文件。

~~~sh
python -m benchmarks.pdn_standalone --program build/pdn/pdn_example.exe --out run/native-grid.json
~~~

### 低层 C 接口

[C 头文件](../native/pdn/pcbphys_pdn.h)定义 ABI 2。`pcbphys_pdn_terminate` 接收已经计算好的非均匀阻抗、各端口并联导纳和均匀平面的总导纳。`pcbphys_pdn_block` 还接收低阶空间基和高阶矩，在原生代码中完成整个频率块及误差传播。调用方负责持有这些数组，数组行优先、连续、互不重叠，复数采用双精度实虚交替排列。频率块最多 4096 点、端口数 1–16。返回非零值时丢弃整个输出。函数无全局可变状态。

## 计时与数值一致性

本次在 Windows x86-64、Python 3.13.9、NumPy 2.3.5、MinGW-w64 GCC 8.1.0 `-O3` 下运行，数学库单线程。两个后端都提前预热三次，交替先后顺序各测 61 次。表格是[计时原始数据](../artifacts/pdn/backend.json)中的中位数。每项都包含复矩阵数值检查。固定 620 点测的是 `impedance`，摘要评测还含自适应频率、限值比较、位置、结构化结果和摘要散列。耗时均不含启动、文件读写、第一次构建几何、完整波形序列化或 HTML 渲染。

| 示例 | 端口 | 自适应点数 | NumPy 摘要 ms | C++ 摘要 ms | 摘要倍率 | 固定 620 点倍率 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 低频预算 | 5 | 421 | 4.41 | 3.65 | 1.21× | 1.39× |
| 裸板谐振 | 2 | 168 | 3.78 | 2.47 | 1.53× | 2.03× |
| 共享供电 | 5 | 587 | 6.85 | 5.57 | 1.23× | 1.32× |
| 合成单端口 | 1 | 706 | 3.84 | 2.88 | 1.34× | 1.37× |
| 合成八端口 | 8 | 764 | 14.14 | 10.70 | 1.32× | 1.33× |
| 合成十六端口 | 16 | 793 | 42.62 | 35.48 | 1.20× | 1.37× |

固定 620 点的六组复矩阵最大绝对差小于 $1.1\times10^{-13}$ Ω。另测端口数 1 到 16，逐组计算 37 个频点，共 55,352 个复矩阵元素，并对同一后端实例做了 16 次交错的多线程请求。它们验证两份实现的一致性。物理方程另见[独立对照](pdn-reference.md)。

复算时先将 `OPENBLAS_NUM_THREADS`、`MKL_NUM_THREADS` 和 `OMP_NUM_THREADS` 设为 1，并选用新的输出文件。

```sh
python -m benchmarks.pdn_backend --trials 61 --library build/pdn/pcbphys_pdn.dll --out run/bench-local.json
python -m pytest -q tests/test_pdn_native.py
```

## 后续重构边界

把读取工程、验证原始文件和 JSON 传输也算进去，嘉立创五端口试板上 61 个电容假设的[完整往返](review.md)中位数从 9.75 ms 降至 8.33 ms。该试板与上表的共享供电示例尺寸不同。客户端拿到反馈的时间仍包含 Python 的解析和检查。

对 AI 高频调用，下一步可把自适应频率加密和批量场景控制迁入同一个 C++ API，减少 Python 与原生层往返。眼图的 FFT 和线性代数已调用底层数值库。迁移前应单独测量截面、谐波网络、采样和序列化时间。继续保留当前 NumPy 路径和独立物理对照，逐项核对复数响应、峰值、超标坐标和拒算条件。当前仅验证了本机 Windows 的两套构建方式，其他平台的动态库仍需在对应机器复测。
