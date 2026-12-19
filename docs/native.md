# C++17 求解内核与性能复核

原生后端已经覆盖矩形平面对的频域计算块。每次传入一批频率的材料参数、端接导纳及同一个几何展开，返回完整复阻抗矩阵、空间截断估计和最大缩放残差。实现中没有 Python 依赖。工程解析、展开预计算、频率选择、无源性和互易性检查、眼图及报告目前仍由 Python 负责。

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

可直接编译 [CMake 工程](../native/pdn/CMakeLists.txt) 和[无 Python 的最小调用程序](../native/pdn/test_pdn.cpp)。以下使用系统默认生成器，在仅有 MinGW 的 Windows 环境中，第一行可追加 `-G "MinGW Makefiles"`。

```sh
cmake -S native/pdn -B build/pdn-cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build/pdn-cmake --config Release
ctest --test-dir build/pdn-cmake -C Release --output-on-failure
```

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

对 AI 高频调用，下一步可把频率加密、几何预计算以及批量场景控制迁入同一个 C++ API，减少 Python 与原生层往返。眼图的 FFT 和线性代数已调用底层数值库。迁移前应单独测量截面、谐波网络、采样和序列化时间。继续保留当前 NumPy 路径和独立物理对照，逐项核对复数响应、峰值、超标坐标和拒算条件。当前仅验证了本机 Windows 的两套构建方式，其他平台的动态库仍需在对应机器复测。
