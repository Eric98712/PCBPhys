# 统一 C++17 求解器

[项目首页](../README.md) · [C++17 接口](../native/pcbphys.hpp) · [C99 接口](../native/pcbphys_core.h) · [独立算例](../native/core/examples/line.cpp) · [安装与复查](release.md)

在 AI 修改某一段走线、一个负载假设或一个采样时刻后，评测进程可复用仍然有效的截面、网络与网格。求解只读原板。输入超出模型范围、参考面缺失或数值精度不足时，调用方必须处理 `abstain`。上一次成功的结果不能代替当前结果。

## 先跑一批采样任务

需要 64 位 Python 3.11+、C++17 编译器和 Eigen 3.4 头文件。下面使用 PowerShell。已有 Eigen 时，用 `--eigen DIR` 指向含 `Eigen/Sparse` 的目录，也可设置环境变量 `EIGEN3_INCLUDE_DIR`。只有显式传入 `--fetch-eigen` 才允许在未找到本地依赖时从上游下载并校验固定版本。

~~~powershell
python -m pip install .
python tools/build_core.py --fetch-eigen
$lib = (Resolve-Path build/core/pcbphys_core.dll).Path
python -m pcbphys.stream --core $lib --root examples --input examples/sampling-windows.jsonl --stats
python -m pcbphys si examples/si/step.json --core $lib -o run/step.json
python -m pcbphys solve examples/strip.json --core $lib -o run/strip.json
python -m pcbphys.physics --core $lib --root examples examples/physics.jsonl
python -m pcbphys.review --core $lib --root examples --input examples/jlceda/review.jsonl --stats
~~~

Linux 和 macOS 使用构建命令打印的 `.so` 或 `.dylib` 路径。首批包含 6 个任务、24 个采样窗。`pcbphys.physics` 的 [8 行请求](../examples/physics.jsonl)覆盖 7 种任务格式，包含热、地弹、辐射、器件和校准。最后一批包含 7 项评测，其中跨槽任务按模型范围拒算，整批退出码为 3。判断是否能使用数字先看每行 `status`，判断是否超标再读 `verdict` 或具体预算字段。对于模型范围以外的结构，位置仅指示拒算原因。

`--core` 可用于 `pcbphys` 的直流、SI 和耦合命令，也可用于 `pcbphys.stream`、`pcbphys.review`、`pcbphys.eye`、`pcbphys.pdn`、`pcbphys.jlceda`、`pcbphys.loads`、`pcbphys.caprange`、`pcbphys.feedback` 和 `pcbphys.feedback.stream`。新增的 `pcbphys.physics`、`pcbphys.board`、`pcbphys.planes`、`pcbphys.thermal`、`pcbphys.bounce`、`pcbphys.emi` 和 `pcbphys.devices` 也能接入同一库。原有 `--native` 和 `--eye-native` 继续加载独立电源或眼图库，不能与统一库混用。任务不能指定动态库。仅从可信来源编译、加载。程序会核对 ABI 和所需符号，加载失败不切换到另一个数值后端。省略原生参数时默认使用 Python 参考实现。

## 在一个进程内连续评测

~~~python
import json
from pathlib import Path

from pcbphys.core import NativeCore
from pcbphys.stream import Evaluator

core = NativeCore("build/core/pcbphys_core.dll")
with core.activate():
    worker = Evaluator("examples", cache_size=8)
    request = json.loads(Path("examples/sampling-windows.jsonl").read_bytes().splitlines()[0])
    for start in (1950, 2050, 2150):
        request["id"] = f"sample-{start}"
        request["sampling_windows"] = [
            dict(id="far", port="far", start_ps=start, stop_ps=start + 100, limit_v=0.001)
        ]
        result = worker.evaluate(request)
        if result["status"] == "ok":
            print(start, result["sampling"]["readings"][0])
        else:
            print(result["status"], result.get("quality", result.get("error")))
    print(worker.hits, worker.waveform_hits)
    print(core.cache_info()["signal"])
core.clear_cache()
~~~

三次请求都不同，完整回复命中 0 次，已检查的波形命中 2 次。每个 `Evaluator` 自己管理完整回复和波形，丢弃该对象即可释放这些内容。设置 `cache_size=0` 可关闭这两项复用。调用 `core.clear_cache()` 在两次求解之间清空已初始化的数值缓存、几何缓存及计数。它保留当前源码快照，改动求解器代码或库后应重新启动服务。

## P0 实现范围

| 计算 | C++17 执行内容 | 限制与检查 |
| --- | --- | --- |
| 1. 常规 SI | 单线与镜像双线投影、模态级联、二端口或四端口复数 S、无源性及互易性检查 | 直线分段和有效参考面，见 [SI 模型](si-physics.md) |
| 2. 阶跃与 TDR | 10%–90% 高斯边沿、有限带宽、实数逆变换、峰值、单端与差分表观阻抗 | 校验时窗与周期折返，表观阻抗不能唯一反推出板内缺陷 |
| 3. 时域串扰 | NEXT、FEXT 和并联 RC 受扰线近远端电压、绝对峰值时刻与有符号读数 | 对称双线时域通道，保留端口顺序和源幅度 |
| 4. 模拟采样窗 | 闭区间端点插值、瞬时值、区间均值、最坏值及两种降采样相位检查 | 复核网格、边界、时域周期，见[采样约定](sampling.md) |
| 5. 未知端接 | 冻结四端口、共用 RC 区间、无源反射圆盘、方向反转反例、时域电容极值细分 | 频域检查限于所取频点，非线性 ADC 输入不在模型内，见[端接说明](native-loads.md) |
| 6. RLGC | 物理导体坐标下的单位长度矩阵，含直流极限、宽带介质和有限厚导体 | 依赖电阻率、介质和回流假设，不能补全未知封装 |
| 7. 二维准静态 FEM | 单线、等宽和不等宽双线、分层介质、覆膜、真空与介质场、矩阵投影 | 横向二次有限元与纵向模态求解，见[二维截面](native-field.md) |
| 8. 稀疏直流 FEM | 线性三角形装配、孔壁、界面、稀疏解算、多激励、功率、Kelvin、通量和细化 | 等温欧姆模型，见[直流验证](native-dc.md) |
| 9. 非对称耦合 | 正定 L、C 的模态变换、四端口散射级联、复数分段贡献与重构残差 | [不等宽与错位双线](coupling.md)的频域解，保留相位抵消 |
| 10. 增量几何和级联 | KiCad 顶层记录分片、分段网络更新、截面与分层网格复用 | 仍由上层核验连接和板级适用性，片段未变不代表整板有效 |
| 11. 多边形平面对 | 稀疏有限元、降阶、频域阻抗和谐振峰扰动比较 | 两面共用外轮廓与内孔，Python 和 C++ 使用同一份保形网格。峰切换时保留拒判，见[平面模型](planes.md) |
| 12. 热网络 | 稀疏分解、多热源求解和几何投影 | [稳态热与电热](thermal.md)的边界条件、网格生成、温度迭代和收敛判断由 Python 管理 |
| 13. 地弹、辐射和器件 | 回流 R/L 瞬态、周期谱、辐射场与等效阻抗 | [波形和场](transients.md)依赖给定激励，[器件](devices.md)依赖有效参数范围 |
| 14. 统一接口 | C++17 静态库、C99 共享库及 Python 绑定，共用[编译清单](../native/sources.txt) | 包含已有 [PRBS7 眼图](native-si.md)和[自适应电源扫频](native.md) |

Python 继续负责 JSON 与模型校验、精确 CAD 语义、铜皮布尔运算和初始平面剖分、任务编排、数值门限及定位报告。局部回流 `loop` 和换层筛查 `transition` 保留原有路径。当前版本不修改布局布线，不训练模型，也不执行整板三维全波求解。

## 增量计算什么时候失效

- **板文件**按实际字节校验。文件路径、大小、修改时间均不能单独命中。KiCad 记录复用要求原始片段相同，不支持快速分片的语法交还完整解析器。嘉立创记录仍复查版本冲突和删除。只有完整提取成功的窗口能缓存，变更参考层、选择器、叠层或损耗后重新核对。
- **截面**按几何、网格和介质参数区分。每个实例最多 256 项对称截面，原生模态缓存默认 32 MiB。材料变化时只能复用与材料无关且条件匹配的结构。直流保留至多 128 份分层网格，估计上限 64 MiB，孔壁与当前激励重新组装。
- **通道**按标称、频率中点、粗网格、缩小计算域和时域网格等分别保存。材料、频率网格或段数变化时重建。仅局部改段时更新这些段及其上方的合并结果。每种网格的可复用频谱预算为 6 MiB，超过预算直接计算。64 段等分级联只改一段时，复用 63 段并做 6 次合并。
- **线程和版本**以实例隔离。Python 使用上下文选择后端，退出上下文自动恢复。每条独立输入流宜各建一个评测器。原生级联会话一次只允许一个调用者，跨线程并行请独立创建会话。返回的 `backend` 包括 `cpp17/core1:` 和实际共享库的 SHA-256。不同编译产物的摘要可以不同，结果哈希不应跨后端混用。

## C++ 与 C 调用

在安装 Eigen 后可直接用 CMake 构建，无需 Python。

~~~sh
cmake -S native -B build/core-cmake -DCMAKE_BUILD_TYPE=Release -DEIGEN3_INCLUDE_DIR=build/deps/eigen
cmake --build build/core-cmake --config Release -j 2
ctest --test-dir build/core-cmake --build-config Release --output-on-failure
~~~

使用与静态库相同的 C++17 工具链，链接 CMake 目标 `pcbphys` 并包含 [pcbphys.hpp](../native/pcbphys.hpp)。[core_example](../native/core/examples/line.cpp) 用两段 25 mm、50 Ω 无损线，1 GHz 处应有 S₂₁ ≈ −j。修改第二段后复用第一段。原生场解由调用方提供 LP64 BLAS/LAPACK 函数表。Python 使用 SciPy 的 Cython 函数入口并核验签名。CMake 加 `-DPCBPHYS_TEST_LAPACK=ON` 可用兼容的系统库运行[独立截面测试](../native/field/tests/test_lapack.cpp)，也可用 `-DPCBPHYS_SCIPY_BLAS=绝对路径` 指定兼容的 SciPy OpenBLAS 库。

跨语言调用链接 `pcbphys_core` 并包含 [pcbphys_core.h](../native/pcbphys_core.h)。先检查 `pcbphys_core_abi() == 1`，再按各头文件的单位、长度和所有权创建缓冲区。复数按实部、虚部交错存储，出错时丢弃输出。C 接口检查参见[信号](../native/core/tests/test_buffers.c)、[直流](../native/dc/tests/test_dc.c)与[负载](../native/loads/tests/test_loads.c)。直接传入截面和网格时，调用方负责先检查板级物理假设。

0.7.0 保留核心 ABI 1。新增的[多边形](../native/planes/pcbphys_planes.h)、[热网络](../native/thermal/pcbphys_thermal.h)和[瞬态](../native/transients/pcbphys_transients.h)接口分别声明版本。Python 在相应模块第一次调用时核验扩展，旧库缺少该模块时应重编译。C++ 调用方可以用 `PolygonPlane` 和 `ThermalModel` 管理求解对象，或使用 C99 接口。带独立 LAPACK 复核的 CMake 配置包含 15 项测试。器件数据整理、几何判断、测量校准和报告仍由 Python 完成。新模块的计时与独立对照见 [0.7.0 复核表](v0.7.md)。

## 性能与验证

以下是同一台 Windows x86-64 机器上 Python 与 C++ 的配对计时。线性代数库单线程，按轮次交替执行顺序。每组预热后计时，不含进程启动、动态库加载及输出传输。不同类别包含的步骤不同。复现命令见[交付说明](release.md)。

### 连续修改信号通道

每组 31 个不同请求。计时从调用 `Evaluator.evaluate` 到收到结果，覆盖读板、模型检查、数值计算和摘要构造。创建改版文件的时间排除在外。所有组完整回复命中均为 0，只有移动采样窗一组复用波形。[逐次记录](../artifacts/core/signal.json)

| 改动 | Python 中位 ms | 统一库中位 ms | 统一库 P95 ms | 中位加速 |
| --- | ---: | ---: | ---: | ---: |
| 改窄段线宽，每次清缓存 | 29.249 | 24.200 | 27.561 | 1.21× |
| 改同一段线宽，保留其余结构 | 20.240 | 14.816 | 17.219 | 1.37× |
| 六层板远端电容从 3 扫至 7 pF | 36.014 | 8.101 | 9.510 | 4.45× |
| 固定通道，只移动采样窗 | 1.085 | 0.834 | 1.233 | 1.30× |
| 不等宽双线改一段平行长度 | 14.248 | 5.061 | 6.583 | 2.82× |
| 64 段无损线，改第 28 段长度，241 个频点 | 29.699 | 10.956 | 13.121 | 2.71× |

31 个固定任务中，25 个可计算，6 个因参考面或叠层条件拒算。两后端的状态、原因与拒算坐标相同。78,644 个复数 S 参数最大绝对差为 2.16 × 10⁻¹²，158,618 个电压样点为 6.10 × 10⁻¹³ V，60,789 个 TDR 样点为 2.02 × 10⁻¹⁰ Ω 以内。RLGC 各矩阵按对应参考峰值归一化后的最大差为 1.29 × 10⁻¹²。

### 首次截面、换材料与负载扫描

五种截面各扫描 15 种线宽、15 种材料参数，每次解算三档网格与截断范围。[1,350 组矩阵](../artifacts/core/field.json)的最大归一化差为 4.61 × 10⁻¹²。只更换材料时能复用几何相关计算。下表各格为 Python / 统一库的中位数，单位 ms。

| 截面 | 改线宽并清空缓存 | 保留几何，改材料 |
| --- | ---: | ---: |
| 单线 | 8.52 / 5.88 | 7.26 / 1.27 |
| 镜像双线 | 31.17 / 18.43 | 29.46 / 1.92 |
| 内层线 | 36.60 / 19.54 | 37.69 / 3.01 |
| 不等宽双线 | 69.94 / 43.76 | 68.70 / 6.63 |
| 覆膜不等宽双线 | 221.73 / 146.27 | 222.02 / 90.50 |

在 [164 组端接与改线比较](../artifacts/core/loads.json)中，两套实现的方向或预算结论全部一致。冻结网络后只调 RC 假设的中位数从 2.487 ms 降至 1.745 ms，调整无源反射范围从 1.165 ms 降至 0.874 ms。调整平行位置需要 6.31 ms，改净距需要 57.90 ms。连续电容范围的时域极值搜索需要 83.08 ms。对有覆膜、新截面或多档加密的请求，应按具体模型分配时间预算。

### 直流有限元

[18 个任务、47 个工况](../artifacts/core/dc.json)逐一对照电势、电流密度、铜损、端口、观测符号及拒算原因。最大算例为 170,916 个自由度。归一化端口阻抗最大差为 4.85 × 10⁻¹¹。网格不足的算例两种实现均拒算。计时另用两档网格，每组改变温度 9 次。表中为 Python / 统一库的中位毫秒数，首列仅含指定网格上的装配和求解，后两列还包含两档建模和质量判定。

| 测试任务 | 已有最细档网格 | 重建网格 | 保留未变的分层网格 |
| --- | ---: | ---: | ---: |
| 铜条，1,635 自由度 | 8.03 / 1.86 | 34.68 / 20.43 | 34.58 / 12.91 |
| 共享回流，11,347 自由度 | 60.01 / 15.69 | 229.47 / 114.46 | 217.81 / 71.16 |
| 六层板含孔壁，43,024 自由度 | 307.36 / 97.66 | 642.15 / 345.14 | 611.94 / 214.63 |

另一组三层铜结构逐次只修改一层的轮廓。统一库每次保留两层、两档共 4 份网格。9 次改动的完整报告均与清空缓存后的结果逐字段相同，中位时间从 159.48 ms 降至 92.03 ms。

### 这些数字能证明什么

Python 和 C++ 的差值检验同一模型的实现一致性。单独用 ngspice 的分布式电路重算 [24 个采样窗](../artifacts/stream/windows.json)，统一库的预算结论全部相同，峰值最大差约 4.13 µV。两者共用截面 L、C，这项检查可以发现时域重建或加载错误。电磁模型的适用性另见[独立场解及全波对照](coupling-validation.md)和[多层板验证](multilayer-validation.md)。核对成品仍需要对应叠层、端接、夹具和实板测量。这些示例没有经过硬件签核。

在开发环境运行 `python -m tools.audit` 可检查四份记录的同一库摘要、源码及输入指纹、原始计时和数值门限，不加载存档里的动态库。运行 `python -m pytest -q tests/test_core_evidence.py` 可复核记录被删减、错误配对或计时中位数被改动时的拒绝行为。
