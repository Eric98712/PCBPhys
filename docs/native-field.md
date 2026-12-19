# C++17 二维准静态截面求解

[Python 建模约定](si-physics.md) · [双线耦合](coupling.md) · [C 接口](../native/field/pcbphys_field.h) · [直接调用示例](../native/field/tests/test_lapack.cpp) · [数值测试](../tests/test_field_native.py)

给定线宽、铜厚、间隙和一侧或两侧介质，求解截面的静电势，得到单位长度的电容和外电感。原生后端覆盖单线、镜像线对、两条不等宽的线和指定矩形截面的覆盖膜。截面输入没有过孔、拐角和参考层缺口。提取板级通道时仍应让上层检查这些条件。

## 从源码复算

使用 64 位 Python、C++17 编译器和 Eigen 3.4。在仓库根目录执行以下命令。如本机已有 Eigen，可将 `--fetch-eigen` 换成 `--eigen` 和包含 `Eigen/Sparse` 的目录。

~~~sh
python -m pip install ".[dev]"
python tools/build_core.py --fetch-eigen
python -m pytest -q tests/test_field_native.py
~~~

下面按 Windows 命名，Linux 使用 `.so`，macOS 使用 `.dylib`。原生库路径由宿主选定。默认的 Python 求解器仍可用于独立复算和排查差异。

~~~python
from pcbphys.core import NativeCore
from pcbphys.si.section import extract

core = NativeCore("build/core/pcbphys_core.dll")
dims = dict(kind="microstrip", width_mm=0.4, gap_mm=0.27, height_mm=0.2,
            thickness_mm=0.035, er=4.2, resolution=12, extent=18.0)
with core.activate():
    a = extract(**dims)
    b = extract(**{**dims, "er": 4.8})
print(a.c_f_m * 1e12, b.c_f_m * 1e12)
print(core.field.cache_info()["modal"])
~~~

在这组微带线假设下，第一条线的自电容约为 124.397 pF/m，互电容为非对角项的相反数，约为 8.040 pF/m。第二次只改变介电常数时，真空电容矩阵不变，带介质电容需要重算。单次截面结果仅提供网格上的数值解。通道评测还比较网格加密、计算域截断以及传播与采样误差。

## 计算和检查

- **单线与镜像线对**使用半截面求解。单线只激励对称场，线对依次求偶模和奇模。输出包含真空矩阵 `c0_f_m`、带介质矩阵 `c_f_m` 和介质能量贡献 `csub_f_m`，单位均为 F/m。后者由载入介质后的电场能量求得。内层走线使用共同的介质分数损耗模型。
- **不等宽双线**在全宽截面上施加两组独立的单位电压。求解器同时检查电极电荷、总能量、界面通量、互易性和 Maxwell 矩阵的正定性。外电感以 `L = inverse(C0) / c²` 得到。线序调换时，两个矩阵的行、列按相同顺序重排。
- **覆盖膜**在铜与膜所在区域使用二维二次张量积单元，外部各层沿厚度方向仍用模态传播。Eigen 的稀疏 LDLᵀ 分解处理自由节点。支持铜和膜等厚、膜厚超过铜厚以及两侧膜相接的情形。过薄夹层和无法分辨的边界返回数值失败。覆盖膜只改变带介质电容。
- **横向网格**在导体边缘加密。对一致质量矩阵分解得到 `M = L Lᵀ`，对加权导数 `D L⁻ᵀ` 做奇异值分解，避免显式平方条件数。电极的实际位置保留到双精度。若分级网格的末段长度小于等于较小介质间距的 10⁻⁸，直接把主网格延伸到实际端点，避免人为加入一个极窄单元。回归用例检查了线宽刚超过两倍介质高度一个浮点单位时的连续性。
- **失效处理**沿用原来的界面、电荷及能量相对残差小于 10⁻⁷ 的要求。未知端接、非均匀走线的连接过渡、三维不连续、制造偏差和材料色散模型误差需单独评估。通过残差检查不能证明实物精度。

## 重用与失效

每个 `NativeCore` 独立维护截面结果。镜像截面保留最近 256 项，不等宽、覆盖膜分别保留最近 192 项。键包含截面的几何、层序、材料和两个网格参数。长度、码率和激励不会改变截面场。

原生库还可在材料变化时复用更细粒度的结果。默认每个宿主最多保留 256 项、32 MiB 的键与数值数组。该上限不含容器管理开销和求解过程中的临时矩阵。

| 复用内容 | 缓存键的物理来源 |
|---|---|
| 横向波数与模态矩阵 | 每个横向单元的实际宽度、左右边界条件 |
| 均匀层边界导纳 | 模态键、层高、接地或绝缘边界 |
| 真空电场能量与残差 | 归一化几何、上下间距、网格分辨率、截断范围、激励和对称条件 |

缓存按精确双精度值比较，几何变化不会因人为四舍五入被忽略。不同宿主的结果互相隔离。并发读写仅在访问缓存元数据和复制数据时互斥，线性代数计算在锁外完成。清空原生缓存后，已开始的旧计算无法再写回旧的中间量。`core.field.clear_cache()` 清除不等宽、覆盖膜和原生中间量。需要同时清除镜像截面及其余模块时用 `core.clear_cache()`。

## 独立 C 与 C++ 调用

常规 Python 模式通过 SciPy 的 `cython_lapack`、`cython_blas` 接口获取 C 函数指针，逐个检查参数签名。要求 LP64 线性代数接口，即 BLAS 整数为 32 位，矩阵元素为双精度。运行不依赖具体 OpenBLAS 文件名。接口缺失或签名不符会报错。Python 侧只提供已安装的数学库入口及输入输出适配，网格、算子组装、分解调用、边界传播和能量检查均在 C++ 中执行。

独立程序可填写 `pcbphys_field_lapack` 的五个函数，调用无状态的 `pcbphys_field_solve`，也可以通过 `pcbphys_field_cache_create` 创建宿主缓存后调用 `pcbphys_field_solve_cached`。调用方持有层表和输出。仅在返回 0 时读取输出。缓存宿主退出前需等所有调用结束，再调用 `pcbphys_field_cache_destroy`。库与回调在此之前必须保持有效。

[独立示例](../native/field/tests/test_lapack.cpp)给出了带 Fortran 字符长度参数的适配器。以下 Linux 命令假设安装了 gfortran 8 或更新版本 ABI 的 LP64 BLAS 与 LAPACK，并已构建统一库。

~~~sh
g++ -std=c++17 -O2 native/field/tests/test_lapack.cpp -Lbuild/core -lpcbphys_core -llapack -lblas -o build/core/field_check
LD_LIBRARY_PATH=build/core build/core/field_check
~~~

示例分别核对单线的 123.579763 pF/m，以及不等宽双线裸铜与覆盖膜的 7.539434、9.261384 pF/m 互电容。这里单线采用 96 倍介质高度的截断范围，几何与上面的线对不同。

## 性能复算

在同一进程中轮换两种后端的先后顺序，分别改变线宽和下侧介质常数。每次计算三组截面，分辨率与横向截断倍数依次为 (12, 48)、(6, 48) 和 (12, 24)。宽度扫描前逐次清空相关缓存。材料扫描前先计算一次标称几何，此后每次的材料值都不同。两种测试均不计读板、构建任务、库加载、启动和绘图时间。

~~~powershell
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
python -m benchmarks.field_native --library build/core/pcbphys_core.dll --trials 15 --out run/field.json
~~~

[计时脚本](../benchmarks/field_native.py)逐次比对矩阵，用对应两个自项几何平均值归一化每个元素的绝对差。这样极弱的互耦项不会造成误导性的相对误差。输出路径须为新文件。数值差衡量两个实现的一致性，独立场解和实测数据仍需按相同物理条件另行核对。
