# C++17 等温直流求解与分层网格复用

[输入与输出](contract.md) · [物理假设](physics.md) · [功率上下界](bounds.md) · [C 接口](../native/dc/pcbphys_dc.h) · [直接调用示例](../native/dc/tests/test_dc.c) · [复核程序](../benchmarks/dc_native.py)

对同一块板的不同电流组合，先提取一次端口响应，后续可调用 `analysis.network.batch(...)`。改变了线形、过孔或接触位置时，需要重新求解。启用统一原生库可以保留未改动铜层的网格，每次重新计算端口、场量和判定。

## 快速复算

在仓库根目录使用 64 位 Python 3.11+、C++17 编译器与 Eigen 3.4 头文件。`--fetch-eigen` 允许构建工具下载并校验指定的头文件包。已有本地头文件时，可改用 `--eigen <包含 Eigen/Sparse 的目录>`。以下以 Windows 为例，Linux 和 macOS 分别使用构建程序打印的 `.so` 和 `.dylib` 路径。

~~~sh
python -m pip install .
python tools/build_core.py --fetch-eigen
python -m pcbphys solve examples/strip.json --core build/core/pcbphys_core.dll --fields run/dc/strip.npz --case load -o run/dc/strip.json
~~~

最后一条命令在长 20 mm、宽 6 mm、铜厚 35 µm 的均匀铜条上施加 2 A。应得到约 1.641905 mΩ 的驱动电阻、9.52381 A/mm² 的轴向电流密度和 6.56762 mW 的总铜损。按指定的 20 °C 铜电阻率，三项均可用矩形导体解析解复核。

~~~python
from pcbphys.core import NativeCore
from pcbphys.evaluate import solve
from pcbphys.schema import load_job

core = NativeCore("build/core/pcbphys_core.dll")
job = load_job("examples/via_pair.json")
job.settings.levels = 2
with core.activate():
    original = solve(job)
    # 仅在内存中改变内层铜面的一角，保留源文件
    job.copper[1].outline_mm[3][0] += 1.0
    candidate = solve(job)

for a in (original, candidate):
    print(a.report["provenance"]["backend"], a.report["quality"]["reasons"])
    if a.report["status"] == "ok":
        print(a.report["cases"][1]["port_v"]["to_inner"])
print(core.dc.stats()["dc_mesh"])
current = candidate.fields("split")["j_a_per_mm2"]
~~~

这段代码选用三层铜、两档网格。首次求解建六份平面网格。中间层的一角向内缩进 1 mm 后，两侧各两档网格仍可复用，`hits` 增加 4，`misses` 增加 2。对 `split` 工况，内层端口电压应从约 1.13579 mV 变为 1.14114 mV。两次读数的差值还需结合各自的网格误差判断。任何一份结果均须独立检查 `status` 和 `quality.reasons`。即使有诊断场量，弃权任务也禁止作为已收敛结果参与排序。

## 求解链路

1. Python 读取并校验工况，解析 KiCad 或显式几何，构造钻孔后的铜区、接触和回流层。GEOS 负责平面布尔与首档三角剖分。Python 将孔壁展开、接缝绑定与端口权重转换为节点和自由度映射。
2. C++ 将每个已划分的三角形细分为四个相似子单元。相邻单元共享中点，位置按端点编号对排序。平面和孔壁使用同一细分方法，保留跨网格的能量单调性检查。
3. C++ 装配 P1 片电导、薄壳孔壁、集中电阻与有限接触电阻的稀疏矩阵。单独跟踪物理连通分量，每个受激铜岛固定一个电位基准。无激励铜岛保留在拓扑统计中。跨独立铜岛的端口、浮空观测与不在同一铜岛的 Kelvin 参考均拒绝。
4. 对每档网格使用 Eigen 的稀疏 LDLᵀ 分解，一次分解求全部单位电流列。初始 KCL 残差超过 10⁻⁹ A 时改用边压降计算残差，最多三轮迭代修正，仅接受残差降低的更新。
5. C++ 计算驱动矩阵 Z、开路观测矩阵 H、Kelvin 误差、支路电流及分层、接触、孔壁的二次损耗矩阵。损耗从梯度和接触压差独立积分，保留不同端口之间的交叉项。原生场量接口按指定电流向量返回 V、A/mm²、W。求解结束后取场量仍使用原来选择的内核。
6. C++ 核对功率守恒、KCL、互易性、无源性及内部边通量跳变。在满足单片铜边界电极条件时，还求解互补流函数并积分功率上界。Python 继续负责流函数边界映射、多档收敛检查、工况预算、区间组合和报告。独立的高阶包络与公差分析仍使用原有实现。

## 网格有效期

- 缓存按 `NativeCore` 实例隔离。键包含层名、高度和厚度，实际钻孔后铜区和接触约束的二进制几何、过孔规格、孔轮廓边数、网格边长以及上一级网格内容。相同标称边长的直接剖分与逐级细分分别记录。
- 文件按当前内容读取并校验。修改标题可以保留相同网格，同时更新 `kicad_sha256`。改变孔径、镀铜、位置、跨层方式或电极轮廓会使受影响层重新剖分。降低节点上限时仍会复查建网过程所需的预算。
- 接触电阻、探针、材料、温度和电流不作为复用数值解的依据。重新求解时会构造当前孔壁、激励和矩阵，缓存仅保留不可写的平面三角网格副本。修改已返回的场量或坐标不会污染下一次评测。
- 每个实例最多保留 128 份网格，按数组与元数据估算合计不超过 64 MiB。超大网格本次求解正常参与，随后不保留。`core.dc.stats()` 给出命中、未命中、淘汰与超限跳过次数。`core.dc.clear()` 清空这些网格和计数。

## 独立调用与验证

[头文件](../native/dc/pcbphys_dc.h)给出每个缓冲区的单位、形状和所有权。所有矩阵按行连续存放，索引从零开始，计数单位为元素。调用方应保持输入有效并避免缓冲区重叠。返回非零时丢弃所有数值输出。`pcbphys_dc_solve` 的 `passed` 只覆盖代数一致性，单次调用无法判定几何适用性与网格收敛。

~~~sh
python -m benchmarks.dc_native --library build/core/pcbphys_core.dll --trials 9 --out run/dc-local.json
~~~

复算程序比较仓库中的直流任务，在每个工况上检查场量、端口矩阵、损耗、符号和拒算原因。计时包括三种范围，分别为指定最细档网格上的装配与求解、清空平面网格缓存后的两档完整求解、复用网格的两档完整求解。完整求解包含读板、质量门限和内存报告，计时不含进程启动、JSON 序列化及场量导出。每轮改变温度并交替执行顺序。部分改版另逐次对比有无缓存的完整报告，要求逐字段完全相同。比较性能时建议固定 BLAS 线程数。

[复核记录](../artifacts/core/dc.json)中的后端差异反映相同输入和物理模型下的数值一致性。以未校准的层厚、镀铜或接触假设计算时，软件差异不能充当样板实测误差。模型只覆盖指定温度下的欧姆导电，未包含热反馈、趋肤效应、器件有源行为或完整三维电流扩散。
