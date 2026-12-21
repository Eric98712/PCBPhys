# 多边形电源平面对与谐振灵敏度

一对重合的电源面和回流面切掉一个角后，负载端和采样端的阻抗峰会怎样变？换一颗有效电容不同的去耦电容，峰频和峰值各自对参数有多敏感？这里用同一组有限面积端口回答这两个问题。输入全部显式给出，程序只读，不改板。

## 运行

在仓库根目录安装 PCBPhys 后运行。命令行输出的阻抗单位是 mΩ，频率是 Hz，坐标是 mm。

~~~sh
python -m pcbphys.planes examples/planes/polygon.json -o run/planes/polygon.json
python -m pcbphys.planes examples/planes/rectangle.json -o run/planes/rectangle.json
python -m pcbphys.planes examples/planes/sensitivity.json -o run/planes/sensitivity.json
python -m pcbphys.planes --schema request -o run/planes/request.schema.json
python -m pcbphys.planes --schema result -o run/planes/result.schema.json
~~~

| 合成算例 | 观察结果 |
| --- | --- |
| [凹多边形与斜切角](../examples/planes/polygon.json) | 面积 2,606 mm²。约 13.067 MHz 时负载自阻抗达 303.19 mΩ，约 13.088 MHz 时负载到采样端转移阻抗达 280.17 mΩ。两处都超过输入预算 |
| [矩形裸板交叉检查](../examples/planes/rectangle.json) | 100 mm × 60 mm 的轮廓仍走有限元路径，远端幅值峰约 17.7685 Ω，峰频约 744.928 MHz |
| [C2 的三种扰动](../examples/planes/sensitivity.json) | 复用[已有矩形任务](../examples/pdn/shared.pdn)。峰频对有效电容的对数斜率约 −0.508，峰值对有效电容的斜率约 −0.940 |

## 输入与快速调用

顶层 `format` 为 `pcbphys.planes/1`，`pdn` 内嵌完整任务。可直接放入原有的 `pcbphys.pdn/1` 矩形任务，也可采用 `pcbphys.planes.polygon/1`。后者使用 `plane.outline_mm` 坐标环，省去矩形的 `origin_mm` 和 `size_mm`。外轮廓可顺时针或逆时针，允许凹角和斜边。端口必须完整落在轮廓内，互相不可重叠。电源与参考面共享这一个轮廓。两层的铜厚可不同。

端口、电介质、端接、探针、目标曲线与频带的定义见[矩形 PDN 说明](pdn.md)。最多 16 个端口、128 个关断源 RL 或串联 RLC 支路、32 个探针。`include_curves=false` 仅省去各频点的曲线。`sensitivity` 可选，作用于两种轮廓。

如果 AI 每次仅改变端接参数，可以在同一进程内复用几何降阶模型。`impedance` 对 1 至 4096 个指定频点计算完整复阻抗矩阵，返回数组以 **Ω** 为单位，下标顺序为频率、观测端、注入端。它只求标称电路，跳过自适应扫频、预算判定及灵敏度扰动。模型检查失败会抛出 `ValueError` 的子类 `Unsupported`，可用 `exc.reason` 判断原因。

~~~python
from pcbphys.planes import impedance, load_task, solve

task = load_task("examples/planes/polygon.json")
order = {port.id: i for i, port in enumerate(task.pdn.ports)}
matrix = impedance(task, [1e6, 13e6, 30e6])
transfer = matrix.z_ohm[:, order["SENSE"], order["LOAD"]]
print(abs(transfer) * 1000)
report = solve(task)
if report["status"] == "ok":
    print(report["markers"])
~~~

可加 `--core build/core/pcbphys_core.dll` 或传入本机[统一核心](native-core.md)的实际路径。Python 负责校验、几何三角剖分、材料和支路频响、频点调度及结果检查。选择原生后端时，[C++17 内核](../native/planes/planes.cpp)负责多边形有限元组装、稀疏分解、降阶、复阻抗频率块及灵敏度峰值跟踪。矩形自适应扫频沿用现有 C++ 内核。每个后端有独立的几何缓存，参数改变会重新求端接和峰值。

## 带孔平面对

在 `pcbphys.planes.polygon/1` 中，用 `pdn.plane.holes_mm` 给出最多 64 个内环。坐标与外框共用毫米坐标系，每环 3–1024 个顶点，方向不限。每个内环表示求解域内两面共用的反焊盘、安装孔或封闭槽。

[板级 PDN](board.md#带孔平面对和自动去耦) 使用 `overlap_regions` 取两层保存铺铜的有效投影交集，按完整端口选取同一分量，再把其内外环交给 FEM。单面开窗也会从投影交集中扣除。这一近似忽略了另一面剩余铜皮上的独立电流和边缘场，无法还原两层各自的绕行路径。

下面给凹多边形示例增加一条 5 mm × 22 mm 的封闭槽。

~~~python
from pcbphys.planes import load_task, solve

task = load_task("examples/planes/polygon.json")
task.pdn.plane.holes_mm = [[[30, 20], [35, 20], [35, 42], [30, 42]]]
task.pdn.settings.max_edge_mm = 0.5
task.pdn.settings.mesh_rtol = 0.01
report = solve(task)
print(report.get("quality", report.get("detail")))
~~~

孔必须严格位于外框内，孔之间不得相交、相切或嵌套。违反这些条件时 `solve` 返回 `abstain` 和 `invalid_holes`。孔接触或覆盖端口矩形的任何部分都会触发 `port_hole_overlap`。将铜面向内偏移半个介质厚度后，如果铜面断开、内孔合并或与外框相通，返回 `thin_gap`。

孔内不生成三角形。内外边界采用相同的零法向电流条件，均匀模的电容按扣孔后的净面积计算。两级网格都在孔边和端口附近局部加密，子三角形保留端口归属。Python 和 C++ 使用相同的网格与端口标签。超过节点预算或无法收敛时保留拒判。

[两端口算例](../tests/test_planes_perforated.py)采用 100 mm × 24 mm 裸平面对、0.2 mm 介质、相对介电常数 4 和 4 mm × 4 mm 端口。对比中央直径 12 mm 的孔与 4 × 6 个直径 1.6 mm、间距 2.4 mm 的反焊盘，圆均用 24 边形表示。扫频 100–950 MHz，网格最长边取 0.4 / 0.8 mm，单级上限 80,000 个节点，`mesh_rtol=0.01`。单独在 1 MHz 施加等大反向端口电流，按 $L_\mathrm{eff}=\operatorname{Im}(Z_{11}+Z_{22}-Z_{12}-Z_{21})/(2\pi f)$ 提取等效电感。

| 开孔 | 400 MHz 自阻抗幅值 | 400 MHz 转移阻抗幅值 | 转移阻抗主峰频率 | 1 MHz 等效电感 |
| --- | ---: | ---: | ---: | ---: |
| 无孔 | 134.8 mΩ | 1.492 Ω | 744.7 MHz | 0.886 nH |
| 单孔 | 51.7 mΩ | 1.730 Ω | 669.7 MHz | 1.023 nH |
| 24 孔阵列 | 92.1 mΩ | 1.585 Ω | 711.5 MHz | 0.942 nH |

本例的开孔位于首阶纵向模态的强电流区，电流绕行使等效电感增大，主峰向低频移动。其他位置的开孔可能产生不同的频移。400 MHz 靠近自阻抗谷值，因此单独检查这个频点，避免大峰值掩盖局部误差。

## 模型与数值检查

采用均匀介质和磁壁边界。沿用[原平面对模型](pdn.md)的单位方块串联阻抗 $z$ 与单位面积介质导纳 $y$。对一次三角形基函数 $\phi_i$，组装刚度矩阵 $K$、一致质量矩阵 $M$ 和端口面积平均矩阵 $B$。

$$
K_{ij}=\int \nabla\phi_i\cdot\nabla\phi_j\,dA,\quad
M_{ij}=\int \phi_i\phi_j\,dA,\quad
B_{ip}=\frac{1}{A_p}\int_{A_p}\phi_i\,dA.
$$

令 $u$ 为两面间的电压场，$v=B^\mathsf{T}u$ 为端口电压，$Y$ 为并联支路导纳。离散频域方程为

$$
(K+zyM)u=zB(I_\text{in}-Yv).
$$

每个有限面积端口同时使用同一权重进行注入和读出。均匀模式单独保留为电流守恒方程，避免低频时对大电容阻抗做差。非均匀场先按端口解静态泊松方程，再以 $K^+M$ 生成分块 Krylov 子空间。每步移去面积加权均值，并按 $K$ 能量内积正交化。投影质量矩阵对角化一次后，在各频点更新模态分母和小规模端接网络。

`pdn.settings` 的控制量如下。表里的容差是数值筛查选项，不能解释为实物误差。

| 字段 | 默认值 | 用途 |
| --- | ---: | --- |
| `max_edge_mm` | 1.0 | 细网格最长边。粗网格使用两倍边长 |
| `max_nodes` | 50,000 | 单级网格点数预算，上限 80,000。另限点数 × 端口数 × 降阶步数不超过 4,000,000 |
| `steps` | 8 | 分块 Krylov 步数，允许 4–12。与少两步的模型复算 |
| `mesh_rtol` | 0.05 | 每个探针的最大粗细网格复数差除以该探针的最大幅值 |
| `rom_rtol` | 0.0001 | 同一细网格上两个降阶模型的最大复数差，相同归一化方式 |
| `peak_rtol` | 0.005 | 自适应加密后的峰值相对变化和峰顶相邻点幅差 |

`solve` 对所请求的探针检查收敛，`impedance` 对全部矩阵元素检查。两者也检查方程残差、互易性和耗散。多边形报告使用 `spatial_indicator_mohm`，逐点相加粗细网格差和降阶差的模，再留数值余量判断超标。这个经验量没有严格上界保证，`spatial_bound_proven=false`。矩形解析路径继续使用 `spatial_bound_mohm` 表示模型内的空间截断上界。

`status=ok` 时，`verdict=pass` 仅覆盖已检查的采样点。`verdict=fail` 至少需要一个扣除余量后仍超标的采样点，`markers` 给出该观测端、注入端、频率和目标。`root_cause=null`。频率扫描无法排除采样点之间更窄的峰。`status=abstain` 时只保留输入、来源和原因，清空探针和标记，不发布曲线或灵敏度指标。CLI 对可用结果、无效输入、弃权分别退出 0、2、3。

## 读灵敏度

`sensitivity.probe` 选择一条探针，`variables` 最多列出 16 个不同的 `shunt` 和 `parameter` 组合。可选 `r_mohm`、`l_nh` 和 `c_nf`。零值及未提供的参数无法做相对扰动。`fraction` 默认 0.05，允许 0.001 至 0.2。每个变量单独按 $x(1-d),x(1-d/2),x,x(1+d/2),x(1+d)$ 扫频，跟踪频带内部最大 $|Z|$ 峰。分段限值的最差比值可能落在另一个频率。

对峰频或峰幅 $P$，`log_slope` 给出半步结果，`full_step_log_slope` 给出全步核对。实际使用时，对数斜率 −0.94 表示在该标称点附近，单独增加参数 1% 预计使峰幅降低约 0.94%。

$$
S_d=\frac{\log P(x(1+d))-\log P(x(1-d))}
{\log(1+d)-\log(1-d)}.
$$

- 每条曲线用采样点的幅值加减空间与数值余量。可能成为主峰的点必须形成连续窗口。频率范围再向两侧各扩一个采样点。窗口触及频带边界、频率比大于 1.25 或任一侧跌幅不足 0.2% 时弃权。
- 同时比较主峰两侧具有明显谷值、幅度至少为主峰 10% 的竞争峰数，以及与邻峰的几何中点。主峰换位或相对标称频率的对数位移超过 $3d$ 时拒绝跟踪。这是采样曲线上的启发式检查，不能证明电磁本征模身份。
- `empirical_interval` 合并半步、全步窗口的对数斜率范围，再向两侧各加两次斜率差的绝对值。范围跨零或五个标称采样值呈非单调变化时，程序不发布方向。例如 C2 的 ESR 对峰幅有可辨识的负斜率，对峰频的方向则无法分辨。只要仍有一个可用方向，其他分量可单独显示 `abstain`。若全部变量都无法分辨，整项弃权。

这些结果只针对给定器件假设下的局部响应。它们不识别真实故障元件，不推断厂商寄生参数，也不直接给出线路修改指令。

## 独立复算与适用范围

在源码根目录运行 `python -m benchmarks.planes_reference -o run/planes/reference.json`。该脚本也接受 `--core`。复算包括以下三组对照。

1. [独立有限体积参考](../benchmarks/planes_reference.py)用网格中心判断斜边内外，按端口与方格的交叠面积分配电流，直接把 RL 和 RLC 支路写入稀疏电路方程。对凹多边形例的两条探针，在约 1.0084、12.9962、30 MHz 三个频点，与 0.25 mm 阶梯网格比较，1 mm 有限元的最大相对复数差约 1.57%，0.5 mm 有限元约 0.50%。阶梯边界自身有离散误差，不同网格间的差异不要求单调。
2. 矩形裸板的余弦展开给出 744.913 MHz 和 17.7687 Ω。1 mm 有限元与之相比，峰频相差约 20 ppm，峰幅相差约 16 ppm。
3. 覆盖整板的均匀端口只激发常数模。无介质损耗时，平面电容 $C=\epsilon_0\epsilon_r A/h$ 并联一条串联 RL 支路，逐点可用 $Z=(j\omega C+1/(R+j\omega L))^{-1}$ 核对。示例中最大相对复数差小于 $10^{-10}$，低损耗时峰频对 $L$ 的对数斜率约 −0.5。

以上均为合成数值互证，`hardware_validation=not_established`。模型限于一对连续、重合、同质介质隔开的薄平面。以最小旋转外接矩形的短边至少 20 倍介质厚度、端口至少覆盖一个间隙厚度等条件进行初筛。细网格边长不得超过最小端口短边的两倍，且 $|\sqrt{zy}|\,\ell_\text{mesh}\le 0.35$。这些筛查无法保证所有局部结构的薄层近似都成立。模型计算开孔引起的面内电流绕行和有效面积变化。孔边缘场、跨槽耦合、过孔筒和封装、错位平面、多平面耦合、辐射、温度变化及有源稳压器动态均不在范围内。
