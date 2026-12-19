# 多层板稳态热分析与电热反馈

这个入口回答三件事。给定散热边界与材料，在板面上加热一处，其他位置的平均温度会升高多少？恒流工作时，铜阻温漂会把电流重新分到哪里？网格和用户给定的余量是否足以判定板内峰温超限？

[并联铜带示例](../examples/thermal/electrothermal.thermal)向两条支路合计注入 8 A，在第一条铜带额外加热 0.1 W。25 °C 时第二支路承担 3.92191 A，达到热平衡后承担 3.98574 A。两支路连同跨接电阻的焦耳热从 81.9288 mW 升至 90.7245 mW，热网格峰温约为 58.21 °C。这是指定模型下的数值例子。所有报告均标记 `hardware_validation=not_established`，温度和分流尚未经过同板实测验证。

## 运行

在已安装 PCBPhys 的环境执行。示例和命令均以仓库根目录为起点。

```powershell
python -m pcbphys.thermal examples/thermal/plate.thermal
python -m pcbphys.thermal examples/thermal/hotspot.thermal --field -o run/thermal-map.json
python -m pcbphys.thermal examples/thermal/electrothermal.thermal -o run/feedback.json
python -m pcbphys.thermal examples/thermal/supply-6.thermal --core build/core/pcbphys_core.dll
python -m pcbphys.thermal --schema request -o run/thermal-request.schema.json
python -m pcbphys.thermal --schema result -o run/thermal-result.schema.json
```

不加 `--core` 使用 SciPy 稀疏 LU 和 Shapely 多边形求交。指定[统一动态库](native-core.md)后，C++17 负责三角形与热网格裁剪、热网络稀疏 LDLᵀ 分解及多右端项求解，并调用现有原生 DC 内核复算电势、电流和损耗。Python 负责输入、几何适配、材料与热导组装、反馈控制和报告。库缺失热求解接口时直接报错。动态库只由可信主机选择。

| 返回码 | 解释 |
|---|---|
| 0 | `status=ok`，数值检查通过。按温度限值给出 `pass` 或 `fail`，未指定限值时为 `unrated` |
| 2 | 输入、输出路径或动态库无效 |
| 3 | `status=abstain`，保留可用诊断，`verdict=inconclusive`，不生成超限标记 |

`--field` 增加细网格温度数组 `temperature_field_c[layer][y][x]`，单位为 °C。x、y 随板坐标递增，层序遵从输入。`peak` 给出最高温度所在层、单元中心和单元范围。通过数值检查且确定超温时，`markers` 给出一个最热单元作为超限证据。同温单元按层、y、x 顺序选取，`root_cause` 留空。热点只说明观测位置。工具不会改动 PCB。

## 输入与物理约定

输入为 `pcbphys.thermal/1` 严格 JSON，未知字段、重复 JSON 键和非有限量都会被拒绝。长度默认 mm，孔铜厚度用 µm。每个层和散热边界的 `source` 都应说明材料数据或工程假设的来源。

- `board_mm` 为矩形 [xmin, ymin, xmax, ymax]。侧面绝热，板上下表面与同一环境换热，`top_w_m2k`、`bottom_w_m2k` 单位为 W/(m²·K)，一面取零即绝热。上下换热均为零时缺少稳态温度基准。
- `layers` 从顶到底依次列出连续热层，含需要建模的介质。每层有一个厚度方向的温度节点平面。`k_xy_w_mk` 和 `k_z_w_mk` 分别指定面内、厚向导热率，单位 W/(m·K)。给出 `copper_k_w_mk` 时，由嵌入的 DC 铜形计算每格铜面积比例 f，采用 (1−f) k背景 + f k铜。其余层按用户指定的均匀等效材料处理。局部面积混合可能抹平窄缝和细线，需要改变网格检验。
- `sources` 中每个矩形区域在指定层中面均匀注热。`power_w` 是该区域的总瓦数，零功率区域可当作被动测温窗口。交叠区域的功率相加。热源面积平均温度与网格峰温分开报告。
- `vias` 描述额外的导热过孔。`drill_mm` 是成品内径 d，`plating_um` 转为壁厚 t，孔铜面积为 πt(d+t)。孔壁与各段材料并联，分段按孔壁与网格的相交面积分配轴向热导。厚向基材热导扣除外圆对应面积。孔壁投影用 192 边形近似，壁面积归一到理想圆环。面内热导与外表面对流使用原网格截面，未细分孔内空气、孔壁周向温差或孔口三维扩散。
- `limit_c` 是板内单元峰温限值，可以省略。`uncertainty_k` 是决策额外余量，默认 0，供使用者计入已有误差依据。它不会自动估算材料公差、仪表误差和装配散热的不确定性。

### 热阻矩阵

对相邻层 i 和 j，厚向热导为 A / [tᵢ/(2kᵢ) + tⱼ/(2kⱼ)]，均采用 SI 单位。面内按相邻半格热阻串联。外表面以 A / [t/(2kz) + 1/h] 连接环境。每个单元按进出热流守恒离散。

设 K 为组装的热导矩阵，W 每列由一个热源与所有单元的重叠面积归一得到。仅有这些固定热源时，K ΔT = W P。面积平均使用同一组权重，因此热阻矩阵为 **Rθ = Wᵀ K⁻¹ W**，单位 K/W。第 i 行、第 j 列表示仅在 j 区注入 1 W 时 i 区的平均温升。相同区域允许使矩阵半正定。报告中 `site_order` 同时定义行列顺序。

```python
from pcbphys.thermal import site_temperatures, solve_file, verify

report = solve_file("examples/thermal/hotspot.thermal")
verify(report)
temperatures = site_temperatures(report, [[0.75, 0.16], [0.20, 0.10]])
print(report["site_order"], temperatures)
```

`site_temperatures` 使用已通过检查的纯热报告，批量计算各区域平均温度。功率矩阵形状为 [工况, 区域]，每项非负。此接口不检查新工况的局部峰值和网格收敛，不能据此签发峰温判定。要判断新工况，请用新功率重新求解。电热结果中的 Rθ 固定焦耳功率，反映被动热网络。随电流和温度变化的工作点必须重新迭代。

### 双向电热耦合

`electrical.job` 嵌入完整的 [DC 输入](contract.md)，支持显式铜形或相对热任务文件定位的 KiCad 文件。电气铜层的名称、厚度与相对中面间距必须和热层匹配。`electrical.currents_a` 为每个电端口指定本次工作电流，含零值。嵌入 DC 任务的其他 `cases` 与固定 `temperature_c` 不控制本次工况。电热初始温度取环境温度。

1. 预先计算每个 P1 铜面三角形与热单元的相交面积，按三角形面积归一。取局部面积加权温度，按 ρ(T) = ρ₂₀ [1 + α(T − 20 °C)] 更新各三角形电阻率。轴向过孔的每段分别按沿孔线性插值温度的长度平均更新电阻。
2. 用新的电阻率重新组装并解直流网络，保留支路分流和电压变化。三角形焦耳热按相同面积权重分配到热单元。有限接触按 P1 电势差的平方积分求每个三角形的接触损耗，再按面积分配。每段孔壁的 I²R 采用和温度采样相同的权重分配。
3. 电气过孔自动加入热网格，有过孔时必须提供 `electrical.via_k_w_mk`。仅接受轴向电气过孔，壳体过孔会弃权。固定阻值的器件需用 `resistor_sites` 映射到热源区域，器件损耗会额外注入该区域。接口与外接电阻自身暂按恒定阻值处理，勿在 `power_w` 中重复计入。
4. 检查投影后的总焦耳热是否与端口输入功率一致，再叠加固定热源，复用热网络分解求温度。默认松弛因子为 0.75，按**松弛前**的最大温差检查收敛，默认容差 10⁻⁶ K、上限 40 次。迭代中超出 `max_model_c`（默认 120 °C）、材料电阻率失效或不收敛时弃权。

示例报告保留任务、后端、源码、几何和板文件摘要，以及环境温度下和收敛后的端口电压、支路电流、分层损耗、接触损耗与固定点残差。恒流平衡模型不覆盖开关波形、温控策略或驱动电源的限流行为。

## 质量检查与复算

- 采用 `nx × ny` 及 `2nx × 2ny` 两档面内热网格。每个矩形热源在细网格的两个方向均需至少跨两个单元宽度。比较峰温、区域平均温度和每四个细单元平均得到的粗网格温度场。三者最大变化均应不超过 `mesh_abs_k + mesh_rtol × 峰值温升`，默认 0.25 K + 3.5% × 峰值温升。Rθ 每项变化按细网格对应自热阻几何平均值归一，最大值应在 `mesh_rtol` 以内。
- 各单位功率列与电热工作点均检查局部残差、总散热与输入功率，归一失配上限为 10⁻⁷。检查热阻互易性和半正定性。电热额外复用电气网格末两级的负载变化、通量跳变、接触和局部分辨率检查。热网格上限为 131072 个节点，最多 32 热层、32 个源区、4096 根孔，最多投影 500000 个三角形与 3000000 个候选相交对。
- 决策余量为用户余量、峰温及限制场变化两者较大值、10⁻⁸ K 浮点余量之和，电热另加迭代容差。温度限值落在该余量内时弃权。此筛查不构成连续问题的严格误差界。粗细网格采用相同的热层划分，不检查厚度方向的模型偏差。
- 层中心温度与器件结温、铜面表温和孔内最高温度是不同的量。当前计算没有封装热阻、接触热阻层的自动识别、气流 CFD、非线性辐射、热容或热瞬态。应根据测量或可信资料给定材料、装配及换热数据，保留来源。

### 如何处理弃权

先读取 `reason`。完成两档计算后，`quality.reasons` 会保留同时触发的多项原因。遇到输入无效的返回码 2 时，应先修正位置、层叠、源区、过孔或端口定义。

| 原因 | 检查方向 |
|---|---|
| `no_heat_sink` | 两面均绝热。需要给出实际散热路径及其换热系数 |
| `source_underresolved`、`temperature_mesh_change`、`rth_mesh_change` | 加密面内热网格。局部铜形远窄于网格或热源紧邻过孔时，检查材料等效与网格对齐的敏感性 |
| `dc_refinement_missing`、`dc_resolution` | 检查电气网格级数、`quality.dc.case.violations`、通量、接触和几何诊断。四层及六层例中，将电气网格级数从 3 减至 2 会因各层损耗仍有变化而弃权 |
| `iteration_limit`、`temperature_range`、`material_range` | 核实温阻系数的适用温区、恒流假设与冷却条件。无法收敛也可能与热正反馈有关，单凭迭代失败无法证明热失控 |
| `threshold_overlap` | 限值与峰温的差距未超过决策余量。优先降低可量化的网格变化或补测边界参数 |
| `unsupported_via` | 输入使用电气壳体过孔。需要能够解析孔壁温度分布的更高阶耦合模型，切勿把壳体静默替换为轴向模型 |
| `grid_budget`、`projection_budget`、`via_budget` | 当前模型超出资源范围。可用物理边界明确的子区域建模，并重新核查截断边界 |
| `dc_algebraic_checks`、`numerical_failure` | 电流、热流、功率或数值稳定性检查失败。检查单位、材料量级、薄层尺度和极端换热系数 |

### 独立数值对照

独立的[热分析复算脚本](../benchmarks/thermal_reference.py)使用绝热边界矩形板的连续余弦展开，解析积分矩形源区和测温区。每轴 512 与 1024 个模式所得热阻矩阵最大差约 4.27×10⁻⁶ K/W。

| 热网格 | 与每轴 1024 模式相比，矩阵最大绝对差 K/W |
|---|---:|
| 16 × 8 | 8.17123 |
| 32 × 16 | 2.11415 |
| 64 × 32 | 0.53400 |
| 128 × 64 | 0.13390 |
| 256 × 128 | 0.03350 |

[均匀板](../examples/thermal/plate.thermal)单面散热的串联热阻是 10.2 K/W，注入 2 W 后中面为 45.4 °C。脚本另对均匀自热铜带求闭式解，6 A 时得到 35.44958832 °C 和 0.06269745959 W。原生和参考求解器与闭式温度的差值均低于 2×10⁻⁹ K。

以下为固定输入的回归结果。两层工况通过 2 A，四层与六层工况另向每个内层抽头注入 0.2 A。板尺寸、层叠和端口工况不同，数值不用于层数优劣排名。

| KiCad 输入 | 峰温 °C | 两档峰温差 K | 焦耳热 mW | 细网格迭代 |
|---|---:|---:|---:|---:|
| [两层](../examples/thermal/kicad-via.thermal) | 33.24693 | 0.06432 | 39.2081 | 14 |
| [四层](../examples/thermal/supply-4.thermal) | 29.65137 | 0.04567 | 27.1528 | 13 |
| [六层](../examples/thermal/supply-6.thermal) | 30.35016 | 0.06667 | 30.7280 | 13 |

```powershell
python -m benchmarks.thermal_reference
python -m benchmarks.thermal_reference --core build/core/pcbphys_core.dll --multilayer -o run/thermal-check.json
python -m pytest tests/test_thermal.py
```

C ABI 1 的[头文件](../native/thermal/pcbphys_thermal.h)以及[独立 C 测试](../native/thermal/test_thermal.c)说明热网络输入、批量右端项、句柄生命周期和三角形裁剪。热网络分解只在同一组热导与边界下复用，改变几何或材料后需重新建立。
