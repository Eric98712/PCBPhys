# 向 PCBPhys 提交任务与读取评测结果

[求解输入 JSON Schema](dc.schema.json) · [求解输出 JSON Schema](dc.result.schema.json) · [电流范围输入 JSON Schema](dc.range.schema.json) · [最小完整示例](../examples/strip.json)

本页说明无源、等温、欧姆直流任务，另见[多层任务](multilayer.md)、[信号完整性](si.md)和[局部回流](loop.md)。JSON 用 UTF-8，字段名携带单位，未声明的任务字段、重复键、NaN、无穷大与用字符串表示的数值都会报错。Schema 可用于编辑器提示。对象引用、端口顺序、层叠、几何布尔与物理连通性还由运行时检查。

## 先跑通一个任务

在已安装项目的环境中，从项目根目录运行以下命令。输出目录放在 `run`，可保留随包的原始对照报告。

~~~powershell
pcbphys solve examples/strip.json -o run/strip.json --fields run/strip.npz --case load
pcbphys solve examples/shared_return.json -o run/return.json
pcbphys batch run/return.json examples/batch.json -o run/batch.json
pcbphys ranges run/return.json examples/ranges/shared_return.range -o run/range.json
pcbphys solve examples/underresolved.json -o run/diagnostic.json
$LASTEXITCODE  # 3，故意保留的网格不足示例
~~~

| 退出码 | 状态 | 调用方的处理 |
|---:|---|---|
| 0 | `ok` | 数值筛查通过。检查所需量、适用范围、符号标志和工程门槛。 |
| 3 | `abstain` | 保存诊断和原因，避免给候选分配虚假低分。批量输出可按行读取 `accepted`。 |
| 2 | `invalid` | 求解输入或文件错误，读取标准错误流。旧路径上已有的报告可能仍在，不能复用。命令参数拼写错误由命令行帮助单独处理。 |

省略 `-o` 时正常报告和弃权报告都写到标准输出。参数解析成功后若任务无效，标准错误返回 `pcbphys.dc.error/1`，含 `error` 和 `detail`。`solve` 的 JSON 采用同目录临时文件替换。每次运行应选择独立的输出路径。命令行会拦截输入、板文件和输出使用相同路径的常见错误。

## 输入对象 pcbphys.dc/1

| 字段 | 约定 |
|---|---|
| `format`、`name` | 固定格式字符串和非空名称。标识符区分大小写。 |
| `layers` | 从小到大排列的铜层，每层含 `id`、铜中面 `z_mm`、`thickness_um`。相邻铜层中间要有正厚度的介质。 |
| `temperature_c`、`material` | 外部指定统一温度，默认 20 °C。材料含 `rho20_ohm_m`、`alpha_per_k`、`source`。层或孔可整体覆盖默认材料对象。 |
| `copper` | 每块铜给出 `layer`、`net`、`outline_mm` 和可选 `holes_mm`。顶点为 `[x,y]`，每环至少三个点。同层同网合并后再扣孔。 |
| `vias` | `id`、`net`、`at_mm`、成品内径 `drill_mm`、单边镀铜 `plating_um`、起止层 `layers`。`model` 为 `axial` 或 `shell`。跨过有同网落铜的内层会分段，相同孔名要结合层对识别。 |
| `kicad` | 用 `path`、`plating_um`、可选 `via_model` 代替显式 `copper` 和 `vias`。板路径相对任务文件。支持[多层 KiCad 子集](kicad.md)，`layers` 也可选 `"from_board"`。 |
| `contacts` | 电流或器件端子。显式位置用层、网和 `edge_mm` 开放边界折线或 `outline_mm` 面积。导入板可用 `pad` 选取整个贴片焊盘。独立接触不能重叠或相触。 |
| `probes` | 高阻取样点 `at_mm`，或对 `outline_mm`、`pad` 做无扰动面积平均。探针只读，不得作为驱动。 |
| `resistors` | 连接两个物理端子的集中电阻。含 `id`、`positive`、`negative`、给定工况阻值 `resistance_ohm` 和可选来源。 |
| `ports` | 每个驱动的 `positive` 端注入、`negative` 端抽出，数值可负。1 至 128 个端口。 |
| `observations` | 两个端子或探针的有符号电位差，取正端减负端。可加 `kelvin.resistor` 和 `kelvin.reference_ohm`。最多 2048 个。 |
| `cases` | `id` 和 `currents_a` 字典，未列出的端口电流记 0。若省略全部工况，逐个端口生成单独的 +1 A 工况。上限 10000 个。 |
| `settings` | 初档面内最大边长默认 0.8 mm，`levels` 默认 2，可选 1–5。默认 `max_nodes=250000`，`via_sides=48`。默认 `relative_tolerance=0.01`，`absolute_tolerance_ohm=1e-7`。 |

端子 `mode` 默认 `ideal`，把覆盖的边或面结成等势。`uniform` 指定沿边长或面积均匀注入电流，电压按相同权重平均，不能直接连接电阻。`interface` 仅适用于面积，须提供 `contact_ohm_mm2`，单位 Ω·mm²。参见[物理模型](physics.md)与[有限接触](contacts.md)。

## 求解报告 pcbphys.dc.result/1

- 驱动顺序永远查 `ports`，观测顺序查 `observations`。`z_ohm` 以驱动为行列，`h_ohm` 以观测为行、驱动为列。没有观测时 JSON 记为 `[]`。逐行电流输入 $I$ 的输出是 $IZ^\mathsf{T}$ 和 $IH^\mathsf{T}$。
- `links` 列出有向电阻支路或孔壁段的 `a_per_a`。每个 `cases[]` 包含电流字典、`port_v`、`observation_v`、`input_power_w`、`dissipated_w`、`power_residual_w`、分层及接触损耗、支路电流与损耗。薄壳支路的平均压差乘净电流只给出均匀轴向损耗，完整损耗读 `loss_w`。
- `kelvin_error_ohm_per_drive` 是有符号误差对各驱动的线性系数。`cases[].kelvin` 中 `error_v` 从取样电压减去实际支路电流乘参考电阻。分母接近零时，`relative_error` 和 `error_ohm` 返回 `null`。
- `mesh_delta` 为最细档减上一档，含 $Z$、$H$ 和 Kelvin 误差行。单档为 `null`，强制弃权。`observation_sign_resolved` 和 `error_sign_resolved` 为极性筛查结果。整体弃权或读数绝对值未超过两档变化量绝对值与 $a\|I\|_1$ 之和时返回 `false`。不得把它当成硬件极性证明。
- `quality.reasons` 列出拦截原因。`levels` 给出每档网格规模、代数残差、功率守恒及变化最显著的索引。`flux_indicator` 报告平面内部跳量最大的边坐标。`resolution_screen` 检查孔轮廓、局部边界和探针。`surface_gap_screen` 针对近距离表面接触。`variational_bounds.available` 表明是否有[总功率及 Z 区间](bounds.md)。
- `scope=isothermal_ohmic_dc`，`hardware_validation=not_established`。`warnings` 必须随评测结果保留。任何 `ok` 都不代表实际板达到产品指标。

## 不重复划网格地换工况

[批量输入](../examples/batch.json)必须恰有 `ports` 和 `currents_a`。端口名列表与原报告顺序完全一致，每一行都是完整电流向量。批量输出给出电压、功率、可用的功率区间、观测变化及极性标志。逐行检验返回量，混合结果整体返回 3。若任务需要检查每一支路、分层功耗或 Kelvin 相对误差，应把对应工况写进 `cases` 重新求解。

当只知道各路电流的独立上下限，可用[范围任务](ranges.md)求整个连续范围内的线性观测极值、达到极值的工况，以及网格差可能在内部抵消处超限的工况。范围输入每一端口都要给出上下限。`budget` 反映用户指定预算，和 `status` 分开读取。

~~~python
from pcbphys.evaluate import solve_file

analysis = solve_file("examples/shared_return.json")
if analysis.report["status"] != "ok":
    raise RuntimeError(analysis.report["quality"]["reasons"])
net = analysis.network
assert net.ports == ("power", "analog")
batch = net.batch([[2, 0], [2, -1.826]])
for i, accepted in enumerate(batch.accepted):
    print(bool(accepted), batch.observation_v[i] * 1e6, batch.observation_sign_resolved[i])
~~~

也可用 `Network.from_report(report)` 载入已通过且摘要匹配的报告。只改电流可走这条路径。更改铜形、孔、温度、器件、接触、取样定义或网格配置都应重新求解。

## 可选区间复核接口

| 调用 | 输出类型 | 决策依据 |
|---|---|---|
| `enclose TASK` | `pcbphys.dc.enclosure/1` | `lower_ohm`、`upper_ohm` 为完整二次型界。`columns` 给出驱动、观测、Kelvin 误差列顺序。`cases` 按工况名索引，含功率、观测、Kelvin 区间与逐项极性和宽度标志。|
| `batch ENCLOSURE CURRENTS` | `pcbphys.dc.enclosed-batch/1` | `voltage_interval_v` 依次按工况、增广列、区间端点排列。`voltage_sign` 为 0 表示未定。该输出检查宽度标志，不使用普通批量的 `accepted`。|
| `limits ENCLOSURE SPEC` | `pcbphys.dc.enclosed-ranges/1` | `targets[].worst_abs_interval_v` 给出最坏绝对读数范围。预算状态为 `within`、`exceeded`、`undecided` 或 `null`，预算未能判断时退出 3。`width_check` 另报连续范围内的区间全宽。|
| `compare-limits LEFT RIGHT SPEC --margin-v M` | `pcbphys.dc.voltage-comparison/1` | 按相同协议和代码分别比较每项目标，差值为左减右。协议不一致返回 3。部分目标有结论时保留逐项判定。 |

以上命令均可附加 `-o FILE`。区间报告中 `enclosure_sha256` 对自身字段以外的整个对象计算。下游输出回显相应来源和范围摘要。`enclose` 取得的范围可能很宽，`status=ok` 并不表明每个读数都能分辨到设计精度。基础报告弃权、含点探针或数值复核失败时退出 3。数值失败可能只返回一个带 `status=abstain` 的 `pcbphys.dc.error/1` 对象。方法、假设与调用示例见[区间说明](enclosure.md)。

`enclose --extra-levels N` 使用 `p1_hybrid_rt0`，在常规网格后再均匀加密 0 到 3 档。互斥选项 `--adaptive-steps N` 使用 `p2_hybrid_bdm1`，在初始网格上进行 0 到 12 次局部加密，保留 `checks.refinement`。后者限单层连通均匀铜面、理想或均匀接触，不支持过孔、离散电阻和有限接触电阻。`limits` 的 `width_check.status` 可为 `within`、`counterexample` 或 `undetermined`，不改变预算退出码。参见[适用条件与连续全宽检查](adaptive.md)。

## 器件参数区间

`resistor-basis TASK SPEC` 输出 `pcbphys.dc.resistor-basis/1`，基准初始值取各待变电阻的上限，标明物理端口和额外的虚拟驱动。`resistor-limits BASIS SPEC` 输出 `pcbphys.dc.resistor-limits/1`，给出有符号范围、最坏绝对值区间和电阻与电流见证。只在指定集中元件的有限、正电阻范围内有效。未知的接触、温漂或寄生不会自动补齐。[范围 Schema](dc.resistance.schema.json) 可由 `schema --resistance` 导出。[实例与推导](resistors.md)。

## 复算标识与场文件

`provenance.input_sha256` 计算填充默认值后的规范任务。`kicad_sha256` 计算原板字节。`geometry_sha256` 包含层几何、扣孔前规范化并集及过孔几何。`protocol_sha256` 包含展开后的材料、端口、探针、接触、孔壁模型、器件、全部工况和设置，允许名称与平面铜形变化。`code_sha256` 计算求解包顶层所有 Python 文件的文件名与内容，统一换行。报告另列 Python、NumPy、SciPy、Shapely 和 GEOS 版本。

`result_sha256` 对去除该字段后的完整 JSON 计算。规范化采用 Python `json.dumps` 的 UTF-8、递归排序键、紧凑分隔符、禁止非有限数且保留 Unicode。摘要用于发现意外改写与版本混用，不是作者签名。`specification` 没有保存原始铜多边形，复现需同时保留任务、板文件和环境记录。

`--fields` 导出指定工况的 NumPy NPZ。用 `np.load(path, allow_pickle=False)` 读取。`xy_mm`、`potential_v`、`component` 按节点，`triangles`、`layer_index`、`net`、`j_a_per_mm2`、`loss_w` 按三角形。电势零点逐物理岛任取。薄壳按支路零基索引另存 `wall_0_sz_mm` 等展开场。仅加总平面 `loss_w` 不包括薄壳、集中支路和接触损耗。场文件可以来自弃权工况，读取前检查 `status`。
