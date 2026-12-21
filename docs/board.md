# 同一份 PCB 上的 SI 与 PI 评测

`pcbphys.board/1` 从一份保存的 PCB 读取几何，先整理关键网络候选，再运行任务指定的 S 参数、眼图、直流压降、[板上部分电感与互感](magnetic.md)或平面对阻抗分析。各分析共用板文件指纹，分别给出适用范围、数值检查和预算结论。工具只读设计，坐标标记和 Touchstone 独立导出。

## 运行示例

在已安装 PCBPhys 的仓库根目录运行以下命令。

```console
python -m pcbphys.board examples/board/mixed.json -o run/mixed.json --html run/mixed.html --touchstone run/mixed.s2p
python -m pcbphys.board examples/board/via.json -o run/via.json
python -m pcbphys.board examples/board/magnetic.json -o run/magnetic.json --html run/magnetic.html
python -m pcbphys.jlceda inspect examples/board/assembly/Placed.epcb2 -o run/pads.json
python -m pcbphys.board examples/board/assembly/placed.json -o run/placed.json --html run/placed.html
python -m pcbphys.board examples/board/kicad.json -o run/kicad.json --html run/kicad.html --touchstone run/kicad.s4p
python -m pcbphys.board --schema request -o run/board-request.schema.json
python -m pcbphys.board --schema result -o run/board-result.schema.json
```

可追加 `--core build/core/pcbphys_core.dll` 选用本机已构建的统一 C++17 数值库，其他平台使用对应的动态库路径。Python 负责输入、几何适配、候选排序和报告。一个任务有多个 `si` 分析时，用 `--analysis <分析 ID>` 明确导出的通道。输出文件放在设计目录之外。

| 任务 | 板源 | 适合验证的内容 |
| --- | --- | --- |
| [mixed.json](../examples/board/mixed.json) | 自制嘉立创专业版四层板 [Mixed.epcb2](../examples/board/Mixed.epcb2) | 顶层 SPI 时钟阻抗阶跃、PRBS7 眼图、底层 3.3 V 供电线压降、内层 1.8 V 平面对的独立端口模型 |
| [via.json](../examples/board/via.json) | 自制两层板 [Via.epcb2](../examples/board/Via.epcb2) | 两个表贴端点经一只普通通孔相连，给定成品孔径含义和镀厚 |
| [magnetic.json](../examples/board/magnetic.json) | KiCad 四层双线 | 显式给出焊盘间的电流方向，计算部分电感矩阵和同向、反向组合。外部闭合路径未计入 |
| [placed.json](../examples/board/assembly/placed.json) | 含两个内嵌封装的四层 [Placed.epcb2](../examples/board/assembly/Placed.epcb2) | 顶层旋转 90° 的表贴焊盘，经镀通孔到背面的导通电阻，以及带拐弯时钟线上的一段局部阻抗 |
| [tree.json](../examples/board/assembly/tree.json) | 嘉立创四层 [Tree.epcb2](../examples/board/assembly/Tree.epcb2) | T 形支路、负载焊盘、折角和一次换层。逐段阻抗与带明确假设的两端口电路 |
| [via-route.json](../examples/board/assembly/via-route.json) | KiCad 六层 [barrel-6-far.kicad_pcb](../examples/multilayer/boards/barrel-6-far.kicad_pcb) | 表层引出、回流孔、指定内层间的孔筒外电感与条件电路 |
| [kicad.json](../examples/board/kicad.json) | 已有 KiCad 四层 [surface-4.kicad_pcb](../examples/multilayer/boards/surface-4.kicad_pcb) | 两条耦合线的四端口扫频，以及在 AGG 两端焊盘均匀注入和抽取 0.1 A 的独立导通实验 |

带预算的任务 `mixed`、`via`、`kicad` 都会触发超限，报告显示 `status=ok`、`verdict=fail`。新增的 `placed` 没有指定预算，预期 `status=ok`、`verdict=not_evaluated`。供电路径约 18.78 mΩ，时钟局部长度 17.32 mm，阻抗约 78.33 Ω。

## 直接读带器件的工程

KiCad 用户可先看[工程读板与网格示例](engineering.md)。空的 `analyses` 可列出重号焊盘的物理 ID 和坐标，程序不会替你选定测试点。

PCBPhys 从已保存的板文件读取图元，不需要拆线、重画试片或导出各层坐标。先用 `python -m pcbphys.jlceda inspect example.eprj3 --pcb Main -o run/inventory.json` 查出焊盘和走线，再在单独的任务文件里声明物理问题。

- `placement.pads` 列出板级 ID 或位号和脚号、网络、中心坐标、层号和通孔标记。`placement.ambiguous_pad_ids` 给出同号物理焊盘的完整 ID。无法展开时检查 `placement.detail`。
- `trace_segments` 按保存的 `LINE` 给出 ID、网络、起终点、宽度和层号。坐标和宽度以 mm 表示。
- `project` 相对任务文件所在目录解析。载流端点、孔径含义、镀厚、工作电流和精度预算必须有依据。工具不会从网络名猜测芯片工况。
- `pcbphys.board` 是带器件板的入口。独立的 `pcbphys.jlceda solve` 用于受限的眼图和平面对试片。使用之前编译的 C++ 库时，先按[构建说明](native-core.md)重新编译，再传入 `--core`。新版直流稀疏排序和分解使用 64 位索引。

## 生成 1 GHz 以下的审板草稿

`--draft` 读取保存的板文件，输出可编辑的 `pcbphys.board/1` 任务。草稿使用板文件的绝对路径，输出目录应在设计目录之外。嘉立创专业版需要显式指定层厚单位，多板工程另加 `--pcb 板标题`。

```console
python -m pcbphys.board --draft examples/board/Mixed.epcb2 --thickness-unit 0.1mm -o run/draft.json
python -m pcbphys.board run/draft.json -o run/review.json --html run/review.html
```

```python
from pcbphys import board

task = board.draft_task("design/main.kicad_pcb")
report = board.solve(task)
```

草稿优先采用已声明极性的差分对，其次按成对网名选取。单端时钟和数字线启用多邻线分段串扰检查。参考网优先取相邻层有填充铜的回流网，同分时优先取 `GND`。净空按走线层两侧相邻介质最大厚度的 5 倍向上取整到 0.01 mm，至少 0.1 mm。缺少层叠时暂列 1 mm 并提示补齐，求解仍需有效的层叠及参考铜。

**全部自动默认值仅供工程筛查，不能替代器件手册或最终签核。** 预设为 0–900 MHz 无损扫频 51 点、每线 50 Ω、差分对内偏差上限 1 mm 和 10 ps、单端邻线搜索边距 1 mm。报告中的 `pass` 只覆盖实际执行的预算检查。

- `review.checklist` 列出人工复核项。`supplies_needing_current` 列出待补电流的电源网。草稿只生成 `route`，不会自动施加电流或接入器件。
- `review.deferred_routes` 记录缺走线、回流网不明确或超出 32 项任务上限的候选及原因。`unresolved_components` 列出无法确认的器件。
- `review.pdn_pairs` 按电源网、相邻地网、层对和重叠区连通分量列出面积、包围框、孔数和候选电容位号。用位号关联 `review.decoupling`。这些几何候选仍需指定端口、扫频范围和目标阻抗。
- `discovery.components` 记录位号、原值、封装、焊盘网名及坐标。识别英制 0402、0603、0805、1206。阻值大于零且不超过 0.1 Ω 时提示采样候选。1–220 Ω 电阻至少一端有时钟、数字或差分证据且两端均无供电或回流标记时提示串联端接候选。值、封装、端子或网络不明确的器件标为 `unresolved` 并给出原因。
- 跨供电与回流网的电容进入 `review.decoupling`。其中 `at_mm` 是两焊盘中心的中点，`shunt` 与报告的 `discovery.shunts` 使用相同的 `pdn` / `planes` 格式。`port` 暂用位号，使用前需核对端口位置、面积、偏压容量和安装寄生。`estimated_package_default` 仅估计器件端 ESR/ESL，见 `uncertainty`。嘉立创坐标已换算为 mm，Y 轴向上，KiCad 的 Y 轴向下。

## 用最少输入查找关键网

下面的 JSON 以 [examples/board](../examples/board) 为设计路径基准。省略 `analyses` 可只读查看网络和无源器件清单，不调用物理求解器。

```json
{
  "format": "pcbphys.board/1",
  "name": "四层板候选网络",
  "project": "Mixed.epcb2",
  "thickness_unit": "0.1mm",
  "source": "Synthetic stackup, copper 35 um and dielectric gaps 150 um"
}
```

- 嘉立创专业版可指定单个 `.epcb2`，或把 `project` 设为文件夹工程的 `.eprj3` 索引并用 `pcb` 选择板标题。必须明确 `LAYER_PHYS` 的 `thickness_unit` 为 `0.1mm` 或 `mil`。平面坐标统一由 mil 转成 mm，Y 轴向上。读取器按变更票号和客户端消解记录，剔除已删除对象。
- KiCad 用 `.kicad_pcb`，省略 `pcb` 和 `thickness_unit`。求解需要完整的板内叠层及已保存的填充铜。坐标为 mm，Y 轴向下。
- `source` 记录材料、叠层、工况的依据。每个分析只接受同一板源的网名、层、焊盘和物理条件，无法另传第二份 PCB 路径。

`critical_nets` 给出网名、候选用途、依据、层号、对象 ID 样本、各类对象数量、直线总长、线宽和相邻网。名称识别包括供电、返回、时钟、数字总线、开关节点和模拟采样。嘉立创声明里同组且一正一负的两个网络给出 `declared_pair`，只有成对后缀时给出 `paired_name`。候选用途可能有多个。仅凭网络名无法确定驱动端、接收阻抗、真实电流、上升时间或采样带宽。

排序分数 `priority_points` 用于安排人工复核。明确差分组加 4 分，匹配用途词或密近平行各加 3 分，名称配对或线宽变化各加 2 分，有过孔或填充记录各加 1 分。每种证据仅计一次，同分先看较长走线。它没有概率或物理风险量纲。平行候选要求同层异网、平行重叠长度至少为较宽线宽的 10 倍，边缘间距非负且不超过较窄线宽的 3 倍。每对网列出最长单段重叠，未累加多段，也未纳入弧长。最多检查 100000 对邻近线段，超限时置 `discovery.parallel_search_truncated=true`。查看 `unclassified` 和 `skipped_records` 了解未分类网络和跳过的对象。

## 添加分析

在 `analyses` 中按 ID 存放最多 32 个独立任务。示例内的 `channel`、`eye`、`rail` 和 `plane` 都是可自定义的 ID。

| kind | 实际输入和模型 | 主要限制 |
| --- | --- | --- |
| `si` | 指定一条线或两条等宽对称线、参考网、信号层、净空、每线参考阻抗、线损模型和扫频网格。可附加边沿与受扰线端接 | 准 TEM 截面级联。要求连续直线、已知参考铜、相邻介质有效且有足够净空。拒算跨槽、换层、分叉或过近的其他铜。局部台阶边缘场、转角、连接器和器件封装未建模 |
| [`route`](route.md) | 一条单端网、参考网、净空、端口阻抗、线损模型和频带。按实际层序恢复连接，逐段检查参考铺铜、有效区间和镀孔 | 保留局部结果及缺口坐标。等效电路另需明确端口、所有其他焊盘负载及过孔模型，只接受通过完整几何和数值检查的无环网络 |
| `eye` | 同一通道几何，指定比特率、入射边沿及可选眼高、眼宽和阻抗预算 | 匹配端口、周期 NRZ PRBS7。没有有源器件、随机抖动、时钟恢复、均衡或误码率认证 |
| `dc` | 按真实焊盘标识选择端点和探针，显式给出端口、每种工况的电流、材料与温度。可指定分立电阻、差分观测和接触模型 | 等温欧姆导电。端口正负端之间必须存在真实导电通路。单条供电线的压降不含未建模的返回线或电源内阻 |
| `pdn` | KiCad 或嘉立创相邻层的保存铺铜、有限面积投影端口、显式支路和可选板载去耦 | 只求解端口共同所在的一个投影重叠区。未推断焊盘到内层的直流连接 |

### 带孔平面对和自动去耦

把下面的分析放入 `analyses`，并按板文件修改层名、网名和端口。示例对应[四层测试板](../tests/test_board_perforated_pdn.py)。嘉立创使用整数层号。端口可选目标电源网上轴对齐的矩形表贴焊盘，或给出板坐标系中的矩形中心和尺寸，单位均为 mm。

```json
{
  "kind": "pdn",
  "power_net": "VDD_3V3", "power_layer": "In2.Cu",
  "return_net": "GND", "return_layer": "In1.Cu",
  "rho_ohm_m": 1.724e-8,
  "ports": [
    {"id": "load", "pad_id": "U1.1"},
    {"id": "reg", "at_mm": [22, 5], "size_mm": [1, 1]}
  ],
  "shunts": [
    {"id": "supply", "kind": "source", "port": "reg", "r_mohm": 12, "l_nh": 8, "source": "Illustrative source-off RL"}
  ],
  "auto_decoupling": true,
  "probes": [{"id": "Z", "drive": "load", "observe": "load", "target_mohm": 100}],
  "sweep": {"start_hz": 1e6, "stop_hz": 10e6, "points_per_decade": 32},
  "settings": {"max_edge_mm": 0.6, "mesh_rtol": 0.02}
}
```

每层先合并指定网络的 KiCad `filled_polygon` 或嘉立创实心 `FILL`，再取两层投影交集。保留任一面开窗、KiCad 非镀机械孔、内部 `Edge.Cuts` 和嘉立创板级闭合直边 `BOARD_CUTOUT`。异网过孔需有保存的反焊盘净空。各端口矩形必须完整落在同一分量，碰孔、跨岛或薄腔检查不通过时返回 `abstain`。分量从 1 编号，见 `mapping.component`。投影模型忽略交集以外的回流扩展、单面开窗边缘场及过孔筒。

多边形路径使用[带孔 FEM](planes.md#带孔平面对)，默认网格变化容差为 2%。层叠需给出相邻铜厚、间距和一致的介电常数。可显式设置 `tan_delta`，省略时读取层叠值。若该间隙完全缺少损耗角正切，按无介质损耗计算并在 `mapping.assumptions` 中标明。原嘉立创共轮廓无孔矩形任务继续使用矩形求解器，`settings.modes` 仅适用于矩形路径。

`auto_decoupling` 默认关闭。开启后只选指定两网间已解析的电容，要求两焊盘中心连线和中点投影方形均在所选分量内。方形面积取较小焊盘面积。若已指定电容的电源焊盘端口或位于中点的坐标端口，则共用该端口。同位号手工支路优先。总端口上限为 16，超限拒算。标称容量与封装默认 ESR/ESL 仅供筛查，未计直流偏压和安装寄生。

报告顶层 `provenance.auto_decoupling` 按分析名汇总使用封装估算值及未解析的位号。查看该分析的 `mapping.provenance.attached` 和 `excluded` 核对接入参数与排除原因。多边形外环、内孔和实际支路在 `result.task.pdn` 中，频点和阻抗幅值分别见 `result.frequency_hz` 和 `result.probes[i].curve.abs_mohm`。

### 信号通道

嘉立创使用整数层号，KiCad 使用 `F.Cu` 等名称。默认检查所选完整信号。嘉立创整网遇到换层、弯折、分支、未建模焊盘或邻近铜仍会拒算。表层检查最近的参考层，内层检查上下两侧。必须有完整的参考铜，净空至少为较厚相邻介质的 5 倍。报告保留图元 ID、坐标和排除原因。KiCad 沿用已有多层窗口检查，可用 `port_inset_mm` 隔离端部结构。

### 一次查看整网的可算区段

`--route-review` 为每个完整的单端 `si` 分析追加一个同名带 `.route` 后缀的任务，保留原来的严格计算和预算。也可以直接提交 `kind="route"`。报告分别列出参考铺铜投影比例、局部求解比例和通过换层检查的镀孔数。它们不能用于推断整网眼图或判定实板合格。

```console
python -m pcbphys.board examples/board/assembly/tree.json -o run/tree.json --html run/tree.html
```

详见[输入、可复现样例和条件电路的限制](route.md)。`--window W1` 与 `--circuit` 用于选择不同的导出对象。

### 只评估一段走线

嘉立创 `si` 和 `eye` 可选以下两种方法。下列代码读取带拐角的时钟线，计算一段直线的被动响应。

```python
from pcbphys.board import load_task, solve

job = load_task("examples/board/assembly/placed.json").model_dump()
clock = job["analyses"]["section"]
clock.update(auto_window=True, min_window_mm=2.0, line_ids=None, port_inset_mm=0.0)
report = solve(job, base_dir="examples/board/assembly")
section = report["analyses"]["section"]
print(section["status"], section["mapping"].get("line_ids"), section["detail"])
```

- `auto_window=true` 仅用于单网。在给定层上逐段扣除板边、参考面空洞、过孔、焊盘及其他铜影响的区域，选取剩余的最长连续直线，再按原净空复查。同网的其他图元也参与检查。圆弧边界保守外扩，选段长度可能略短。`min_window_mm` 默认等于 `clearance_mm`，只用于筛选区段。没有足够长的区段时返回 `no_clear_window`。
- 显式指定 `line_ids` 时按 `nets` 顺序每网给一条真实 `LINE`，可用 `port_inset_mm` 从两头对称内缩。双线仍须等宽、平行并共起止面。示例指定 `["face070000000012"]`，两端各退 1.5 mm。
- 两种方式都标明 `mapping.scope=local_straight_window`，`result.geometry.slices` 给出实际端点。自动选段还记录相对原图元两端的裁剪长度。可用 `reverse=true` 反转嘉立创的激励方向。局部的阻抗、眼图、S 参数和导出文件只覆盖该区段，不能据此判定整条通道的性能。整网请求失败不会自动降级为局部通过。

单线端口顺序为 near1、far1。双线端口顺序为 near1、near2、far1、far2，第一条为受激线，第二条为受扰线。双线直通量是 S31，NEXT 是 S21，FEXT 是 S41。导出的 `.s4p` 使用单端功率波，混合模态量另存于 `result.sweep.mixed_mode`。差分预算使用两倍奇模阻抗和两倍每线参考阻抗。幅度阈值 `max_s11_abs`、`max_next_abs`、`max_fext_abs`、`max_sdd11_abs` 均为线性无量纲比值，插损阈值使用 dB。

可以复用示例板的另一对线，无需编辑 PCB。

```python
from pcbphys.board import load_task, solve, write_touchstone

job = load_task("examples/board/mixed.json").model_dump()
pair = job["analyses"]["channel"]
pair.update(nets=["USB_D+", "USB_D-"], limits={"max_fext_abs": 0.07})
job["analyses"] = {"usb": pair}
report = solve(job, base_dir="examples/board")
if report["analyses"]["usb"]["status"] == "ok":
    write_touchstone(report, "run/usb.s4p", analysis="usb")
```

### 直流铜和端点

嘉立创 DC 合并所选网络各层的全部显式铜，保留断开的铜岛。异网和未分配焊盘在选网前检查短接。普通过孔和镀通孔按叠层连接全部保留的孔盘，依据铜厚与介质厚度计算各段孔筒长度。支持圆端直线、矩形或圆形焊盘、零描边实心 `FILL`，以及单个外环和方向相反、互不接触的闭合直边内孔。

- 支持板级焊盘和内嵌 `FOOTPRINT` 的顶面器件，允许 0°、90°、180°、270° 旋转。通过器件 ID、脚号和封装内焊盘 ID 匹配 `PAD_NET`。用 `pad_id="J1.1"` 选物理端点。同号焊盘要指定 `J1.2#e2` 这样的唯一标识，裸脚号会返回 `ambiguous_pad`。未分配的焊盘不能作为驱动端。
- 参与求解的镀孔需要设置 `hole_diameter="finished_inside"` 确认成品内径，并填写 `plating_um`。镀通孔焊盘默认选顶面，也可显式选择 `layer=1` 或 `2`。表贴焊盘使用实际所在面。接触默认覆盖整个焊盘的铜，可用 `radius_mm` 指定居中的圆形接触区。焊盘探针在实际铜面上取面积平均。钻孔面积不计入接触区和探针。
- 直线圆端按 64 边形、圆形焊盘按 96 边形近似。异网筛查使用实际中心线和半径。布尔合并后只合并距离不超过 0.5 nm 的相邻重复点，并检查面积、孔、岛和短接。报告在 `mapping` 中列出铜图元、镀孔、分割孔和坐标清理计数。
- 底面或镜像器件、换脚、未解析的封装铜、槽孔、板框切口、圆弧走线、只有边界的 `POUR`、孔嵌套或重叠、盲埋孔及隐藏内层焊盘仍拒算。源格式参见 [EasyEDA Pro 文件格式](https://github.com/easyeda/easyeda-format-skill)。
- KiCad 单一焊盘用 `P0A.1`。重号或空号要从 `discovery.geometry.physical_pads` 选择完整 ID。读取器始终要求 `plating_um`。铜和过孔适用范围见[工程入口说明](engineering.md)。
- `ideal` 把整个接触区约束为等电位，`uniform` 在区域内均匀注入或抽取电流，`interface` 需给出 `contact_ohm_mm2`。供电压降预算 `max_drop_mv` 按端口 ID 指定，`max_observation_mv` 按观测 ID 指定。逐工况比较电压绝对值，同时保留极性和以 V 表示的原始输出。网格加密变化在各电流贡献上取绝对值再相加，避免抵消掩盖不稳定。

### 孔多、铺铜面积大的板如何设置网格

DC 的 `settings.adaptive_passes` 控制正式检查前的局部加密。给出 1 到 16 的整数可直接启用，0 只使用常规网格。省略时，KiCad 工程及嘉立创带器件或镀孔的板先做常规求解。若仅有电流通量跳变或粗细网格变化超限，会尝试 6 轮局部加密，小任务还可能调整初始边长。首次未收敛的记录保留在 `mapping.initial_mesh`。自适应支持无过孔或轴向孔筒 `axial`，薄壁 `shell` 仍用常规网格。

局部加密按相邻三角形的电流变化寻找重点区域，另给小电流支路不稳定的孔口增加权重。先给最终的整层加密预留节点，试算结果只用于布网。验收仍比较独立的嵌套网格，并检查所有端口、支路、工况、守恒和通量跳变。单层级不会通过。超过节点上限时应复核起始网格和可用内存，切勿把拒算当作零压降。以下配置可作为大面积回流网的起点，耗时和内存随铜量及端口数增长。

```json
{
  "settings": {
    "max_edge_mm": 1.1,
    "levels": 2,
    "max_nodes": 1600000,
    "adaptive_passes": 10
  }
}
```

需要在指定上限内尝试多种网格时，可运行 `python -m pcbphys.board examples/board/assembly/placed.json --auto-mesh 1600000 -o run/placed.json`。直流和磁场最多尝试四次，保留任务中已指定的更小节点上限及所有验收条件。查看 `mapping.mesh_attempts` 复核过程。设置 `"auto_mesh": false` 可关闭该项任务的重试。

### 区分资源不足与数值未收敛

- `mesh_budget_exceeded` 表示用完了节点预算。默认上限为 250000，入口不会自行提高。若起始网格已生成，程序在电压求解前计算最终均匀加密需要的铜层节点数。超限时查看 `mapping.mesh_budget.required_sheet_nodes` 和 `sheet_nodes_by_layer`。这两个字段不含后续局部加密和孔壁内部的节点，也不保证加密后能收敛。起始网格本身就超限时只返回当前设置。
- `mesh_change_exceeds_tolerance` 或 `large_interior_flux_jumps` 说明计算已运行，但不同网格的结果还不够稳定。若某条过孔支路的分流变化超限，`markers` 中的 `mesh_resolution` 给出该级超限裕量最大的支路、过孔坐标、层对、端口、变化量和阈值。通量变化超限时给出贡献最大的网格边。它们供检查网格使用，不能当成实板缺陷。
- 先检查起始尺寸和节点上限，再对比不同划分下的结果。放大资源预算不会改变验收门槛。同一任务中的其他网络仍独立评测，调用方必须逐项检查 `status`。

## 读报告

`board.board_sha256` 标识源文件，`analyses.<ID>.board_sha256` 必须相同。求解完成前复查源文件，发现变动则整次作废。存在项目索引时也复查索引。每项保留独立求解器的完整 `result`、来源映射 `mapping`、`checks`、`markers` 和拒算依据。局部模型拒算时保留其他任务的有效结果。

| 字段 | 含义 |
| --- | --- |
| `status` | `ok` 表示请求完成，`partial` 表示部分分析拒算，`abstain` 表示全部拒算。纯候选筛选完成也返回 `ok` |
| `verdict` | 已确认超限优先为 `fail`，其次为 `inconclusive`，再为 `pass`。没有预算或未请求物理分析时为 `not_evaluated`。仅覆盖显式预算 |
| `markers` | 超限或拒算的局部坐标及对象 ID。阻抗阶跃指向线段，散射、眼图、压降和 PDN 指向观测端。端口只表示观测位置，`root_cause` 保持为空 |
| 退出码 | 0 为请求完成，3 为部分或全部拒算，2 为命令、数据或文件错误。超出设计预算本身不引发非零退出码 |

只有数值检查通过的 SI 子报告可导出 Touchstone，整体部分拒算时也按子报告判断。预算超限仍可导出供复核。如果指定通道拒算，则保留已有文件并报告未写入，调用方需检查状态。数值变化用于筛查，不能替代实物测量。各模型未做 SI/PI 联立求解，不根据候选角色自动假设器件参数，也不移动或重布任何对象。

## 验证与速度

```console
python -m pytest -q tests/test_board07.py tests/test_board07_boundaries.py tests/test_board_assembly.py tests/test_adaptive.py
python -m benchmarks.board07 --repeats 5
python -m benchmarks.board07 --repeats 5 --core build/core/pcbphys_core.dll --mline
```

`--mline` 使用可选依赖 `scikit-rf`。示例的解析对照固定使用预先给定的试片尺寸和材料，独立于 CAD 解析输出。

| 对照 | 结果 |
| --- | --- |
| 2 A 流过长 1500 mil、宽 40 mil、厚 35 μm 的均匀铜条 | 由 ρL/(wt) 得到 36.942857 mV，两个后端在此例均吻合 |
| 成品内径 12 mil、镀层 25 μm、中心距 1.035 mm 的单个通孔 | 圆环截面解析值 0.688870 mΩ，核对的是单孔轴向电阻 |
| 10 mil 及 4 mil 线宽的微带，介质厚 150 μm、相对介电常数 4.1 | 求解结果 52.1363 Ω 和 78.3332 Ω。scikit-rf 2.3.0 Hammerstad–Jensen 对照为 52.0867 Ω 和 78.3821 Ω |
| 0 至 6 GHz 的 301 点无损线段级联 | 与独立 Hammerstad–Jensen 参数的 ABCD 级联相比，复数 S11 和 S21 的最大绝对差为 0.00410 和 0.00988 |

下表保留 v0.7.0 在 Windows 11、i5-12490F、Python 3.13.9、单线程 BLAS 上的一次本地记录。每项先预热一次，表中为接下来 5 次 `solve()` 的中位数。计入读板、分析、生成报告及计算指纹，未计入进程启动、任务 JSON 读取及写文件。

| 小试片任务 | Python 参考后端 | C++17 统一库 |
| --- | ---: | ---: |
| Mixed 仅候选筛选 | 1.89 ms | 2.20 ms |
| Mixed 同板四项 | 111.37 ms | 84.70 ms |
| Via 直流通孔 | 108.79 ms | 49.83 ms |
| KiCad 耦合线与直流 | 333.35 ms | 109.86 ms |

[当前源码的复测记录](../artifacts/physics/reference.json)在 `board` 下保存最近重跑的计时，在 `routes` 下保存跨层试片的独立电路对照。每次复测耗时会随环境变化。候选筛选只用 Python 几何规则，加载统一库不会加速这一步。

两份自制 `.epcb2` 在本机嘉立创 `format validate` 中均得到 0 个错误、0 个警告和 1 条 `REF_UNVERIFIABLE` 信息。格式检查无法替代 EDA 设计规则检查。模型间对照仅针对这些数值样例，不代表任意工程的精度或时限。所有结果保留 `hardware_validation=not_established`。
