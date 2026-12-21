# 四层、六层板的物理评测

[离线实验台](../artifacts/multilayer/index.html) · [15 块 KiCad 板](../examples/multilayer/boards/) · [批量输入](../examples/multilayer/evaluations.jsonl) · [逐行结果](../artifacts/multilayer/evaluations.jsonl) · [交叉验证](multilayer-validation.md) · [复杂工程的局部窗口](native-windows.md) · [安装](release.md)

## 一条线何时能得到可信的数值

在[六层板](../examples/multilayer/boards/buried-6.kicad_pcb)上，AGG 和 VIC 经过通孔接入 In2.Cu。两条线的中段上下有连续的 In1.Cu、In3.Cu 地平面。只取两孔之间、每端内缩 3 mm 的窗口，得到 50 mm 均匀线段。其偶模和奇模阻抗分别约为 43.77 Ω 和 43.45 Ω，最长单程时延约 332.45 ps。这里的“偶、奇”描述两根线的水平激励对称性。截面的上下材料与厚度可以不同。

同一网络在 B.Cu 上还有两段很短的引出线，紧邻的 In4.Cu 在当地没有铺铜。[换层检查](../artifacts/multilayer/transition-buried-6.json)保留孔位和残桩长度，并返回 `reference_unresolved`。中段的[四端口文件](../artifacts/multilayer/buried-6.s4p)不能用于声称整条链路合格。这样的拆分允许设计生成器复用已核对的局部解，同时保留待解决的位置。

| 任务 | 输入条件 | 可以解释的输出 |
|---|---|---|
| `stackup` | 有铜层表、物理叠层和厚度 | 铜层顺序、铜中心位置、每片介质的厚度和介电常数 |
| `solve` | 有端子、激励、温度、孔铜厚度 | 等温欧姆直流下的阻抗矩阵、层间电流、取样压差和功率 |
| `si` | 单线或共线段组成的等宽平行双线，邻层连续参考 | 模态阻抗、无源 S 参数、反射、串扰及指定端接的波形 |
| [`coupling`](coupling.md) | 同层笔直的平行双线，可不等宽、变宽、端点错开 | 每段互容与互感，显式端接和扫频下的无损四端口及分段复贡献 |
| `transition` | 信号通孔有两个明确接入层，可沿每条接入线检查邻层 | 坐标、残桩几何、局部参考网络、直接连通的回流孔距离 |
| `loop` | 信号孔贯穿外层，内部参考区同网、同轮廓，明确选择相邻内层 | 两参考面之间均匀孔筒段的外电感和回流分配 |
| `pcbphys.stream` / `pcbphys.caprange` | 已有无源受扰线模型，另给窗口或输入电容范围 | 采样区间内峰值、数值敏感度、随电容变化的最坏值与见证点 |

这些试板使用人为设定的几何、材料和负载，尚无本组实板测量。没有推断任意板的工作状态、开关器件动态、频域电源阻抗、热分布或完整三维通道。

## 从命令行试跑

在已安装 PCBPhys 0.9.0 的环境中进入项目根目录。每条命令均只读取指定的任务和板文件。任务中的板路径相对该任务所在目录。

~~~powershell
$ex = "examples/multilayer"
python -m pcbphys stackup "$ex/boards/buried-6.kicad_pcb" -o run/stack.json
python -m pcbphys solve "$ex/supply-6-shell.json" -o run/dc.json
python -m pcbphys si "$ex/buried-6.json" --touchstone run/window.s4p -o run/window.json
python -m pcbphys transition "$ex/transition-hop-6.json" -o run/hop.json
python -m pcbphys loop "$ex/barrel-6-near-2.json" --fields -o run/barrel.json
python -m pcbphys.caprange "$ex/buried-6.range" -o run/quiet.json
python -m pcbphys.stream --root $ex --input "$ex/evaluations.jsonl" --stats
~~~

最后一条有意混入 4 条无法给出指标的请求，预期得到 11 个 `ok`、4 个 `abstain`、0 个 `invalid`，进程退出码为 3。不要将 3 当成程序崩溃或物理失效。单条任务成功退出 0，输入或路径无效退出 2。`stackup` 只做解析，不检验走线。完整结果仅在 `status=ok` 且 `quality.passed=true` 时用于排序。流式接口在弃权时将 `metrics` 设为 `null`，仍可读取原因与坐标。

~~~python
from pcbphys.stream import Evaluator

engine = Evaluator("examples/multilayer")
for name in ["buried-6", "buried-6-gap", "transition-buried-6"]:
    row = engine.evaluate({"id": name, "path": name + ".json"})
    if row["status"] == "ok":
        print(name, row["family"], row["metrics"])
    else:
        print(name, row["quality"]["reasons"], row["quality"].get("coordinates_mm"))
~~~

## 把自己的 KiCad 板接入

1. 在副本中完成铺铜，运行 DRC 并保存。再看 `stackup` 报告。板厂的实际压合厚度、介电常数和成品孔径仍须以工艺资料为准。程序不会更改原板或主动推断厂商参数。
2. 复制最相近的任务文件，改掉 `path`、网名、端子与激励。读几何前先确认真实的层号。旧版显式两层任务可照常运行。`from_board` 是新入口，单位为 mm、µm、Ω、V、Hz 和 ps，见各字段名。
3. 先查 `geometry` 或 `markers` 指向的端口、层对、铜面和问题坐标，再使用标量。目标是区分几何、物理假设和数值筛查。坐标采用 KiCad 板坐标系，y 轴向下。报告中保留任务与板文件摘要。
4. 对整条网络逐段评估。遇到未支持的焊盘堆叠、过孔工艺、槽、支路或混合参考时保留弃权，不能删掉不支持的结构后将局部结论外推。

若封装中有重号焊盘、网桥或不支持的焊盘形状，严格导入可能无法处理整板。可用[KiCad 原生局部窗口](native-windows.md)对直线段逐个检查。这个独立工具只给均匀 SI 截面，不能用于放宽整板 DC、过孔或换层判定。

### 叠层与直流

[叠层读取器](../src/pcbphys/stackup.py)支持标准 `F.Cu → In1.Cu … → B.Cu` 顺序的 2 至 32 个偶数铜层。根据物理层表读取，KiCad 新版 B.Cu 的编号可以是 2。2、4、6 层涉及真实文件解析与回归，更高层数只做合成层表测试。相邻铜层间可包含多个 core、prepreg 或 `addsublayer`。中心距离等于前后铜厚各半加中间介质总厚度。以顶层铜中心为零，向下为正。对标称厚度检查是否与铜面间总厚度或其加阻焊后的厚度一致，允许 1 µm 舍入差。阻焊不进入场解。

[四层轴向](../examples/multilayer/supply-4.json)和[六层薄壳](../examples/multilayer/supply-6-shell.json)使用 `"layers": "from_board"`。`kicad.plating_um` 指孔壁径向镀铜厚度，示例假定 20 µm。仍允许显式指定完整 DC 层表，此时取任务尺寸并核对层序。标准通孔按全高度圆焊环展开，`*.Cu` 与仅外层的 `F&B.Cu` 含义不同。穿孔焊盘须为在所有铜层保留焊环的圆形通孔。移除未用焊盘、盲埋孔、背钻等形状不在本次支持范围。更多限制见[导入约定](kicad.md)。

六层例子从顶层送入 1.4 A，各内层用理想端子抽取 0.1 A，底层流出 1 A。相邻层两孔电流之和依次为 1.4、1.3、1.2、1.1、1.0 A。只驱动主端口时，[轴向](../artifacts/multilayer/supply-6.json)与[薄壳](../artifacts/multilayer/supply-6-shell.json)阻抗分别约为 5.032 和 5.072 mΩ。有内层负载时还要计入转移阻抗。不能把主端口阻抗乘总电流当作实际压降。

### 传输线与采样

[六层 SI 任务](../examples/multilayer/buried-6.json)中最关键的部分如下。完整请求另有扫频、上升沿与端接。

~~~json
{
  "stackup": "from_board",
  "kicad": {
    "path": "boards/buried-6.kicad_pcb",
    "nets": ["AGG", "VIC"],
    "reference_net": "GND",
    "signal_layer": "In2.Cu",
    "port_inset_mm": 3.0,
    "clearance_mm": 2.0,
    "side_er": 3.7
  }
}
~~~

- 外层线只检查朝板内的相邻铜层。底层自动翻转截面法向。[四层顶层](../examples/multilayer/surface-4.json)和[六层底层](../examples/multilayer/surface-6.json)都可直接运行。若所选网络只在同一层有线段，可省略 `signal_layer`。多层走线必须指定目标层并给出正的 `port_inset_mm`，按两端相同距离截取直线窗口。
- 内层要求上下紧邻层的有效参考铜覆盖全部走线及检查余量，且两区域由同网贯通孔直接连接。检查已保存填充与设计轮廓的交集。余量至少为较大介质高度的五倍。两线净距指边到边。远层金属被连续参考面屏蔽，局部等势近似没有包含参考转换路径的电感。
- 铜侧介质不同于空气时，`side_er` 决定内层铜厚范围内两条线之间和线外的材料。上下接触介质不同且未声明时返回 `unknown_side_dielectric`。若缺少参与场解的 `epsilon_r` 也会停止计算。电阻率、损耗和受扰端的负载必须另行提供。
- 实际示例的[六层叠层](../artifacts/multilayer/stackup-6.json)中，上方 0.18 mm、εᵣ 3.7，下方 0.30 mm、εᵣ 4.4，铜厚 35 µm。宽度 0.24 mm，间距 0.76 mm。线对由 AGG、VIC 组成，报告差分阻抗是 2 倍奇模阻抗。受扰线测试只激励 AGG，VIC 两端使用给定的无源负载。
- [原线距](../artifacts/multilayer/caprange-buried-6.json)和[加宽线距](../artifacts/multilayer/caprange-buried-6-wide.json)的采样窗口均为 300 至 650 ps。输入为 1 V 入射波、280 ps 上升时间。VIC 近端 50 Ω，远端 1 MΩ 并联假定电容。5 pF 下窗口内最大绝对电压约为 423.84、41.53 µV。远端取 2–10 pF 时，连续搜索的峰值上界向上取至 0.01 µV 为 499.20、51.87 µV。含数值敏感性余量的筛查上限约为 500.33、52.31 µV。这里的界针对当前模型、离散波形和一个不确定参数。封装、ADC 采样电容切换及电荷回灌另需器件模型。

**不要用亚皮秒级的模态顺序给整板打分。** 对同一六层截面，无端口麦克斯韦解在 4 GHz 下将两侧连续金属壁从距对称面 3 mm 移至 8 mm，50 mm 上的偶模减奇模相位时延由 −0.0354 ps 变为 +0.0548 ps。该边界只是假设，无法直接折算成地孔间距。[三维端口与无端口对照](multilayer-validation.md)保留了方向不一致的结果。

### 换层、残桩和回流

[任务结构](transition.task.schema.json) · [结果结构](transition.result.schema.json) · [示例](../examples/multilayer/transition-hop-6.json) · [参考面变化](../artifacts/multilayer/transition-hop-6-mixed.json)

`transition` 逐个查找选中网络上的全高信号通孔，要求正好两段直线在不同层接入孔心。支路、侧面擦接、孔上焊盘、信号覆铜、无法确认的开孔等均会阻止打分。`markers[]` 保留孔 ID、坐标、接入层、参考面采样、残桩与该孔的原因码。`probe_offset_mm` 在每条接入线上从孔心量起，在该点检查一个直径等于线宽的圆。示例取 0.85 mm。直连候选必须位于所需参考面的同一连通区域，且填充完整覆盖候选地孔的焊环。列出的距离是孔心间距。它不能量化高频有效性，也没有预设通用的合格距离。

六层试板中孔 (125, 76) mm 从 In1.Cu 接入 In3.Cu，有上下两段悬空孔壁。`centre_span_mm` 是接入层铜中心至最外层铜中心的距离。`to_outer_face_mm` 还加最外层半个铜厚，得到 0.2125 和 0.8375 mm。最大残桩采用后者。`quarter_wave_cases_ghz` 以途经介质的最大、最小 εᵣ 分别作均匀介质，计算 $c/(4l\sqrt{\epsilon_r})$ 仅供筛查。缺少材料参数时留空。两个情景都未包含端部加载、反焊盘、相邻导体或工艺，不能当作谐振预测或实物误差界。

[局部孔筒任务](../examples/multilayer/barrel-6-near-2.json)单独选择 `geometry.reference_layers`，例如 `["In2.Cu","In3.Cu"]`。四层时可以省略，六层及更多层必须显式选择。所有内层须满足[孔筒模型](loop.md)的同参考网、平面和反焊盘限制。该例选择 0.30 mm 层间区间，地孔距从 3 mm 变到 1 mm，再改成两颗对称地孔，局部外电感为 0.3441、0.2090、0.1367 nH。[三档网格下的完整裁剪试样](multilayer-validation.md)也给出同一排序。最密档两次改动的低频电感降幅分别约为 0.502 和 0.277 nH，包含外层引出、端口与回流面。不能把不同间隙结果直接相加作为完整过孔电感。多层跨槽仅定位并停止常规 SI，双层单槽模型不会自动接管。

## 给设计迭代保留可用的反馈

| 原因码 | 先检查什么 |
|---|---|
| `reference_gap` / `reference_margin` | 走线中心是否过槽，或仅检查余量内缺铜。结合 `affected_reference` 和板上坐标定位 |
| `reference_net_mismatch` / `reference_net_change` | 邻层局部是否出现 VDD 或其他网络。先查换参考条件、地电源之间的高频通路和去耦 |
| `unlinked_references` / `no_direct_return` | 保存的铜区域能否由真实直连过孔连接。网络同名不足以确认 |
| `reference_unresolved` | 探测点邻层可能未铺铜或位于反焊盘内。检查探测偏移与残桩附近结构 |
| `via_near_trace` / `pad_inside_window` | 重新选择只含均匀直线的端口位置，保留引出结构的未知项 |
| `missing_stackup` / `stackup_thickness` | 补齐实际叠层，检查标称总厚和各区间厚度 |
| `ambiguous_reference_pair` / `reference_span` | 从顶到底指定相邻两个内层参考面 |

`ok` 指当前模型的检查通过。请分别保存数值、失败原因、覆盖率和输入假设。原始文件更新会使同一进程中的旧结果缓存失效。[重放与验证方法](multilayer-validation.md)列出可重复实验和限制。
