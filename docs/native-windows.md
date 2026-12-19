# 从复杂 KiCad 工程中提取局部直线

[工程窗口实验台](../artifacts/multilayer/index.html#demo) · [提取记录](../artifacts/multilayer/reference/windows.json) · [22 条独立任务](../artifacts/multilayer/native-tasks.jsonl) · [独立场解](../artifacts/multilayer/reference/window-fields.json) · [多层使用说明](multilayer.md)

有些板上包含重复焊盘号、异形钻孔、网络桥接或其他严格导入器无法完整表示的结构。若只想研究一段远离它们的均匀线，可让 KiCad 解析整板，在保存的铜面和临时重铺的铜面上分别检查局部区域，再交给 PCBPhys 做无损传输线评估。工具仅取直线窗口，不接受任何整板合格推断。

## 不等宽和局部平行耦合

[7 条耦合输入](../artifacts/coupling/native-tasks.jsonl)可以在只安装 PCBPhys 的环境中复算。原生工具在五块示例工程中的四块找到 7 个合格的外层平行窗口，其中 3 个不等宽。具体范围、阻挡原因和坐标见[原始提取记录](../artifacts/coupling/reference/windows.json)。[材料对照](../artifacts/coupling/index.html#checks)保留每个截面的独立有限元结果。此组和下文的 22 个 SI 窗口使用不同的选择条件，有些区域可能同时出现。

~~~powershell
python -I -X utf8 -m pcbphys.stream --input artifacts/coupling/native-tasks.jsonl --stats
~~~

若已安装 KiCad，下面的命令在四层试板上寻找不等宽双线窗口。`--mode coupling` 只评估共同投影内的均匀直段。省略 `--stop-hz` 时只算几何耦合，指定后采用 50 Ω、0 至指定频率、101 点。未导出的弯折、台阶、引出和其他区域均不参与这个局部网络。

~~~powershell
python -I -X utf8 tools/line_windows.py examples/coupling/boards/partial-4.kicad_pcb --mode coupling --kicad-python "D:\eda\bin\python.exe" --reference GND --layer F.Cu --net AGG --net VIC -o run/coupling-local.json --tasks-out run/coupling-local.jsonl
~~~

对于本例，完整的平行长度为 12 mm。自动选择最长合格的单记录局部窗口时仅保留约 3.58 mm。需要考虑两个网络的真实错位端部和变宽时，用[完整双线路径](coupling.md)。当 `partial-4-slot` 的局部窗口避开参考槽时，完整路径仍按 `reference_gap` 弃权。

## 不安装 KiCad 也能试的 22 个 SI 任务

在解压目录中安装 [wheel 及依赖](release.md) 后运行下列命令。两种调用的结果都是局部截面，第一种返回精简指标，第二种还可生成对应的四端口文件。

~~~powershell
python -I -X utf8 -m pcbphys.stream --input artifacts/multilayer/native-tasks.jsonl --stats
~~~

~~~python
import json
from pathlib import Path
from pcbphys.si import solve
from pcbphys.si.export import write_touchstone

data = json.loads(Path("artifacts/multilayer/reference/windows.json").read_bytes())
window = data["demos"]["CM5_MINIMA_3"]["windows"][0]
result = solve(window["task"])
if result["status"] == "ok":
    print(window["ports"], result["sections"][0]["differential_ohm"])
    Path("run").mkdir(exist_ok=True)
    write_touchstone(result, Path("run/cm5-window.s4p"))
~~~

这一步完全使用固定的数值截面。`task` 中没有设计文件路径，也不会重做几何检查。窗口绑定关系见提取记录中的 `result_sha256` 和 `windows[]`。设计、叠层、工艺参数或参考网有变化时，须从源板重新提取。改变扫频、无源端接或时域激励时，可以复用原截面，仍要检查新任务的 `status` 和 `quality`。

## 用自己的板计算

需要解压目录中的 [line_windows.py](../tools/line_windows.py)、[kicad_window_capture.py](../tools/kicad_window_capture.py) 和 KiCad 10.0 所附带、能导入 `pcbnew` 与 `wx` 的 Python。测试版本为 10.0.8。两套 Python 分别负责求解和原生几何读取，不必把 PCBPhys 安装进 KiCad。示例中的 KiCad 安装路径按本机调整。输出路径须为新文件。

~~~powershell
$kp = "D:\eda\bin\python.exe"
$board = "examples/multilayer/boards/buried-6.kicad_pcb"
python -I -X utf8 tools/line_windows.py $board --kicad-python $kp --reference GND --layer In2.Cu --side-er 3.7 --net AGG --net VIC --inset-mm 3 -o run/local.json --tasks-out run/local.jsonl
python -I -X utf8 -m pcbphys.stream --input run/local.jsonl --stats
~~~

- **固定窗口**。`--inset-mm 3` 会从两根直线的公共投影区间两端各内缩 3 mm。此例得到 50 mm。将文件名换成 `buried-6-gap.kicad_pcb`，使用新的输出路径，预期返回 `abstain`、`saved_reference_gap`，退出码 3。没有合格窗口时不会生成 JSONL。指定一到两个 `--uuid` 能精确选择原板中对应的直线段，不能与 `--net` 同用。给一个网名时按单线处理，给两个网名时按顺序选择平行线。一个网可能有多段符合条件的直线。
- **探索模式**。省去 `--inset-mm`，每个候选取通过条件的最长连续子段，按长度排序，默认最多求解 5 个。`--mode pair` 仅搜索两条等宽平行线，`--mode single` 仅搜索单线，默认两者都查。`--limit` 可取 1 至 100。`--min-length-mm` 默认 2 mm。平行的两根信号不一定是实际差分对。自动找到槽两侧局部可用的子段也会标注裁剪量。比较改版时应使用相同的物理端口和窗口，不能奖励删掉了困难部分的候选。
- **层与材料**。此工具限定 2、4、6 铜层，有已保存的物理叠层。指定 `--layer` 可限制搜索。有限厚内层铜上下接触不同介质时，需给该内层的 `--side-er`。留空会保留 `unknown_side_dielectric`，不会替用户猜测材料。外层默认铜侧为空气，不可设置此参数。
- **工况**。默认 50 Ω 参考、无损、0–1 GHz、101 点。用 `--stop-hz` 改变上限。运行成功只说明本次至少一段通过检查，退出码 0。输入错误退出 2。若全部没有可用指标则退出 3。原始几何中的网名、UUID、坐标和输入哈希保存在输出，分享前请考虑设计保密。
- **批量输入**。`--tasks-out` 只导出 `status=ok` 且 `quality.passed=true` 的局部数值任务。`id` 由原报告摘要前 16 位及从 1 开始的窗口序号组成。单独的 JSONL 无法证明这些段在现有板上仍满足几何条件。始终保留原报告与输入。`-o` 省略时将完整报告输出到标准输出。

### 无人值守时如何处理 KiCad 提示

原生读取器用 wx 日志接口接收诊断，避免在缺字体时弹窗等待。KiCad 的警告、错误和无法识别的普通提示会阻止求解，退出码为 2。若仅收到已识别的字体替换通知，且铜层与板框均未发现文字，报告会保留 `provenance.native_messages` 和 `provenance.has_physical_text`，继续核对几何。铜层或板框存在文字时，即使只提示一种字体替换也会保守停止。先安装工程所需字体或检查原版图后再提取。不同系统语言、字体库或 KiCad 版本可能改变提示内容和报告摘要。工具没有修改字体设置。

Tiny Tapeout 示例有两条替换提示，涉及 Liberation Mono 与 FreeMono。检查原文件，两种字体只用于正反面丝印。保存的窗口和数值与原先提取结果一致。另用临时副本将其中一处文字移到铜层，验证此时拒绝导出任务。几何快照和变更副本均不随包分发。

## 哪些几何会挡住窗口

1. 复制板和同名的 `.kicad_pro`、`.kicad_dru` 到临时目录。KiCad 在副本内建立连接、提取板框和铜面，并在内存中重新铺铜。检查板文件摘要、铜层顺序、板厚和坐标单位。原文件不改写。外部资源、工程变量、特殊制造步骤和未保存的编辑状态不保证能重现，提取前应先原生检查并保存工程。
2. 以每条直线或同层平行的两条直线为候选。常规 SI 双线要求等宽，`--mode coupling` 也接受不等宽。共用区间采用沿线投影，净距为边到边距离。两侧从铜边量起，两端从端口量起，保护距离至少为较大相邻介质厚度的五倍，并加上多边形离散余量。将穿过该矩形的障碍投影成区间，不沿走线稀疏采点。孔、焊盘、弧段和部分图元用保守包围框处理，可能多拒绝一些可用段。
3. 在保存与重铺的两种状态下，检查完整走廊是否位于板框内、信号铜是否连续、是否有多余铜，以及相邻层的目标参考网填充和实际铜是否完整覆盖。内层还要求两种状态都能确认同一颗同网、全厚、未去除焊环且无背钻的贯通孔连接所选两片参考区。直连孔的存在不能证明高频回流足够好。
4. 对合格几何构造 `pcbphys.si/1` 的显式局部截面，继续做网格、计算域、互易性、无源性与带宽检查。`eligible` 是几何合格的窗口数，`evaluated` 是实际求解数，`accepted` 是通过数值检查的窗口数。`blocked_candidates` 记录被筛掉的候选和代表性原因。同一物理走线可能参与多个候选，不能按这些计数推导走线覆盖率。
5. 按网名或 UUID 指定目标时，`blocked_examples` 最多保存 32 个被挡住的候选，包含网络、层和 UUID。能定位的几何问题还给出 `affected_layer` 和 `witness_mm`。标记位于所检查区域内，可以落在检查余量中。它未必是中心线跨槽的位置。`saved_reference_gap` 也可能由同位置的异网平面引起，需结合原板或严格入口的原因码判断。
6. 端口坐标在 `ports[].start_mm` 和 `end_mm`。`common_overlap_mm` 是裁剪前的公共直段长，`excluded_ends_mm` 指两端裁掉的长度。`whole_route_evaluated` 恒为 `false`。支路、过孔、BGA 扇出、换层、阻焊、附近有限尺寸金属和器件都没有进入导出的理想均匀线段。需要检查整条信号时保留每个未覆盖部分。

## 真实工程上的覆盖范围

下表采用 KiCad 10.0.8 安装目录随附的工程，参考网 GND，自动搜索单线与双线，每段至少 2 mm，上限 100 个。入选者全在外层。对工程没有做布线修改，也没有将这些文件或临时快照打包。

| 工程 | 铜层 | 评测窗口 | 其中双线 |
|---|---:|---:|---:|
| CM5_MINIMA_3 | 6 | 2 | 2 |
| kit-dev-coldfire-xilinx_5213 | 4 | 2 | 0 |
| One-Air-Max | 4 | 6 | 1 |
| tinytapeout-demo | 4 | 4 | 0 |
| video | 4 | 8 | 1 |

顶层 14 段、底层 8 段，全部通过当前数值筛查。这组示例只验证局部流程在复杂实体工程文件上可运行。没有验证任意封装、整网覆盖率或这些工程的硬件性能。内层用另三块固定正例交叉检查，另有两块外层正例和三个负例。相同内层窗口的阻抗与长度应和严格导入完全一致。外层控制任务固定各内缩 3 mm，所以核对截面阻抗，44 mm 的时延不能与 50 mm 直接相等。

[独立有限元脚本](../benchmarks/multilayer_window_fields.py)另取 10 种不同截面，解全宽度静电场，再比较名义裸铜和两个独立的假设情景。一个在检查余量以外增加同层、同厚、左右对称的接地铜，另一个只在基材及铜顶和侧壁加上 15 µm、εᵣ 3.4 的矩形随形绝缘膜。两者都没有从示例板推断实际加工条件。例如 CM5 第一段的快速差分阻抗为 104.694 Ω。独立解在裸铜、额外接地铜和假设阻焊下分别为 104.694、104.653、99.691 Ω。数值和解释见[验证记录](multilayer-validation.md)。

![从原始直段中裁出合格窗口并切换假设工况](../artifacts/multilayer/windows.png)

### 六层示例中的内层候选

CM5_MINIMA_3 的 In2.Cu 和 In3.Cu 上有走线。两层铜的相邻材料分别给出 εᵣ 4.45 和 4.60，铜侧材料未知。首次筛查有 123 个候选因此停算。为了区分材料缺失与几何限制，又将两种 εᵣ 分别用作铜侧的假定值。每次保持参考网、最短长度和余量不变。每行链接指向对应层、对应假设的原始记录。

| 层 | 未指定时缺材料 | 两个假设 | 直段长度不足 | 同层障碍 | 参考层受阻 | 可用 |
|---|---:|---|---:|---:|---:|---:|
| In2.Cu | [106](../artifacts/multilayer/reference/inner/cm5-in2-unknown.json) | [4.45](../artifacts/multilayer/reference/inner/cm5-in2-4.45.json) 或 [4.60](../artifacts/multilayer/reference/inner/cm5-in2-4.60.json) | 56 | 16 | 34 | 0 |
| In3.Cu | [17](../artifacts/multilayer/reference/inner/cm5-in3-unknown.json) | [4.45](../artifacts/multilayer/reference/inner/cm5-in3-4.45.json) 或 [4.60](../artifacts/multilayer/reference/inner/cm5-in3-4.60.json) | 13 | 2 | 2 | 0 |

两种材料假设下的几何筛查计数相同。候选由单线或等宽平行双线构成。工具对每个候选记录一种代表性原因，这些计数不能用于推断独立缺陷数。受保护的直段至少需留出 2 mm 可用长度及两端余量。In2.Cu 较大的相邻间距是 0.50 mm，单端余量至少 2.50 mm。In3.Cu 对应 0.55 mm 和 2.75 mm。在这样的范围内，补入材料假设仍无法得到合格几何。这只说明当前均匀线模型无法覆盖这些候选。

在独立解压目录运行下列 PowerShell 命令可以复现六份报告。使用前文定义的 `$kp`。每一项预期都退出 3。若工程或 KiCad 版本不同，应重新核对原始报告。

~~~powershell
$cm5 = "D:\eda\share\kicad\demos\cm5_minima\CM5_MINIMA_3.kicad_pcb"
foreach ($n in 2,3) {
    foreach ($er in "unknown","4.45","4.60") {
        $extra = @()
        if ($er -ne "unknown") { $extra = @("--side-er",$er) }
        python -I -X utf8 tools/line_windows.py $cm5 --kicad-python $kp --reference GND --layer "In$n.Cu" --limit 100 @extra -o "run/cm5-in$n-$er.json"
        if ($LASTEXITCODE -ne 3) { throw "请核对原始工程或运行环境" }
    }
}
~~~

## 原生读取与数值计算分别要多久

[原始计时](../artifacts/multilayer/reference/window-timing.json)采用 Windows 11、i5-12490F、16 GB 内存、Python 3.13.9 和 KiCad 10.0.8。全波计算结束后，按工程依次运行。BLAS 和 OpenMP 的线程数设为 1。每块板做三次原生提取，每次清除截面缓存并启动 KiCad Python，逐次核对整个几何和数值报告与原记录一致。表中时间单位为秒，每列独立取中位数，所以前两项相加可能与总计不完全相等。

| 工程 | 有网名直段数 | 读板与重铺 | 搜索与求解 | 总计 |
|---|---:|---:|---:|---:|
| CM5_MINIMA_3 | 1,884 | 5.177 | 0.853 | 6.029 |
| kit-dev-coldfire-xilinx_5213 | 2,934 | 3.998 | 1.484 | 5.638 |
| One-Air-Max | 1,638 | 4.265 | 1.098 | 5.394 |
| tinytapeout-demo | 2,143 | 6.556 | 2.053 | 8.770 |
| video | 7,932 | 13.335 | 8.671 | 22.006 |

若版图和叠层已经核对，22 条显式任务可以用默认 Python 路径在常驻进程内重算。每轮从空截面缓存开始，整批中位数 **251.61 ms**，平均到每条约 11.44 ms。保留截面场解后，整批中位数 **32.61 ms**，平均到每条约 1.48 ms。两种条件都禁用整条结果缓存，分别跑七轮。22 条任务包含 10 种截面，前一种也允许同一批内复用。计时包含内存中的输入解码与求解，未计操作系统管道、输出编码、写盘和原生几何检查。改动走线、参考孔、铺铜或工艺后，需重新判断窗口是否可用。

## 重做提取与场解

在[开发环境](release.md)中运行。第一条会更新公开的提取记录和 22 条任务，要求示例目录和输入文件与本次版本一致。版本不同可能改变层表、原生填充、窗口或摘要。第二条只需随包的提取记录，可独立复算，无需安装 KiCad。

~~~powershell
python -m benchmarks.multilayer_native --kicad-python "D:\eda\bin\python.exe" --demos "D:\eda\share\kicad\demos"
python -m benchmarks.multilayer_window_fields
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
python -m benchmarks.multilayer_native_timing --kicad-python "D:\eda\bin\python.exe" --demos "D:\eda\share\kicad\demos"
python -m tools.multilayer_replay --viewer-only
~~~

[计时报告](../artifacts/multilayer/reference/window-timing.json)将原生读取、几何搜索与数值重算分开。原生路径包含整板解析、重铺和多边形处理，较大的工程可能需要几十秒或更久。低延迟设计循环可以复用已检查的显式截面。批量报告给出的毫秒级计算时间不包括原生读板和重铺。
