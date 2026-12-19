# 回流试样的测前封存、采集与开盲

[局部任务](loop.md) · [双端口提取方法](loop-observe.md) · [计划示例](loop-trial.example.json) · [计划规范](loop.trial.schema.json) · [工具](../tools/loop_lab.py)

用于先固定一个开槽或过孔改版的预测、容差和采集清单，再接收配对的 Touchstone 文件。普通 `loop-observe` 仍可直接读已有数据。需要事先固定实验安排时使用本页工具。它不连接仪器、不校准 VNA、不做去嵌，也不修改输入板。

## 用随包仿真文件演练

以下命令在解压目录内运行，使用安装过 PCBPhys 的 Python。演练只用[开槽](../artifacts/loop/observation/two_port_slot.s2p)和[完整参考面](../artifacts/loop/observation/two_port_solid.s2p)两份 openEMS 文件。每次选择新的试验目录。`$seal` 和 `$summary` 在演练中直接保存在内存。正式实验应在不同时间独立登记它们。

~~~powershell
$base = Join-Path "trials" ("loop-demo-" + [Guid]::NewGuid().ToString("N"))
$trial = Join-Path $base "sealed"
$back = Join-Path $base "incoming"
$out = Join-Path $base "result"
$setup = python -I tools/loop_lab.py prepare artifacts/loop/slot-control.json docs/loop-trial.example.json $trial | ConvertFrom-Json
if ($LASTEXITCODE -ne 0) { throw "Cannot prepare trial" }
$seal = $setup.seal_sha256
Get-Content -Encoding UTF8 (Join-Path $trial "operator/instructions.txt")

# 仅演练时用随包的数值文件模拟回收。正式实验请保留真实仪器原始文件。
New-Item -ItemType Directory -Path $back | Out-Null
$sheet = Get-Content -Raw -Encoding UTF8 (Join-Path $trial "operator/acquisition.json") | ConvertFrom-Json
Copy-Item -LiteralPath artifacts/loop/observation/two_port_slot.s2p -Destination (Join-Path $back $sheet.captures[0].file)
Copy-Item -LiteralPath artifacts/loop/observation/two_port_solid.s2p -Destination (Join-Path $back $sheet.captures[1].file)

$result = python -I tools/loop_lab.py analyze $trial $back --seal $seal -o $out | ConvertFrom-Json
if ($LASTEXITCODE -notin 0,3) { throw "Cannot analyze trial" }
$summary = $result.summary_sha256
$result.metrics
python -I tools/loop_lab.py verify $out --seal $seal --summary-sha256 $summary
~~~

预期结果为预测 1.917749 nH、仿真端口读数 1.887526 nH，后者减前者为 −0.030223 nH。在示范容差 0.10 nH 下得到 `within_declared_tolerance`。这是对既有仿真数据的演练，不能作为盲测成功或硬件精度证据。这里没有独立重复采集和零差对照。

## 事先确定一份硬件计划

1. 让保管人把可比较的两个任务交给 `loop-compare`，先检查几何、工艺假设和可比性。只接受 `ok` 的配对预测。将原板版本、层叠、生产批次、接线图和仪器配置独立归档。板文件摘要保存在预测中，工具不会把板文件打进采集单。
2. 从示例复制计划到 `trials` 下。`provenance` 设为 `measured` 只表示计划采集硬件数据。`trial_id` 用每次试验唯一的标识，`source` 填写批次和采集来源。`calibration` 约定校准方法和版本，`reference_planes` 说明端口方向和参考位置。除 `source` 外的两项说明会出现在采集单中，不要写入预测结果和私密备注。
3. 试件标签 `left_specimen` 和 `right_specimen` 与预测的左、右严格对应。采集单的 A 表示左、B 表示右。`repeats` 是独立的目标配对次数。需要零差对照时设置 `blank_specimen` 和 `blank_repeats`，每一对均对同一试样独立重接两次。重接不等于新增独立生产的试件。计划标识和试件标识可用 1–48 个英文字母、数字、下划线或短横线，开头必须是字母或数字。
4. `min_hz`、`max_hz`、`points` 固定等间隔线性频点，包含首尾。实际文件必须覆盖同样的扫描，不能加点、删点或自行插值。工具会验证拟合所需的低频覆盖、最高频率电尺寸和预测使用的实参考阻抗。查看[完整端口约定](loop-observe.md)。`extraction_tolerance_nh` 控制提取质量，`agreement_tolerance_nh` 衡量与预测的允许偏差，比较配置中的 `margin_nh` 控制设计之间最小有意义的变化。三者用途各异。应根据应用预算、测量分辨率和独立先导试验设定。
5. `prepare` 生成 `private` 和 `operator` 两个目录，工具不会向外发送文件。将返回的 `seal_sha256`、生成时间、试验编号和试样对应关系交给独立保管人登记。保留原 Python 环境。只将 `operator` 中的采集清单副本、接线图和实验约定提供给测量人员。若对方已看过预测，请记录为知情复测。

## 执行与复核

- 先进行独立校准与检查。依照 `instructions.txt` 的顺序，按每行的试件编号和文件名记录原始两端口文件。P 为目标配对，Z 为零差对照，偶数轮反转 A、B 采集顺序，分析方向始终为左减右。交回目录只放本次采集的文件，另行保存校准数据、重接情况、温度和未成功的试验。
- `analyze` 按登记的摘要检查预测、计划和采集单，复制原始文件，核对全部预定文件名和频率，再调用 `loop-observe`。复用同一份采样数据即使改了注释、只复用单侧或把符号零写成不同形式，仍会被检查。时序、批次和接线真实性需要外部记录。文件内容被放入相反试样的文件名时，差值可能反向。工具不会根据预测偷偷调换文件。
- `summary.json` 给出总体状态、物理量或拒算原因。`observation.json` 给出各配对的检查细节。`captures`、`manifest.json` 和 `prediction.json` 允许用 `loop-observe` 直接重放。`plan.json` 和 `ledger.json` 保留事先登记的计划与来源。该目录包含原始采集和预测，按私有试验记录管理，将 `summary_sha256` 在开盲时另行登记。
- `verify` 使用测前和测后两份独立摘要，重算封存与观察结果，逐字节验证清单、摘要和分析结果。它要求同一版本的工具与求解器、相同的数值环境和精确复现。若更换库或机器产生末位差异，需保留原始档案，另做一次标明环境差异的重放，不能修改原始摘要。
- 退出码 0 表示有明确判断。结果仍可能为 `outside_declared_tolerance`。退出码 3 表示审查后弃权，观察报告保留原因，指标为空。退出码 2 表示输入、历史记录或文件不符，原有目录不会被覆盖。缺样应登记失败，不应在看到结果后删减计划再当作同一试验。

**摘要的限制**　文件摘要可以发现与登记内容的差异。它不能独立证明采集来自真实硬件、所有重接都按计划执行、登记发生在测量之前或现场未出现操作错误。计划、代码及数据均需要独立保管。所有结果保留 `hardware_validation=not_established`。
