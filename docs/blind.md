# 首轮四线盲测

本工具按[首轮实物验证草案](../validation/first-test.md)冻结一个试件的一项有符号转移电阻预测。测量人员只需拿到空白测量表和事先确定的接线图。预测清单和求解报告由保管人留存，完成测量后再开盲。

**验证范围** 本页示例和自动化测试使用匿名编号及人工合成读数，未采集任何硬件数据。它们仅能检查冻结、换向计算和开盲流程。真正的硬件盲测还需要预留实体试件、校准仪表、封存预测和可追溯的现场原始记录。

## 一次准备整块试片的资料

附带的 [tools.lab](../tools/lab.py) 适用于本项目的 [C0](return-coupon.md) 和 [D0](coupon.md) 名义设计。在解压后的项目根目录、已安装对应版本的环境中运行。以下是演练。每次使用新目录。

~~~powershell
$py = ".\.venv\Scripts\python.exe"
& $py -m tools.lab prepare C0 trials/demo-c0
& $py -m tools.lab prepare D0 trials/demo-d0
~~~

| 试片 | 单源任务 | 预测保管内容 |
|---|---|---|
| C0 | TP2 → TP1、TP3 → TP1、TP2 → TP3，各测远端和附近 | 六项单源转移电阻，采用高阶能量区间中点，原始主解另存。未夹持焊盘只保留铜面。TP2 → TP3 时 TP1 悬空 |
| D0 | CAL、A、B 三项，各自单独通电 | 主预测采用轴向孔壁。B 同时封存薄壳预测，开盲时用同一组原始读数计算两个残差。CAL 单列作校准 |

默认 `role=dry_run`。有真实试件时，指定 `--role blind --batch-id 批次号 --specimen-id 试件号`，将两个编号替换为实验登记值，D0 的 CAL 会标为 `calibration`。程序核对现有任务、板、求解器、报告与区间来源及端子方向，使用交付的名义工艺，不拟合实物数据。材料或接触条件若已不符，应另建任务并按下文逐项封存。

1. 把终端返回的 `ledger_sha256` 与试验条件、容差和仪表不确定度预算一起独立登记。将 `private` 整目录交由保管人留存，内含总清单、主报告、数值区间和每项预测。存储介质和权限须另行控制。
2. 测量人只接触 `operator` 目录副本和预先核准的试验条件。目录包含接线页、板图和独立空表，文件名保持不变。不要将本项目其他资料交给测量人。按下文记录换向读数。如果测量人已看过这些公开设计的预测，记录为知情复测。
3. 收齐后把原表放在独立目录，例如 `trials/returned-c0`。下面命令中的摘要取自测前登记。`-o` 指定一个新文件。空白表、错表、缺表、多表、重复编号和被改动的预测均会拒绝。个别任务无法测量时保留失败原因和分母，可按下文单项开盲。

~~~powershell
$digest = Read-Host "输入测前独立登记的 ledger_sha256"
& $py -m tools.lab compare trials/demo-c0 trials/returned-c0 --ledger-sha256 $digest -o trials/comparison-c0.json
~~~

同板所有通道和重测只计一个试件。`model_interval_uOhm` 是固定几何和接触条件下单位激励对应的离散误差区间。它不含仪表与工艺不确定度。测量值、方向、漂移及模型差值分别保存，`assessment=not_assessed`。人工合成数据仅用于[测试](../tests/test_lab.py)，没有填入交付的空表。

## 1. 封存单项预测

准备 `pcbphys.dc.result/1` 格式的主求解报告。示例假设报告名为 `report.json`，端口和观测的 `id` 分别为 `drive` 和 `sense`。在已安装项目的环境中，从项目根目录运行以下 PowerShell 命令。若使用未安装的源码，可以先执行 `$env:PYTHONPATH = (Resolve-Path .\src).Path`。

```powershell
.\.venv\Scripts\python.exe -m pcbphys.blind freeze report.json trial01 `
  --port drive --observation sense --board-family F01 --batch-id B01 `
  --specimen-id S01 --variant A --task-id T01
```

`trial01` 必须是新目录。板族、批次、试件、变体、任务均需填写，`--role` 默认为 `blind`。校准件和开盲后回填实物尺寸的诊断结果须分开标识，不能算入预留盲测。每次冻结只激励所选端口，其他端口电流为零。预测使用 `h_ohm[观测行][端口列]` 的原始符号。仅当 `status=ok` 且 `quality.passed=true` 时才能冻结。弃权任务应另外记录在试验总清单中，统计覆盖率时保留其分母。

- `prediction.json` 保存冻结时间、软件版本、输入和报告摘要、固定元数据、端口、取样方向和预测值（Ω）。`report_sha256` 计算前用 Python 将报告按键排序，缩进两格，保留非 ASCII 字符，末尾追加单个 LF，再以 UTF-8 编码。
- `measurements.csv` 沿用[原始空表](../validation/measurements/dc_blind_template.csv)的全部列，末尾附加两个可选字段。首行数据预填固定标识和 `prediction_sha256`，不含预测数值。这里的 SHA-256 对应 `prediction.json` 原始字节。不要重新排版这个文件。

如果指定 `--enclosure FILE`，程序校验配对的主报告、来源摘要、选定端口与取样列，改用该能量区间在单位激励下的中点作为预测，同时封存 `original_h_ohm`、`model_interval_ohm`、全宽标志和方法。开盲时用同一中点计算有符号残差。见 [C0 单源示例](return-coupon.md)。两种估计方法须在看见测量结果之前选定。

将终端显示的 `prediction_sha256` 单独存入预先登记的试验记录，并留存原报告、模型来源、网格、接触几何、取样位置、仪表校准、工程容差及不确定度预算。哈希能检测错配和单方改动。若有人同时重写预测和 CSV，仍需靠独立保存的摘要核验。冻结时间来自本地时钟。

## 2. 填写读数

只对已确认能反向通电的无源试件换向。在零点、热稳定和接触检查完成后，按正向、反向、回到正向的顺序采样，每次均等待电气稳定。根据试件和仪表能力选择低自热电流。本工具不规定电流大小。

| 字段 | 记录方法 |
| --- | --- |
| `board_family` 至 `sense_neg` | 保留预填值。正向电流从 F+ 流入、F− 流出，电压始终读 S+ 减 S−。反向时保持端口标识和电压表引线不变。 |
| `current_plus_A`、`current_minus_A` | 实际有符号读回值，单位 A。前者大于零，后者小于零，幅值可以不同。 |
| `voltage_plus_uV`、`voltage_minus_uV` | 对应两次电流的有符号电压，单位 µV。允许负转移电阻和零读数。 |
| `voltage_plus_repeat_uV`、`current_plus_repeat_A` | 回到正向后的电压及实际电流。仅有电压时可算原始变化。电流若填写，须为正且同时提供复测电压。 |
| `copper_temp_start_C`、`copper_temp_end_C`、`ambient_C` | 必填，记录起止铜温和环境温度，单位 °C。 |
| `instrument_id`、`calibration_id`、`measurement_time_iso8601` | 必填，记录仪表、校准记录和采样日期时间，建议包含时区，例如 `2026-12-18T11:00:00+08:00`。 |
| `recontact_id`、`repeat_id` | 必填。每次重新接触更新前者，同一接触状态下每组换向更新后者。两者组合不可重复。 |
| `measurement_uncertainty_uOhm`、`notes` | 可选。填写非负的测量不确定度（µΩ），在备注或试验记录中注明覆盖因子、来源和相关性。 |

每一行只记同一次换向的正、反读数和可选复测。新增读数时复制固定标识，保留原始读数。未知值留空，切勿用零补齐。以 UTF-8 逗号分隔格式保存，保留标识中的前导零。可直接使用原始表头，缺少的两个附加字段会视作未测。

## 3. 开盲并复核

```powershell
.\.venv\Scripts\python.exe -m pcbphys.blind compare trial01/prediction.json trial01/measurements.csv `
  --output trial01/comparison.json
```

省略 `--output` 时结果打印到终端，指定文件须不存在。程序核对每行试件、任务、端口方向、几何与协议摘要及预测文件哈希。任一行必填项缺失、正反电流符号错误、数值非有限或编号重复时，整次比较报错，不静默丢行。请保留原始记录，依据仪表记录单独存档更正。

结果包含两份输入文件的 SHA-256、冻结的 `prediction_uOhm` 以及每行结果。仪表电压用 µV，电流用 A，所以相除直接得到 µΩ。

- `measured_uOhm` = (V₊ − V₋) / (I₊ − I₋)。差分消除固定电势偏置，随时间变化的热电势仍可能影响读数。
- `measured_minus_predicted_uOhm` = 实测 − 预测。保留方向，近零读数无需除以预测值。
- `drift_uV` = V₊复测 − V₊。若复测电流有读回值，`corrected_drift_uV` 还会从该变化中减去实测电阻 × (I₊复测 − I₊)。这一步只扣除线性电流差的影响，不能证明剩余变化的成因。
- `copper_temp_change_C` = 终温 − 初温。未测的可选项在 `missing_optional` 中列出，相应数值为 `null`。

例如，冻结值为 −900 µΩ，正反电流分别为 +0.25 A 和 −0.20 A，电压分别为 −216.25 µV 和 +191 µV。实测电阻为 −905 µΩ，实测减预测为 −5 µΩ。若复测为 +0.24 A、−205.7 µV，原始变化为 +10.55 µV，扣除电流变化后为 +1.50 µV。

同一份清单的 `specimen_count` 固定为 1，`reading_count` 只计换向记录。复测、重复接触和同板变体均不能直接当作独立样本。`assessment` 固定为 `not_assessed`。工具保留差值和不确定度，合格判定与排名还需事先确定的容差、适用工况和误差依据。开盲后如调整模型，应另留未参与修改的试件再测。
