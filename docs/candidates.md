# 让 AI 只提交改线方案

[请求格式](feedback.stream.request.schema.json) · [响应格式](feedback.stream.result.schema.json) · [输入示例](../examples/coupling/candidates/) · [完整返回](../artifacts/coupling/candidates/) · [求解假设](coupling.md) · [负载模型](loads.md)

一次启动固定基准版、材料情景、频带、端口、数值设置和一个物理问题。每行只提供候选几何。每次都和最初的设计比较。候选不会自动成为新基准。

| 想改变什么 | 用哪个入口 |
|---|---|
| 只改走线，关注相对原版的改善 | `python -m pcbphys.feedback.stream` |
| 只改器件的端接假设，复用一版或两版的四端口 | [`python -m pcbphys.loads --stream`](loads.md) |
| 交替提交独立的直流、SI、耦合、回流或换层任务 | [`python -m pcbphys.stream`](stream.md) |

## 三个改版，三种回答

按[安装说明](release.md)安装软件，在解压后的根目录运行。省略 `--input` 后通过标准输入逐行发送请求。每次写完换行后刷新，直到读到完整的一行回复再发送下一条。最后关闭输入。输出为 UTF-8。

~~~powershell
python -m pcbphys.feedback.stream examples/coupling/contiguous.json --load examples/coupling/loads/band.load --input examples/coupling/candidates/sections.jsonl --stats
~~~

[基准](../examples/coupling/contiguous.json)包含两条长 50 和 80 mm 的走线，中部平行 12 mm，净距 0.27 mm。在 1.85–2.15 GHz 的 61 个频点上，比较受扰线远端正弦电压峰值与开路源幅值之比。两个设计共用同一未知的 1 MΩ 并联 0.5–5 pF 接收端。其他端接见[工况](../examples/coupling/loads/band.load)。

| [逐行输入](../examples/coupling/candidates/sections.jsonl) | [比较结果](../artifacts/coupling/candidates/sections.jsonl) | 含义 |
|---|---|---|
| `tighter`，净距减至 0.18 mm | `ok`、`higher` | 在所检查的频点和连续电容范围内，改版峰值较高 |
| `segmented`，平行段改成两段各 6 mm | `abstain`、`load_reversal` | 同是 0.5 pF 时改版更高，同是 5 pF 时改版更低。两个反例都在 `scenarios[0].witnesses` |
| `wider`，净距增加至 0.67 mm | `ok`、`lower` | 在这组条件下改版峰值较低 |

**接入时先看 `status`，只有 `ok` 可以读取总体方向。** 下面的 Python 代码在内存里复用同一个基准。示例把三行依次送给同一对象，无需另启进程。

~~~python
from pathlib import Path
import json
from pcbphys.feedback.stream import CandidateStudy

root = Path("examples/coupling")
study = CandidateStudy(
    json.loads((root / "contiguous.json").read_bytes()),
    load=json.loads((root / "loads/band.load").read_bytes()),
)
for request in (root / "candidates/sections.jsonl").read_bytes().splitlines():
    row = study.evaluate(request)
    if row["status"] == "ok":
        print(row["id"], row["result"]["metrics"])
    elif row["status"] == "abstain":
        print(row["id"], row["result"]["reasons"], row["result"]["candidate_evaluated"])
    else:
        print(row["id"], row["error"])
~~~

## 改 KiCad 走线时

~~~powershell
python -m pcbphys.feedback.stream examples/coupling/partial-4.json --boards examples/coupling/boards --metric next --add-film 0.015 3.4 "Assumed 15 um" --input examples/coupling/candidates/boards.jsonl --stats
~~~

每行只传文件名和请求标识，例如 `{"id":"wider-gap","board":"partial-4-wide.kicad_pcb"}`。经 `--boards` 指定的目录应为本机稳定、可信的只读快照。接入外部服务时，先在工作进程之外准备快照并隔离进程。行内禁止绝对路径、子目录、上级目录和符号链接。总线长、端口跨度、方向、有序网络、叠层和参考条件必须匹配。该工具依赖板上已保存的铺铜。

[四行候选](../examples/coupling/candidates/boards.jsonl)在三种问题下都只给出一个可用方向。下表列的是同一组基准和改版，材料情景包括裸铜和假设的 15 µm、εr 3.4 矩形阻焊。替换上面命令里的 `--metric next` 即可切换问题。

| 比较问题 | 最后一行净距从 0.27 增至 0.67 mm 的结果 |
|---|---|
| [`--metric next`](../artifacts/coupling/candidates/boards.jsonl) | 两种情景的近端峰值分别降低约 5.662、6.177 个百分点，按入射波归一化 |
| [`--load examples/coupling/loads/spacing.load`](../artifacts/coupling/candidates/boards-rc.jsonl) | 0.5–5 pF 共享电容，两个情景的峰值变化合并范围约为 −0.016472 至 −0.000717 V/V，按开路源幅值归一化 |
| [`--load examples/coupling/loads/passive.load`](../artifacts/coupling/candidates/boards-passive.jsonl) | 每个检查频点允许同一未知无源负载。裸铜系数约 0.59914，假设有阻焊约 0.75483，取较大值 0.75483 |

前三行分别是未改动、跨槽和端口跨度改变。跨槽时总体原因为 `candidate_abstained`，进一步看 `result.scenarios[0].candidate`，可以定位到 `reference_gap`、`In1.Cu` 和 (125, 76) mm。端口改变时保留 `port_geometry_mismatch`。同一块板与自身比较也不能凭数值噪声得分。

要看材料造成的排序反转，可用[另一组显式几何](../examples/coupling/candidates/lengths.jsonl)。第 3 行从 44 mm 改成 46 mm，[返回](../artifacts/coupling/candidates/lengths.jsonl)为 `scenario_reversal`，两种情景下的有符号差值都保留在 `scenarios[].change`。

~~~powershell
python -m pcbphys.feedback.stream examples/coupling/ranking/length-44.json --metric next --add-film 0.015 3.4 "Assumed 15 um" --input examples/coupling/candidates/lengths.jsonl --stats
~~~

## 读取结果的约定

- 显式几何只接收 `id` 和完整的 `sections` 列表。分段与宽度约定见[双线输入](coupling.md)。两条路径各自的总长必须保持不变，路径身份、绕弯和隔离段相互影响由调用方核实。KiCad 输入只接收 `id` 和 `board`。行内不能修改材料、负载、阈值、网名或频带。
- `--metric` 和 `--load` 二选一。静态量可用 `integrated_cm_pf`、`integrated_lm_nh`、`max_k_c`、`max_k_l`。匹配端口峰值可用 `next` 或 `fext`。后两项和负载评测都要在基准中预先指定频带与端口参考阻抗。
- 所有 `delta` 为候选减基准。`delta_min` 与 `delta_max` 是所列情景的名义差值极值。`delta_window_v_per_v` 还计入共享电容整个范围及数值检查。`never_higher` 表示候选在各受检频点不更高，`never_lower` 则相反。此时用 `smaller_over_larger_max` 读上限倍数，两版都为零时仍允许相等。详见[系数与范围](loads.md)。
- `abstain` 时 `result.metrics` 为空。按 `result.reasons`、`scenarios[].reasons`、两侧各自的 `reasons` 和坐标查原因。同一组材料条件里即使有一项不能确认，也不给总体方向。不要把单个情景的一次改善当成整个改版的结论。
- `invalid` 时 `result` 为空。解析失败、几何不合适、超过行长或处理异常分别保留在 `error`。一条请求最多 65,536 字节，包含换行。错误行读完后继续处理下一行。批次有无效行或空输入时退出码为 2，仅有有效行且包含弃权时为 3，全有方向时为 0。`--stats` 写到标准错误流。以 `--schema request` 和 `--schema result` 导出规范。
- `session_sha256` 记录基准输入、板摘要、指标、负载、材料情景和程序版本对应的摘要。`candidate_input_sha256` 标记请求生成的候选任务。实际读取了 KiCad 板时另查每个情景的 `board_sha256`。跳过读板时不能据此推断候选文件内容。`comparisons_sha256` 关联原始比较报告，`result_sha256` 覆盖本次结果，不包括传输标识。

## 基准也可能无法判定

若基准在某个指定情景下已经不满足数值门槛，再算更多候选也无法建立统一方向。此时仍检查输入格式，返回 `candidate_evaluated=false`，留空所有候选读数和比较记录。无需再次求候选场。先查 `scenarios[].baseline.reasons` 和 `load_sensitivity_v_per_v`。

例如上面的 50 mm 和 80 mm 双线，使用 `band.load` 并同时要求裸铜和阻焊。带膜的基准在分辨率 12 下观察到约 0.001064 V/V 的数值变化，大于 0.001 V/V 的指定门槛。显式选择 `--resolution 24` 启动新的比较，两侧和全部情景共用加密设置，基准变化降到约 0.000594 V/V。程序不会自动修改分辨率、放宽阈值或丢弃情景。允许 8–32 范围内的偶数分辨率。几何失配或物理假设不适用时，加密不能解决问题。

~~~powershell
python -m pcbphys.feedback.stream examples/coupling/contiguous.json --load examples/coupling/loads/band.load --add-film 0.015 3.4 "Assumed 15 um" --resolution 24 --input examples/coupling/candidates/sections.jsonl --stats
~~~

## 性能与限制

[本地往返计时](../artifacts/coupling/candidates-timing.json)每组启动独立进程，先与基准自身比较，再依次发送 32 个不同的显式几何，每次等到完整回复才发下一条。首条含启动与基准建模，其他条目含传输、解析、求解、校验与编码，不含调用端编解码。移动平行段时可用相同截面。改变净距时每一条都要求解新截面。提前拒算的耗时不能当作求解耗时。

| 每次相对固定基准更改 | 实际求解 / 32 | 给出方向 / 32 | 首条 / ms | 中位数 / ms | 第 95 百分位 / ms |
|---|---:|---:|---:|---:|---:|
| 移动平行段，裸铜近端峰值 | 32 | 29 | 1271.5 | 15.46 | 18.89 |
| 改变净距，裸铜近端峰值 | 32 | 32 | 1262.6 | 107.07 | 123.52 |
| 改变净距，裸铜和共同 RC | 32 | 30 | 1283.7 | 137.88 | 167.22 |
| 改变净距，裸铜与假设阻焊，RC，分辨率 24 | 32 | 29 | 4670.5 | 1775.06 | 2173.26 |

同一台 Windows 11、i5-12490F、16 GB 电脑，Python 3.13.9，线性代数库单线程。所有请求都在 1.85–2.15 GHz 比较 61 个频点。前三组截面分辨率为 12。首条与自身比较，不计入 32 个候选。后续耗时保留已求解但未能给出方向的条目。

另有一组同时要求裸铜、阻焊与共同 RC，使用分辨率 12。带膜基准未通过门槛，32 次均提前返回，实际求解候选 0 次。此组的中位数 0.40 ms 只反映拒算开销，未列入性能表。上表使用默认 Python 实现。使用 `--core` 可启用[统一求解库](native-core.md)。

[计时程序](../benchmarks/candidate_feedback.py)还会将每一条回复与 Python 接口重算的摘要核对。使用开发环境执行 `python -m tools.candidate_replay --timing` 可重建示例、两份规范和计时。所有结果只对指定模型和频率采样有效。没有建立连续频带上限或实板误差保证。
