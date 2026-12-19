# 同一进程评测直流、SI、双线耦合、局部回流与换层几何

[请求规范](stream.request.schema.json) · [结果规范](stream.result.schema.json) · [九行示例](../examples/evaluations.jsonl) · [对应输出](../artifacts/stream/examples.jsonl) · [性能原始记录](../artifacts/stream/timing.json)

一个进程接收一串独立的 PCB 候选任务，按输入顺序逐行给出 JSON。适合 AI 生成候选后调用。每个模型保留自己的单位、门槛和拒算原因。请按任务目标选择指标，分别统计覆盖率和弃权率。这里没有统一奖励分，也没有芯片行为预测。

四层、六层的[混合请求](../examples/multilayer/evaluations.jsonl)以 `examples/multilayer` 为根目录。`dc` 自动读板返回 `resolved_layers`，`si` 的 `conditions.stackup` 在解析成功后给出实际截面，`markers` 含信号层、参考层和定位信息。`transition` 逐孔保留几何诊断，不能用它替代失效的 SI 评测。[查看示例和原因码](multilayer.md)。

## 运行示例

安装 [wheel 和依赖](release.md) 后，在解压目录执行。对许多小型矩阵，限制本进程的线性代数线程数通常能避免额外开销。此设置不由库自动修改。

~~~powershell
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
python -m pcbphys.stream --root examples --input examples/evaluations.jsonl --stats
python -m pcbphys.stream --schema request
python -m pcbphys.stream --schema result
~~~

示例的退出码是 **3**。九条请求中七条有指标，两条因模型条件不满足而弃权。第九条重复第六条，沿用计算结果，仍返回自己的 `id`。`--stats` 在读到文件末尾后将汇总发往标准错误，标准输出只含结果。省略 `--input` 会从标准输入读到 EOF。每条响应写完即刷新，无需关闭输入才能读到结果。

| 状态 | 可以消费的内容 | 进程退出规则 |
|---|---|---|
| `ok` | `metrics`、工况和数值检查。含义限于当前模型 | 非空且全部可算时为 0 |
| `abstain` | `quality.reasons`、可用坐标和补充诊断。主指标始终为 `null` | 至少一条弃权，且无输入错误时为 3 |
| `invalid` | 输入、文件或处理错误。可识别时保留请求 ID | 有错误或流为空时为 2 |

空白行也是一条无效请求。非法 JSON、重复键、非有限量或缺失任务只影响当前行。打开输入流、选择根目录等启动阶段的错误可能直接使进程以 2 退出。生产者应同时检查行数、ID、状态和退出码。脚本如需保证输出文件采用 UTF-8，可用 Python 的二进制管道保存，避免旧版终端重定向时转码。

## 选择任务

每行必须有 `id`，另给 `path` 和 `task` 中的一项。`path` 指向一个单次任务 JSON。`task` 直接内嵌同格式的对象。两种写法都以任务的 `format` 选择求解器。

| 任务 | 常用输出 | 解释与限制 |
|---|---|---|
| `pcbphys.dc/1` | `z_ohm`、`h_ohm`、`cases[].observation_v`、`dissipated_w` | 给定温度下的欧姆网络。以端口和观察次序解释矩阵。电压正负还要检查 `observation_sign_resolved` |
| [`pcbphys.si/1`](si.md) | `max_s11_abs`、`max_flight_ps`、`fext_peak_v`、`loaded_far_peak_v` | 连续参考面的准 TEM 线。时域指标只在请求相应激励和负载时出现，缺失项不能当作 0。`conditions` 包含叠层、损耗、扫频和端接 |
| [`pcbphys.coupling/1`](coupling.md) | `integrated_cm_pf`、`integrated_lm_nh`、`max_k_c`、`max_k_l`、`intervals` | 可不等宽和错位。扫频与实数参考阻抗同时指定后才返回无损四端口的近端、远端峰值及复数贡献 |
| [`pcbphys.transition/1`](multilayer.md) | 过孔数、残桩数、最长残桩、各信号孔最近直连回流孔距离的最大值 | 单位 mm。`markers` 可包含部分局部诊断。仅支持标准通孔几何，不预测谐振或 S 参数 |
| [`pcbphys.loop/1`](loop.md) | `quantity`、`value_nh`、两边或各地孔的回流占比 | `slot_excess_nh` 为开槽相对无槽的增量。`via_section_nh` 只涵盖两内参考面之间的均匀孔筒段。不能将两个数相加推算整板反射 |

本接口收取单次求解任务。比较两个版本时，要固定端口、参考、叠层、激励和观测量，留出数值与参数不确定性的余量。需要工况复核、严谨的直流区间或改版排序时，使用相应的 `compare-limits`、`si-compare` 或 `loop-compare`。需要波形、场和原始网络时，用完整的 `solve`、`si` 和 `loop` 命令。

### 先评几何，再决定是否扫频

~~~powershell
python -m pcbphys.stream --root examples --input examples/coupling/tasks.jsonl --stats
python -m pcbphys.stream --root examples --input examples/coupling/coating.jsonl --stats
~~~

第一组[十条任务](../examples/coupling/tasks.jsonl)包含只求几何、四层、六层和跨槽示例。第二组[三条任务](../examples/coupling/coating.jsonl)测试假设的表面阻焊，包括一条内层误用。两组退出码均为 3。`intervals` 只包含实际的耦合区间，板文件输入还返回坐标与原走线 UUID。`metrics.next.peak_abs`、`metrics.fext.peak_abs` 为相对入射波的幅值，和 `si` 的时域伏特数有不同含义。不要把 `null` 解释成 0。

常驻接口只评估每个独立任务。保留某个基准并逐次比较，或需要核对两种材料假设是否给出相反建议时，可用[`CouplingStudy` 与 `python -m pcbphys.feedback`](coupling.md)。[七组独立计时](../artifacts/coupling/timing.json)关闭整条结果缓存，分开记录截面复用和新截面的成本。

### 示例中的跨槽线路

~~~json
{"id":"gap-1","path":"si/split.json","local_check_hz":100000000}
~~~

`local_check_hz` 是**单根 KiCad 信号线**的可选独立检查频率，单位 Hz。只在 SI 识别到 `reference_gap` 时尝试局部模型。该频率不改变 SI 的边沿或扫频，不是从高速仿真中推导出的安全频率。它不能让超出适用域的 SI 仿真通过。

- 主结果返回 `status=abstain`、`metrics=null`，定位到 (125, 76) mm。
- 独立检查使用同一份板、网络、参考网、相对介电常数和参考阻抗，复核板文件摘要、层距和是否确实存在开口。几何符合条件时，`local_diagnostic.metrics.value_nh` 约为 1.918，`supplementary_only=true`。这是 100 MHz 电尺寸筛查通过后的零厚理想导体静磁增量。它不提供这条走线的 S 参数。
- 若把检查频率改为 2 GHz，局部检查也会返回 `abstain` 和 `electrically_large`。无开槽问题时通常没有 `local_diagnostic` 字段。
- 板文件依赖已保存的敷铜。修改 KiCad 后须重新填充并保存。`stackup_overrides` 列出完整 SI 提取时与板上叠层提示不同的显式参数。KiCad DRC 与电气可用性要分别判断。

### 示例中的模拟采样时间窗

给明确指定受扰端 RC 的双线任务加上 `sampling_windows`，就能在一个请求里核对多个采样时刻、端口和预算。时间相对近端入射高斯阶跃的中点。起止相同表示单点，区间取闭区间的最坏瞬时干扰。完整定义和电路复核见[采样窗口](sampling.md)。

~~~json
{"id":"sense","path":"si/sampling.json","sampling_windows":[{"id":"clock","port":"far","start_ps":1950,"stop_ps":2050,"limit_v":0.001}]}
~~~

本例给出 `sampling.readings[0].worst_abs_v` 约 0.000236 V，`worst_case_budget=within`。`within`、`exceeded`、`uncertain`、`not_requested` 分别表示预算内、超出预算、数值变化与预算重叠、未给预算。主状态 `ok` 只说明有可用结果。[离线交互页](../artifacts/stream/index.html)能比较三档电容和两种布线间距。

## 在 Python 中重复调用

~~~python
from pcbphys.stream import Evaluator

engine = Evaluator("examples", cache_size=64)
for tag, path in [("a", "si/sampling.json"), ("b", "loop/via-skew.json")]:
    result = engine.evaluate({"id": tag, "path": path})
    if result["status"] == "ok":
        print(tag, result["family"], result["metrics"])
    else:
        print(tag, result["status"], result["quality"]["reasons"])
~~~

生成器直接给几何时，可以完全不用磁盘输入。下例用两个接地位置演示，可独立复制运行。

~~~python
from pcbphys.stream import Evaluator

engine = Evaluator(cache_size=0)
for d in (1.0, 3.0):
    task = {
        "format": "pcbphys.loop/1", "name": "One return",
        "er": 4.2, "reference_ohm": 50.0, "test_frequency_hz": 1e8,
        "source": "Ideal circular barrels in a 1 mm uniform section",
        "geometry": {
            "kind": "via", "height_mm": 1.0,
            "signal": {"id": "S", "x_mm": 0, "y_mm": 0, "radius_mm": 0.17},
            "returns": [{"id": "G", "x_mm": 0, "y_mm": d, "radius_mm": 0.17}]
        },
    }
    r = engine.evaluate({"id": f"distance-{d}", "task": task})
    if r["status"] == "ok":
        print(d, r["metrics"]["quantity"], r["metrics"]["value_nh"])
    else:
        print(d, r["quality"]["reasons"])
~~~

`Evaluator()` 不开放文件读取，只能提交自包含任务。指定 `root` 后，任务文件相对根目录定位，文件中引用的板相对任务文件所在目录定位，内嵌任务中的板则相对根目录定位。仅允许根目录内的相对 `.json` 和 `.kicad_pcb` 引用。解析器没有独立的内存、CPU 和操作系统权限隔离。面向不受信任的用户部署时需额外隔离，限制输入和运行资源，并使用只读且固定的文件快照。不要在求解过程中并发改写引用文件。

## 复用与追溯

- 一个 `Evaluator` 按顺序服务一条流。多进程工作时每个进程单独创建实例。默认缓存最近 64 份已求解结果，最大 4096 份，单份编码长度超过 262144 字节时跳过缓存。`--cache-size 0` 关闭整条响应缓存，求解器内部仍能复用相同截面等中间结果。
- 每次重新读取任务和相关板文件。整条响应的缓存键由补全默认值的任务摘要、板文件字节摘要、局部检查频率和采样时窗列表组成。只变更传输 ID 可复用，改变文件内容会重新求解。缓存不保存 `invalid` 行。计数仅指整条响应，统计中的未命中并不等同于完成了全部数值计算。
- 对带采样窗口的请求，另缓存最多 `min(8, cache_size)` 组通过 SI 检查的受扰端波形，键只取任务和板摘要。仅改变查询时刻、端口或预算时可以重用，`engine.waveform_hits` 记录这种复用。整条响应直接命中时不会重复计数。`--cache-size 0` 也关闭这一层。基础 SI 截面和回流中间量的缓存与这两层独立。
- 对有效任务，`evaluation_sha256` 覆盖除 `id` 和摘要字段自身以外的整个结果。用 `pcbphys.contract.digest` 对剩余字典计算即可复查。`provenance` 给出任务和输入板摘要、求解代码摘要与版本信息。修改已返回的字典不会污染缓存。摘要说明内容是否一致，无法证明来源或物理真实性。
- `hardware_validation=not_established` 适用于所有响应。项目不推断厂商未公开的封装或器件寄生。采样示例的 1 MΩ 并联 5 pF 只是指定的小信号端接，不含 ADC 开关采样、保护二极管导通或有源放大器行为。

## 如何核对性能

若只知道远端电容范围，可在筛选阶段用本接口快速试算，随后在相同 SI 任务上运行独立的[连续电容范围检查](caprange.md)。该命令的预算决定覆盖指定的整个电容区间。它的计算成本由[单独计时](../artifacts/stream/caprange-timing.json)记录，不混入 JSONL 的单条延迟。

在[开发环境](release.md)运行 `python -m tools.stream_replay --timing`。它先按两份规范重放九个示例，复核六组模拟端接和电路原始波形，然后分别记录首次评测、整批重复、32 个不同几何和同一条线路的 128 个不同时间窗的耗时。`python -m tools.audit` 复算示例与每个候选的一个实际物理量、128 个窗口的电压及 24 项双网格电路对照，并核对源码、几何、结果摘要、行数、缓存命中和计时统计。

[测试程序](../benchmarks/stream_throughput.py)在同一 Python 进程内，从内存中的 UTF-8 请求字节计到结果编码与逐行刷新，包含需要的任务和板文件读取。排除进程启动、引擎创建和操作系统管道传输。每种工作负载取七轮，用整轮耗时中位数除以行数得到平均每行成本。新几何组还记录逐行耗时。真实服务延迟受板大小、磁盘和并发影响。

- `first_pass` 每轮从空的场缓存和响应缓存开始。九条示例中有一个重复任务、两条拒算，也有可复用的截面。
- `hot` 先预热完全相同的九个请求，再重复七轮。每轮的输出都必须与首轮逐字节一致。
- `distinct` 关闭响应缓存，每轮清空场缓存，交错送入四组各八个新几何。依次改变直流铜条长度、耦合采样线边距、槽偏移、单个地孔位置。所有任务都要求 `ok`。组内可以共用直线背景等中间量，未用文件读写代替几何变化。比较搜索新布局的速度时应使用这组数据。
- `phase` 在同一块采样试样上提交 128 行。中心从 200 ps 到 2740 ps，每次移动 20 ps，半宽 50 ps。每轮首行从空缓存求解，其余 127 行复用波形，整条响应命中为零。该组不代表新几何的求解速度。
