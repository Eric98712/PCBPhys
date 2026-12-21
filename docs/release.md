# 本地交付、复算与检查

## 0.9.0 快速复算

本地标签 `v0.9` 对应 PCBPhys 0.9.0。安装源码后，运行 `python -m pcbphys --version` 应输出 `0.9.0`。KiCad 兼容性和盲测范围见 [M12 验证报告](../OSS_COMPAT_REPORT.md)。

[统一 C++17 内核](native-core.md)可从同一份源码生成静态库和共享库，支持 SI、耦合、采样、负载、眼图、稀疏直流、电源平面、热传导和瞬态计算。首次编译需要 C++17 编译器及 Eigen 3.4 头文件。可先运行 `python tools/build_core.py --fetch-eigen`，再把构建输出的完整路径作为 `--core` 参数传给下方求解入口。省略该参数可复现默认的 Python 数值路径。

复算 [0.7.0 多项物理评测](v0.7.md)时，请在新虚拟环境中从源码或发布包里的 wheel 安装。也可解压后用浏览器打开[同板分析](../artifacts/physics/mixed.html)和[五块试板对照](../artifacts/review/index.html)。两个页面均可离线查看。

~~~sh
python -m pip install .
python -m pcbphys.physics --root examples examples/physics.jsonl
python -m pcbphys.board examples/board/mixed.json -o run/mixed.json --html run/mixed.html --touchstone run/mixed.s2p
python -m pcbphys.eye solve examples/eye/step.eye -o run/eye.json --html run/eye.html
python -m pcbphys.pdn solve examples/pdn/shared.pdn -o run/pdn.json --html run/pdn.html
python -m pcbphys.jlceda solve examples/jlceda/step.jlc -o run/jlc.json --html run/jlc.html
python -m pcbphys.review --root examples --input examples/jlceda/review.jsonl --stats
python tools/review_demo.py --out run/review
~~~

`pcbphys.review` 的七条请求包含跨槽拒算，预期退出 3。最后一条只在指定目录生成离线页、案例摘录和逐行反馈。可加 `--check-with lceda-pro` 重跑已安装的专业版格式检查。示例板的几何、层序和模型范围见[原生工程说明](jlceda.md)。可选的 [C++17 代码](native.md)从源文件单独编译，安装包不自动加载共享库。CMake 可在无 Python 环境生成 `pcbphys_plane` 静态库、`pcbphys_pdn` 共享库和 `pdn_example` 示例，支持固定频率、独立自适应扫频与参数组复算。源码包包含 C 和 C++ 调用测试及[100 个合成算例的对照记录](../artifacts/pdn/adaptive.json)。

[信号通道库](native-si.md)另有独立的 `native/si` 构建目录。CMake 生成 `pcbphys_channel` 静态库、`pcbphys_si` 共享库和 `si_example` 示例。源码包含[逐点对照、回波积分和 ngspice 记录](../artifacts/eye/native.json)。Python wheel 自带统一库和两个独立库的绑定，需在本机单独编译要使用的库。

开发环境用 `python -m pytest -q tests/test_review_demo.py tests/test_eye_native.py` 检查图中读数、板上标记、批处理响应、通道复算和证据摘要。完整质量检查包含 C++ 后端测试，需准备 C++17 编译器。在装有 Playwright 和浏览器的环境，还能运行 `python tools/review_browser_check.py --chrome "C:\Program Files\Google\Chrome\Application\chrome.exe"`。浏览器路径按本机调整。离线检查使用五种窗口宽度，覆盖两种阻抗、九组参数、基准切换和拒算界面。

## 既有求解器与发布包

**[双线耦合实验台](../artifacts/coupling/index.html)** 可切换 195 个几何候选、查看峰值处的相位抵消、比较材料假设并复制当前请求。[使用说明](coupling.md)给出单次求解、常驻评测和改版比较的入口。[独立验证](coupling-validation.md)解释每组证据的覆盖范围。

[多层板实验台](../artifacts/multilayer/index.html)可切换四层、六层试板，查看阻抗与时延、模拟采样、过孔残桩和分层取电。先看[接入说明](multilayer.md)，再按[数值复核](multilayer-validation.md)查适用条件和原始记录。这批试样尚无硬件测量。

[回流探针](../artifacts/loop/index.html)可查看开槽和过孔回流、三维全波差值、门槛敏感性和拒算原因。[局部接口](loop.md)与[全波复核](loop-validation.md)列出完整假设和复算步骤。面向多类候选的[混合评测入口](stream.md)可逐行返回直流、SI、局部回流与换层几何结果。另有[采样窗口](../artifacts/stream/index.html)，可拖动观察时刻并对照无源输入端与 ngspice 的预测。

[信号完整性实验台](../artifacts/si/index.html)。它展示线宽突变、平行串扰、采样端、公开 VNA 对照和 ngspice 电路复核。计算条件、单位、端口次序和适用范围见 [SI 指南](si.md)。

压缩包内的 `README.md` 为入口。解压后直接打开 [artifacts/index.html](../artifacts/index.html)，可以离线比较三种宽度、三种铜厚和八种载流接触方式。支持的五种接触还显示[高阶自适应区间](adaptive.md)和 6 µV 预算判断。另一个 [shared-return.html](../artifacts/shared-return.html) 用滑块展示两路电流的连续叠加。浏览器仅需本地文件权限。保持目录结构才能跟随相对链接。

## 安装

从 GitHub 克隆的源码和 GitHub 自动生成的源码压缩包不含预编译安装包。下方示例从当前源码安装 0.9.0，要求 Python 3.11 或更高版本。已有本地构建的 wheel 时，可将安装命令改为 `& $py -m pip install .\dist\pcbphys-0.9.0-py3-none-any.whl`。复核旧版时可从[发布页](https://github.com/Eric98712/PCBPhys/releases)获取 `PCBPhys-0.7.0.zip`。

PowerShell 从解压后的根目录执行。推荐单独的 64 位 Python 3.13 环境。wheel 内含主求解包，不含依赖、示例和外部场求解软件。首次安装依赖需要联网或使用本地缓存。

~~~powershell
python -m venv .venv-run
$py = ".\.venv-run\Scripts\python.exe"
& $py -m pip install .
& $py -m pip check
& $py -m pcbphys --version
& $py -m pcbphys coupling examples/coupling/partial-4.json -o run/staggered.json --touchstone run/staggered.s4p
& $py -I -m pcbphys.stream --root examples --input examples/coupling/tasks.jsonl --stats
# 这批有 8 条出值、2 条弃权，预期退出码为 3。
& $py -I -m pcbphys.stream --input artifacts/coupling/native-tasks.jsonl --stats
& $py -I -m pcbphys.feedback examples/coupling/partial-4.json examples/coupling/partial-4-wide.json --metric next --add-film 0.015 3.4 "Assumed 15 um"
& $py -I -m pcbphys.feedback.stream examples/coupling/contiguous.json --load examples/coupling/loads/band.load --input examples/coupling/candidates/sections.jsonl --stats
# 这里固定基准与负载，依次比较三个改版。两次有方向，一次随负载反转，预期退出码为 3。
& $py -I -m pcbphys.loads examples/coupling/partial-4.json --stream --candidate examples/coupling/partial-4-wide.json --input examples/coupling/loads/requests.jsonl --stats
# 这里固定两版几何，四次更换端接条件。三次出值，一次拒算，预期退出码为 3。
& $py -I -m pcbphys.s4p artifacts/coupling/partial-4.json artifacts/coupling/partial-4-wide.json artifacts/coupling/reference/spacing.capture --metric next
& $py -m pcbphys stackup examples/multilayer/boards/buried-6.kicad_pcb -o run/stackup.json
& $py -m pcbphys si examples/multilayer/buried-4.json --touchstone run/4L.s4p -o run/4L.json
& $py -m pcbphys transition examples/multilayer/transition-hop-6.json -o run/hop.json
& $py -I -m pcbphys.stream --input artifacts/multilayer/native-tasks.jsonl --stats
& $py -I -m pcbphys.stream --root examples/multilayer --input examples/multilayer/evaluations.jsonl --stats
# 这批有 11 条出值、4 条弃权，预期退出码为 3。
& $py -m pcbphys solve examples/return_coupon/return_coupon.json -o run/return-c0.json
& $py -m pcbphys si examples/si/pair.json -o run/pair.json --touchstone run/pair.s4p
& $py -m pcbphys loop examples/loop/slot.json --fields -o run/slot.json
& $py -I tools/loop_report.py run/slot.json -o run/slot.html
& $py -m pcbphys loop-compare examples/loop/via-near.json examples/loop/via-double.json examples/loop/via-add.json
& $py -I -m pcbphys.stream --root examples --input examples/sampling-windows.jsonl --stats
& $py -I -m pcbphys.caprange examples/si/near100-pair.range -o run/near100.json
& $py -I -m pcbphys.stream --root examples --input examples/evaluations.jsonl --stats
# 这批示例预期返回 3，其中两条按模型限制拒算。
& $py -I -X utf8 tools/smoke.py
~~~

**Windows 下传递含中文的结果。** 保存单个任务时推荐使用 `-o`，写出的 JSON 为 UTF-8。若外部程序直接捕获 `python -m pcbphys` 的标准输出，请显式指定 UTF-8，例如 `python -I -X utf8 -m pcbphys loop examples/loop/slot.json --fields`，接收端也要按 UTF-8 严格解码。`-I` 会忽略 `PYTHONUTF8` 和 `PYTHONIOENCODING` 环境变量，其他脚本重定向时 Python 可能使用系统代码页。遇到解码错误时保留原始字节并检查两端设置，用替换字符继续解析会改变名称和结果摘要。常驻 `pcbphys.stream` 的 JSONL 数据流直接使用 UTF-8 字节。

[独立安装检查记录](../artifacts/installed.json)列出实际测试的库版本和命令退出码。`tools/smoke.py` 只使用标准库启动已安装的入口，另选临时工作目录，移除 `PYTHONPATH`，同时检查文件依赖、批量加载、范围评测、薄壳、比较器、空白测量表以及故意失败的任务。测试用的表格只在临时目录存在。它不会向外提交文件，也不会伪造测量读数。

[复杂工程的窗口提取](native-windows.md)还需解压包内的两个辅助脚本和可导入 `pcbnew`、`wx` 的 KiCad 10.0 Python。安装 wheel 后即可复算 22 条 SI 局部任务和 7 条耦合任务，无需安装 KiCad。两组窗口可能覆盖同一块铜。示例工程的原板和临时几何不随包分发。

## 复现示例和验收

另建开发环境并安装可编辑源码。NumPy、SciPy、GEOS 等版本和线性代数线程设置可能影响末位数字，完整计算报告的 SHA-256 会随版本改变。这不影响原包内文件的字节校验。当前验收的版本组合见[质量记录](../artifacts/quality.json)和各报告的 `provenance`。如果需要严格复刻同一环境，参见[本机参考版本](reference-versions.txt)。这些版本对应 Windows、Python 3.13.9，其他平台可直接按 `pyproject.toml` 解析依赖。

~~~powershell
python -m venv .venv
$dev = ".\.venv\Scripts\python.exe"
& $dev -m pip install -e ".[dev,si-reference]"
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
& $dev -m pcbphys schema -o docs/dc.schema.json
& $dev -m pcbphys schema --result -o docs/dc.result.schema.json
& $dev -m pcbphys schema --range -o docs/dc.range.schema.json
& $dev -m pcbphys schema --resistance -o docs/dc.resistance.schema.json
& $dev -m tools.replay --benchmarks
& $dev -m tools.si_replay --references
& $dev -m tools.loop_replay --references --timing
& $dev -m tools.stream_replay --timing
& $dev -m tools.multilayer_replay --references --timing
& $dev -m tools.coupling_replay --references --feedback --timing --fullwave --multiport
& $dev -m tools.loads_replay --timing --multiport
& $dev -m tools.candidate_replay --timing
& $dev -m tools.coupling_view
& $dev tools/build_core.py --fetch-eigen
$env:PCBPHYS_TEST_CORE = (Resolve-Path build/core/pcbphys_core.dll).Path
& $dev -m benchmarks.core_native --library $env:PCBPHYS_TEST_CORE --trials 31 --out run/core/signal.json
& $dev -m benchmarks.field_native --library $env:PCBPHYS_TEST_CORE --trials 15 --out run/core/field.json
& $dev -m benchmarks.load_native --library $env:PCBPHYS_TEST_CORE --trials 31 --out run/core/loads.json
& $dev -m benchmarks.dc_native --library $env:PCBPHYS_TEST_CORE --trials 9 --out run/core/dc.json
# 若仅核对归档证据，可跳过重新仿真。下列外部工具路径按本机安装位置调整。
$spice = "D:\eda\bin\ngspice.dll"
$ki = "D:\eda\bin\kicad-cli.exe"
& $dev -m tools.physics_replay --core $env:PCBPHYS_TEST_CORE --ngspice $spice
& $dev -m tools.quality --kicad-cli $ki -o artifacts/quality.json
& $dev -m tools.audit -o artifacts/checks.json
~~~

- `tools.replay` 重新生成示例与示例对比。带 `--benchmarks` 会重建性能、工艺、公开低频数据、独立解析对照与 C0 总览。外部软件已经保存的对照记录、早期半板复算和 `validation` 历史记录独立保留。
- `tools.si_replay --references` 重新计算 SI 任务、配对与批量结果、四份 SI Schema、独立参考、Touchstone 回读、VNA 对照和计时，最后生成 SI 离线交互页。在装有 Playwright 的环境中运行 `python tools/si_browser_check.py --chrome "C:\Program Files\Google\Chrome\Application\chrome.exe" --screenshots` 检查五种屏幕宽度、交互读数和本地链接。
- 本地装有 ngspice 时可执行 `python -m tools.si_replay --references --ngspice-library "D:\eda\bin\ngspice.dll"` 同步更新 [18 份 LC 网表](../artifacts/si/spice/)和[电路复核波形](../artifacts/si/reference/ngspice.json)。库路径按本机安装位置调整。若 SI 报告摘要变化而未重跑 ngspice，页面隐藏电路复核，发布审计会提示证据过期。仅审核原包无需安装该库。
- `tools.loop_replay --references --timing` 重建局部任务、场变量、比较、批量和独立参考。直接读取随包的 openEMS XML 与 46 份原始探针记录（含 2 份延长时窗复核），重新生成双端口文件、公开 VNA 留出检验、112 组几何扫描、对照表与离线实验页。复查时可运行 `python tools/loop_browser_check.py --chrome "C:\Program Files\Google\Chrome\Application\chrome.exe" --screenshots`。重跑完整三维时间步进另见[验证记录](loop-validation.md)。
- `tools.stream_replay --timing` 重建两份混合评测 Schema、九行示例、六组采样任务的 24 个预设窗、交互页和[计时报告](../artifacts/stream/timing.json)。计时分开列出不同几何、重复响应和同一板的不同采样时刻。为比较机器性能，尽量避免与全波求解同时运行。采样电路的 12 份原生电压记录默认从压缩包读取，重新运行 ngspice 的方法见[电路验证](sampling.md)。在 Playwright 环境用 `python tools/sampling_browser_check.py --chrome "C:\Program Files\Google\Chrome\Application\chrome.exe" --screenshots` 检查读数与离线链接。
- `tools.multilayer_replay --references --timing` 重算多层板的 28 个任务、两组输入电容区间、两份叠层、五个四端口文件、跨板比较、混合调用和计时。它复算独立静电场、无端口麦克斯韦本征模、示例工程的截面敏感性，读取随包的 ngspice 和 openEMS 原始记录。`--timing` 只重算受控小板计时。另五块完整工程的原生读取和批量计时需用[可选 KiCad 入口](native-windows.md)复跑。带 `--kicad-cli` 时在副本上另做重铺铜、保存和重算。用 `python tools/multilayer_browser_check.py --chrome "C:\Program Files\Google\Chrome\Application\chrome.exe" --screenshots` 检查五种屏宽。输入或求解器版本变化时，先按[多层板验证](multilayer-validation.md)更新依赖的原始记录。
- `tools.coupling_replay` 重算双线任务、阻焊情景、四端口文件、195 个布局、比较器反例和计时，并重放随附的独立有限元、ngspice 和 24 份 openEMS 记录。`--fullwave` 重放其中 6 份端口 1 激励，`--multiport` 用全部波形恢复复数四端口。这两项都不启动三维求解。若需重新计算场和电路，按[双线耦合复算步骤](coupling-validation.md)执行。`tools.coupling_view` 生成离线页。用 `python tools/coupling_browser_check.py --chrome "C:\Program Files\Google\Chrome\Application\chrome.exe" --screenshots` 在五种屏宽核对读数、复制请求、键盘操作和离线链接。
- `tools.loads_replay --timing --multiport` 重建[未知端接评测](loads.md)及单次和逐行接口的四份规范。重放 80 个带负载网表的电压，复算二次有限元截面的四端子边界方程、同负载上限、三维端口加载以及常驻进程的本地往返计时。先生成四端口文件，再生成负载对照，最后运行 `tools.coupling_view`。附加的 36 组固定端接在 141 个频点上核对方向。重算 1121 个频点时直接重新变换原始时域波形。两次计算共用三维数据。
- `tools.candidate_replay --timing` 重建[改线比较](candidates.md)的两份规范和五组逐行示例，实测每次改变几何的本机往返时间。五组计时均在独立进程中进行。只返回基准不适用的请求单列。
- `tools.coupling_replay --multiport` 在三维重放后另用[通用四端口核对入口](s4p.md)重新读两份细网格文件，生成 `spacing.capture`、近端和远端比较报告、两份规范。随包使用的是数值仿真，实测文件和误差须自行采集。
- `tools.physics_replay` 用同一个共享库复算[同板、热、平面与瞬态样例](../artifacts/physics/reference.json)，核对公开实测留出组、ngspice 地弹、网格细化、独立谱解与复场，更新 `artifacts/physics/` 下的六份文件。该步骤需要开发环境、scikit-rf 和 ngspice 共享库。在独立副本中运行，并在审计前把四份原生记录同步到该副本的 `artifacts/core/`。仅核对原有记录时可直接执行 `python -m tools.audit`。
- 四组统一库对照按上方顺序单独计时，要求输出到新文件。`tools.audit` 可在未装共享库的机器上核验已有记录，检查源码、同一库文件摘要、输入、判定和原始时长。上例将本机速度写入 `run/core/`，保留随包记录。更改求解代码后需先更新默认报告、独立参考与原生计时。制作开发包时核对四份结果后，将它们一起放入暂存目录的 `artifacts/core/`，再运行质量检查和审计。
- `tools.quality` 运行测试、格式检查和安装依赖检查。可增加 `--kicad-cli "D:\eda\bin\kicad-cli.exe"` 参数，在临时副本调用本机 KiCad 对所有示例板执行原生 DRC。无该参数时 `kicad_drc` 为空，不能声称本次执行了原生检查。
- `tools.audit` 核对直流与 SI 各四份 Schema、局部回流五份 Schema、测前封存规范、两份混合评测、两份电容区间和两份换层 Schema、任务和板文件摘要、各报告版本、守恒与批量结果、比较判定、基准数值、混合示例、32 个不同几何的物理读数、128 个采样时刻与 ngspice 对照、历史 DRC 文件和本地链接。此步骤需要开发环境的 scikit-rf 和 scikit-fem，不会自动启动外部场解软件。如果新版本或本机环境改变了 C0 主报告字节，需先按[独立三维复算说明](c0-solid.md)在单独环境更新配对报告，再运行核验。仅核对交付包本身时直接运行 `tools.audit`，无需改写已有结果。
- 需要验证交互界面时，在另一个装有 Playwright 的 Python 环境运行 `python tools/browser_check.py --chrome "C:\Program Files\Google\Chrome\Application\chrome.exe" --screenshots`。也可省略 `--chrome` 使用已配置的 Chromium。测试比对四种注流下的 288 组读数、区间、极性、预算和加密结果，另核对 180 项高阶计算和 108 项未支持状态，检查静态链接、不同屏宽、近抵消、脚本错误与外部请求。`--screenshots` 会更新随附预览。
- 两种三维复算独立运行。原板主解变动后，按[线性单元说明](c0-solid.md)更新配对摘要。若改动 C0 板、任务或三维脚本，还需按[二次单元说明](c0-quadratic.md)独立复算。两种计算结束后执行 `python -m tools.overview` 刷新离线页，再执行 `python -m tools.audit`。

### 远端电容不确定时

[交互图](../artifacts/stream/caprange.html)将固定三点与连续范围的最坏情况放在一起。运行 `python -m tools.stream_replay --timing` 会一并更新[区间检查](caprange.md)的两份 Schema、两份任务报告、直接频域求和、十个电路工况的原始记录重放、页面和单独计时。只更新这部分时用 `python -m tools.caprange_replay --timing`。采样页浏览器验收也覆盖这里的读数与键盘操作。主审计会重算两份区间结果及对照数据。

## 生成或校验交付包

在独立工作副本和安装环境中构建。设置 `PCBPHYS_TEST_CORE` 为本次共享库的绝对路径，质量、安装、四份核心计时及物理对照记录应使用同一份二进制。交付包包含 C++17 源码和 Python 绑定，编译器、第三方头文件与本机动态库需另行准备。

下例沿用前文开发环境 `$dev` 和安装环境 `$py`。准备好运行依赖后，用 `SOURCE_DATE_EPOCH` 固定 wheel 内部的时间戳。构建新版本前先更新版本和证据文件，在独立目录中操作以保留已发布归档。

~~~powershell
$env:SOURCE_DATE_EPOCH = "1797552000"
& $dev -m build --wheel --no-isolation
& $py -m pip install --force-reinstall --no-deps .\dist\pcbphys-0.9.0-py3-none-any.whl
& $py -I -X utf8 tools/smoke.py --core $env:PCBPHYS_TEST_CORE -o artifacts/installed.json
& $dev -m tools.release
& $dev tools/release.py --check .\PCBPhys-0.9.0.zip
Get-FileHash .\PCBPhys-0.9.0.zip, .\dist\pcbphys-0.9.0-py3-none-any.whl -Algorithm SHA256
~~~

对下载的包，可先将 `Get-FileHash` 输出与外部 `.zip.sha256` 比较。解压后也可将上面 `--check` 的路径改成原压缩包地址，逐项核验内部 `SHA256SUMS`。校验代码只需 Python 3.11 或更高版本。哈希用于完整性检查。发布者身份需要另行独立验证。

打包程序收集约定目录内的项目文件和明确列出的结果，包括示例 KiCad 库、测试、验证数据、[GPL 第 3 版](../LICENSE)和 [mTRL 原始许可](../validation/measurements/mtrl/LICENSE)。正式版本从干净的 Git 工作副本构建。个人工程、私有实测数据和外部报告应存放在工作副本之外，或放在被忽略的 `run/` 下。第三方资料的来源和使用条件见[数据与许可](../THIRD_PARTY.md)。
