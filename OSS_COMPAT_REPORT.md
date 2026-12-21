# M12｜真实开源 KiCad 多层板兼容性加固与独立盲测

2026-12-21（UTC+8） · Windows · M12 验证基于 `phase2-base` @ `2c6f62c` 的工作副本

**v0.9 发布核验**　盲测结束后将包版本升至 `0.9.0`，新增项目配置、导入版本和命令行输出的一致性测试。`python -m pcbphys --version` 输出 `0.9.0`。`test_version.py`、`test_oss_hardening.py` 与 `test_board_components.py` 共 107 项通过。下文保留升版前的冻结指纹与首次实测结果，求解逻辑未变。

**Dev 7 板全部读入，119 项中可用结果从 11 增至 31。Holdout 8 板中 7 板完成全流程，63 项中只有 1 项部分可用。** 两组共 15 个不同的原板文件，分别跑了默认 Python 和已有 DLL。30 次子进程均正常退出、无超时。盲测有 1 板在两个 API 阶段抛出异常，两轮一致。按“所有板都能返回结构化结果”的标准，本轮尚未通过。

可用分析按 `ok + partial` 统计。两组都没有 `ok` 分析，所有已返回的分析结论均为 `inconclusive`。本轮验证了文件兼容性、拓扑覆盖与接口稳定性，未做独立 DRC、实测校准或硬件签核。文末保留 M11 原始基线与当时的全量测试记录。

## 1. Dev 集｜相同 7 板、相同 119 个分析对象

两轮均通过 7/7 份草稿 schema 校验。前后逐板核对分析 ID、目标网及差分次序，68 项差分和 51 项单端均未换样，另有 44 项暂缓。每块板至少一项可用的比例从 3/7 增至 6/7。表中箭头为 M11 → M12，单个数字表示前后相同。时间为 M12 默认轮 / DLL 轮的单板墙钟秒数。

| 板 | 空任务读板 | 项数 | 可用 | abstain | M12 可用差分 / 单端 | 秒 |
|---|---|---:|---:|---:|---:|---:|
| RP2040 Stamp | partial → ok | 4 | 0 | 4 | 0 / 0 | 3.14 / 2.78 |
| One-Air-Max | ok | 8 | 2 → 3 | 6 → 5 | 1 / 2 | 7.90 / 8.20 |
| Tiny Tapeout Demo | ok | 9 | 6 | 3 | 0 / 6 | 24.17 / 25.06 |
| Glasgow revC3 | partial → ok | 14 | 0 → 5 | 14 → 9 | 5 / 0 | 15.68 / 14.57 |
| HDMI–MIPI Bridge | ok | 20 | 0 → 2 | 20 → 18 | 2 / 0 | 24.63 / 22.93 |
| CM5 Minima 3 | ok | 32 | 3 → 9 | 29 → 23 | 6 / 3 | 50.92 / 50.67 |
| Cynthion | ok | 32 | 0 → 6 | 32 → 26 | 2 / 4 | 39.34 / 35.09 |
| **合计** | **ok 5 → 7** | **119** | **11 → 31** | **108 → 88** | **16 / 15** | **165.78 / 159.29** |

- **拒算减少 20 项，相对下降 18.52%**。拒算率从 90.76% 降至 73.95%，下降 16.81 个百分点。11 个原有 `partial` 全部保留，20 个 `abstain` 转为 `partial`，88 个仍拒算。未得到路线明细的项数从 72 降至 18。
- **差分可用 0 → 16，单端可用 11 → 15**。16 项差分有长度和时延偏斜，差分阻抗窗口仍为 0。单端仍只有 3 项得到合计 4 个直线截面窗口。其他部分证据来自局部串扰、换层等检查。不同轮次存在并行工作负载，耗时只用于记录运行规模。
- Stamp 的旧板框可闭合，返回 316 个端子，4 项仍被 `board_edge` 拦截。Glasgow 返回 1,130 个端子，原先因零长线段阻塞的 14 项中 5 项获得部分结果。全组端子清单从 3,896 增至 5,342。

### 无源器件与候选电源岛

C / R / U 分别为已解析电容、已解析电阻、未解析候选。电源岛按草稿的相邻电源与回流层投影重叠区计，去耦按草稿候选计。未施加电流或自动发起 PDN 数值求解。0 岛可能来自缺少可用的保存填充、几何或堆叠受限。

| 板 | M11 C / R / U | M12 C / R / U | 已解析合计 | 电源岛 | 去耦候选 |
|---|---:|---:|---:|---:|---:|
| RP2040 Stamp | 14 / 8 / 0 | 14 / 8 / 0 | 22 | 0 → 14 | 9 |
| One-Air-Max | 57 / 64 / 28 | 69 / 64 / 14 | 121 → 133 | 41 | 29 → 31 |
| Tiny Tapeout Demo | 48 / 46 / 3 | 48 / 46 / 3 | 94 | 0 | 43 |
| Glasgow revC3 | 4 / 55 / 105 | 91 / 55 / 18 | 59 → 146 | 0 → 15 | 0 → 53 |
| HDMI–MIPI Bridge | 0 / 0 / 80 | 54 / 26 / 0 | 0 → 80 | 50 | 0 → 22 |
| CM5 Minima 3 | 17 / 19 / 4 | 18 / 19 / 2 | 36 → 37 | 64 | 16 → 17 |
| Cynthion | 77 / 100 / 33 | 77 / 116 / 17 | 177 → 193 | 0 → 60 | 53 |
| **合计** | **217 / 292 / 253** | **371 / 334 / 54** | **509 → 705** | **155 → 244** | **150 → 228** |

移除 3 个连接器误候选后，候选总数从 762 降至 759，解析数净增 196。未解析的 54 个候选中，29 个端子数量或唯一性不符、28 个封装未识别、15 个 DNP、8 个标称值无效，原因可重叠。新增 89 个岛分别来自 Stamp 14、Glasgow 15、Cynthion 60。

### 五项机制的复核

1. **禁铺区边界**。只对保存填充与禁铺区的正面积交叠做 0.001 mm 内缩复核。内缩后仍相交、整个禁区内缩消失或填充完全落在禁区内时继续拒算。原始金属不裁切。走线、过孔、焊盘继续检查原始禁布范围。HDMI–MIPI 和 Cynthion 两处纳米贴边保存在 `geometry_notes`，原先受阻的 42 项中 8 项变为部分可用、34 项仍受其他条件限制。Glasgow 另有两处 `+3V3` 禁布区冲突继续留在 `net_exclusions`，未作为这批走线请求的拒算项。
2. **同网短段**。在中心线求交、分支和过孔分层后，只沿同层、同宽、原始端点精确相接的无分支短链核对重复接触，长度受相接铜半径之和限制。回折、异网、真实 T 接和重叠仍受检。只有唯一端点引入的连续焊盘内分段可合并接入。探针沿等宽共线直臂取样，保留实际落点的 CAD ID，遇到转弯、变宽、分支或接入点停止，显式偏移不钳位。
3. **零长线段**。确认整个圆形线帽都位于同层同网焊盘或过孔落铜范围内，才记录 `redundant_track` 并忽略。无法确认的零长记录按 `invalid_track` 限制所属网络，保留局部包围盒用于异网碰撞检测。Glasgow 的记录被同网焊盘完整覆盖。
4. **旧圆弧**。旧绘图弧的 `start` 是圆心，`end` 是首点。按板坐标 Y 向下、正角顺时针旋转半角与全角，得到中点和终点，共用三点弧校验、弧长与 0.0001 mm 弦高限制。拒绝混合编码和退化扫角。
5. **元件与铜文字**。支持 RKM 电容、耐压及精度尾缀、带类型和封装的工程标签，校验类型与已知封装的一致性。DNP、多脚阵列及歧义单位继续保留诊断。字面量 ASCII 笔画文字按锚点、尺寸、行列数、笔宽、对齐和旋转取局部外包框，只作障碍。变量、未知字体、反白或尺寸不明时仍保守处理。Cynthion 的 6 个数字各占约 1.58 × 1.26 mm 的局部框，另有 8 条铺铜复核提示保留。

**固定样本核对拓扑**。沿用 M11 已拒算的原始分析 ID，不因状态变好而剔除样本。276 对 `side_contact` 还剩 90 对，其中有直接短连接的 219 对还剩 54 对。新增获得路线明细的其他板又报告 22 对，M12 全部拒算项共 112 对。单看原三板全部分析，`side_contact` 涉及项数 34 → 14，`off_centre_contact` 37 → 17，`ambiguous_pad_tap` 33 → 19，`probe_outside_arm` 37 → 37。合成板验证了共线延伸的正例，原三板仍有相同数量的分析至少一处探针空间不足。

**M12 Dev 拒算分布**。88 项中按每项每码一次计数，前五为 `ambiguous_pairing` 38、`nearby_copper` 32、`off_centre_contact` 31、`reference_margin` 31、`reference_obstructed` 31。另有 `probe_outside_arm` 27、`side_contact` 23、`uncertain_arc_contact` 8。此前整网受阻的路线进入了局部检查，两轮统计的受检集合有变化。每项可同时有多个原因。

## 2. Holdout 集｜冻结后首次运行的 8 块独立板

在下载盲测 PCB 前，先完成 Dev 两轮并固定源码、测试和[选板清单](run/oss_compat/holdout/choices.json)。8 个不同上游作者或组织，5 块 4 层、3 块 6 层。按项目用途、授权、主板版本和原文件铜层表选取，核对上游 Git 对象与 SHA-256。没有因异常、版本或分析可用率替换任何一板。Hub 的 README 写 4 层，所选提交的 PCB 层表及 stackup 均为 6 层，按原板计。

| 键 | 固定提交原板 | 作者 / 组织 | 铜层 | 文件版本 | 许可 |
|---|---|---|---:|---:|---|
| motor | [RoboMotor DJI M3508](https://github.com/baoqi-zhong/RoboMotor/blob/46ce39f9309144cc8188189de3c590481ae94a43/Hardware/RoboMotor-DJI-M3508/RoboMotor-DJI-M3508.kicad_pcb) | baoqi-zhong | 6 | 20240108 | [MIT](https://github.com/baoqi-zhong/RoboMotor/blob/46ce39f9309144cc8188189de3c590481ae94a43/LICENSE) |
| radio | [OpenRX Lite](https://github.com/OpenDrone-hw/OpenRX-Lite/blob/497aabf0f1546f13818211330a9892304aa45db5/hardware/OpenRX-Lite.kicad_pcb) | OpenDrone-hw | 6 | 20260206 | [CERN-OHL-S-2.0](https://github.com/OpenDrone-hw/OpenRX-Lite/blob/497aabf0f1546f13818211330a9892304aa45db5/LICENSE) |
| audio | [STM32 音频频谱仪](https://github.com/OscarBazylewich/STM32_Audio_Spectrum_Analyzer_CustomPCB/blob/0e289058f8a6233c2692001453be4c4d91510c35/STM32L4Q5CGT-AudioSpectrumAnalyzer.kicad_pcb) | OscarBazylewich | 4 | 20260206 | [GPL-3.0](https://github.com/OscarBazylewich/STM32_Audio_Spectrum_Analyzer_CustomPCB/blob/0e289058f8a6233c2692001453be4c4d91510c35/LICENSE) |
| fpga | [pico-ice Rev3](https://github.com/tinyvision-ai-inc/pico-ice/blob/00e13360969d01fbb9663e4ea17f723c1a8e8400/Board/Rev3/pico-ice.kicad_pcb) | tinyvision-ai-inc | 4 | 20240108 | [MIT](https://github.com/tinyvision-ai-inc/pico-ice/blob/00e13360969d01fbb9663e4ea17f723c1a8e8400/LICENSE) |
| hub | [Isolated USB Hub](https://github.com/American-Embedded/Isolated_USB_Hub/blob/504369c26381e4aa748165e30e7ff1625f05cd77/hardware/Isolated_USB_Hub.kicad_pcb) | American-Embedded | 6 | 20260901 | [CERN-OHL-P-2.0](https://github.com/American-Embedded/Isolated_USB_Hub/blob/504369c26381e4aa748165e30e7ff1625f05cd77/LICENSE) |
| sensor | [nRF54 BLE Sensor](https://github.com/Kubranur-code/nrf54-ble-sensor/blob/9bf8cec88c3b44e0ebd4fcc14e1ae08b27a5f3d2/nrf54-ble-sensor.kicad_pcb) | Kubranur-code | 4 | 20241229 | [CERN-OHL-S-2.0](https://github.com/Kubranur-code/nrf54-ble-sensor/blob/9bf8cec88c3b44e0ebd4fcc14e1ae08b27a5f3d2/LICENSE) |
| modem | [Koppar LTE Modem](https://github.com/Koppar-AI/koppar-lte-modem/blob/112cc3e7b8e837dd3ebaec7917814ccd45ad42df/board/koppar-lte-modem.kicad_pcb) | Koppar-AI | 4 | 20260206 | [CERN-OHL-P-2.0](https://github.com/Koppar-AI/koppar-lte-modem/blob/112cc3e7b8e837dd3ebaec7917814ccd45ad42df/LICENSE) |
| foc | [Thruster Controller V2](https://github.com/mark-belbin/motor-controller/blob/f2d5679f1a071e67b399c5067814610af8afba9b/hardware/Thruster_Controller_V2/Thruster_Controller_V2.kicad_pcb) | mark-belbin | 4 | 20171130 | [GPL-3.0](https://github.com/mark-belbin/motor-controller/blob/f2d5679f1a071e67b399c5067814610af8afba9b/LICENSE) |

### 原样运行结果

**0 次进程崩溃，0 次超时，1 板 API 异常**。默认轮和 DLL 轮各自独立得到相同结论。下表和拒算计数只算默认轮一次。空任务读板 `ok` 表示几何与端子清单已返回，层叠另列。破折号表示该阶段未完成或字段不可用。

| 键 | 读板 | 可用层叠 | 端子 | C / R / U | 岛 / 去耦 | 差分 / 单端 | 可用 | 拒算 | 默认 / DLL 秒 |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| motor | ok | 有 | 296 | 40 / 31 / 0 | 16 / 28 | 0 / 3 | 0 | 3 | 3.73 / 3.48 |
| radio | partial | — | — | 3 / 0 / 26 | 0 / 3 | 1 / 3 | 0 | 4 | 1.74 / 1.49 |
| audio | partial | — | — | 13 / 3 / 1 | 0 / 6 | 1 / 3 | 0 | 4 | 2.01 / 1.65 |
| fpga | ok | 有 | 423 | 35 / 23 / 3 | 17 / 27 | 2 / 4 | 1 | 5 | 28.82 / 28.40 |
| hub | partial | — | — | 0 / 0 / 93 | 0 / 0 | 11 / 21 | 0 | 32 | 3.91 / 3.82 |
| sensor | ok | 不符 | 147 | 12 / 5 / 6 | 0 / 8 | 0 / 1 | 0 | 1 | 2.39 / 1.75 |
| modem | ok | 不符 | 491 | 42 / 26 / 6 | 0 / 37 | 4 / 9 | 0 | 13 | 4.26 / 4.20 |
| foc | 异常 | — | — | — | — | — | — | — | 1.51 / 1.35 |
| **合计** | **4 ok、3 partial、1 异常** | **2** | **1,357** | **145 / 88 / 135** | **33 / 109** | **19 / 44** | **1** | **62** | **48.38 / 46.14** |

- **流程通过率 7/8（87.5%）**。7 份成功生成的草稿全部通过 schema 且未经编辑直接求解。4/8 板返回几何和端子，2/8 同时返回可用层叠。6 块板所有分析均拒算。旧版 FOC 板未生成草稿，计入板级失败，未虚构分析项。
- **至少一项可用 1/8（12.5%），分析可用率 1/63（1.59%）**。0 ok、1 partial、62 abstain。19 项差分中仅 pico-ice 的 `route_2` 给出长度/时延偏斜，`windows_ok=0`，44 项单端均拒算。另有 20 项因缺走线、4 项因数量上限暂缓，未纳入 63 项。
- **盲测没有复现 Dev 的覆盖水平**。57 项在返回路线明细前受阻，另外 5 项有明细但仍拒算。Hub 一板占全部 63 项中的 32 项，逐板通过率和逐项通过率应同时阅读。样本不足以外推所有开源 KiCad 工程。

### 盲测阻塞分布与原板证据

以下前五行是互斥的拒算分组，合计 62 项。最后一行为上游读取异常，单独计数。行号均指向上表固定版本，未更改文件、补填层叠或改写任务。

| 阶段或主因 | 受影响板 | 项数 | 证据与保守边界 |
|---|---|---:|---|
| `model_or_input_error` | hub、radio | 36 | Hub 32 项，原板 212–219 行封装用 `transform/translate/rotate/scale`，读取器要求 `at`。OpenRX 4 项，9778–9788 行板框为带 0.45 mm 圆角的 `gr_rect`。 |
| `stackup_thickness` | modem、sensor | 14 | LTE 13 项，名义厚度 1.6000 mm，铜和介质合计 1.5642 mm，加双面阻焊为 1.5842 mm。BLE 1 项，三值为 1.6062、1.5182、1.5382 mm。最小差异 15.8、68 µm 均超过原 1 µm 校验限。 |
| `unsupported_pad` | audio | 4 | 9882 行起的麦克风自定义焊盘用 `gr_circle (width 0.3) (fill no)` 表达环形笔画。不能把中空笔画按实心圆求解。 |
| `ambiguous_zone` | motor | 3 | 39302 行起的地网泪滴区设计轮廓自交。原文件有保存填充，仍保留歧义区域与网络限制。 |
| 有走线明细，局部条件不满足 | fpga | 5 | `nearby_copper`、`reference_margin`、`reference_obstructed` 各 4 项，`missing_reference` 与 `unsupported_net_tie` 各 3 项，另见偏心、侧接、探针不足、重叠和分支，计数可重叠。 |
| API `ValueError` | foc | — | KiCad 5.1.9 板第 100 行 `(net 1 +BATT)`，未加引号的网名被读作 Symbol，在 `kicad._Nets` 失败。每轮空任务读板和 `draft_task` 各抛一次，未进入草稿求解。见[默认异常堆栈](run/oss_compat/holdout/python-60s/foc.json)及 [DLL 堆栈](run/oss_compat/holdout/native-60s/foc.json)。 |

后续优先独立测试旧网名及 `module` 格式、封装仿射变换与圆角板框。厚度不符需要追溯原厂叠层，泪滴自交与空心自定义焊盘需进一步确认几何模型。本次盲测后未调整源码、测试或重新选样。

## 3. 验证范围与复现

- [新增 62 项合成测试](tests/test_oss_hardening.py)全部通过。同步更新了 [2 条旧格式预期](tests/test_board_components.py)。使用现有 DLL，对文件名包含 board、route、plane、kicad 以及新增文件运行 pytest，[670 passed，0 failed，0 skipped，79.73 秒](run/oss_compat/m12_tests.log)。本轮未运行全仓测试，M11 的旧证据指纹失败未在本轮处理。
- [冻结清单](run/oss_compat/m12_freeze.json)覆盖 328 个源码与测试 Python 文件。Dev 与 Holdout 返回的 `code_sha256` 均为 `f1846e738e7dbd2b13cb5b875fd18c4211c2fdee62c2ff8af431912c18a69949`。运行前后 [636 个历史 artifacts、7 份 Dev 原板、已有 DLL](run/oss_compat/verification_m12.log) 的路径、修改时间和 SHA-256 一致。8 份新板的 Git 对象、内容、铜层数和修改时间已核对。未提交 Git。
- 每板独立进程限时 60 秒，先将含 `"analyses": {}` 的完整读板请求传给 `board.solve(request)`，随后执行 `board.draft_task(path)`、请求 schema 校验和 `board.solve(job)`。默认与 DLL 的 discovery、草稿、逐项状态、原因集合及判定相同，异常阶段和类型相同。未对所有数值字段逐位比较。
- [Dev 来源](run/oss_compat/sources.json)和 [Holdout 来源](run/oss_compat/holdout/sources.json)包含固定提交、下载链接、许可与哈希。结果目录为 [Dev Python](run/oss_compat/python-60s/)、[Dev DLL](run/oss_compat/native-60s/)、[Holdout Python](run/oss_compat/holdout/python-60s/)、[Holdout DLL](run/oss_compat/holdout/native-60s/)。[逐板逐项对照及全部拒算代码](run/oss_compat/comparison_m12.json)保留前后与盲测分组。压测脚本、下载板和运行日志仅位于本机 Git 忽略的 `run/oss_compat/`。

以下为升版前的 M12 实验命令，依赖本机保留的原板、脚本和冻结清单。盲测与核验脚本要求源码和测试与冻结清单完全一致，升版后直接运行会触发指纹检查。实验输出留在本地，M11 两轮已另存至 `run/oss_compat/m11/`。

```powershell
$env:PCBPHYS_TEST_CORE = (Resolve-Path build/core/pcbphys_core.dll).Path
$env:OMP_NUM_THREADS = $env:OPENBLAS_NUM_THREADS = $env:MKL_NUM_THREADS = '1'
$files = (Get-ChildItem tests -File -Filter 'test_*.py' | Where-Object { $_.Name -match 'board|route|plane|kicad|oss_hardening' }).FullName
.venv/Scripts/python.exe -B -m pytest -q @files
.venv/Scripts/python.exe -B run/oss_compat/run_compat.py
.venv/Scripts/python.exe -B run/oss_compat/run_compat.py --native
.venv/Scripts/python.exe -B run/oss_compat/holdout/run_holdout.py
.venv/Scripts/python.exe -B run/oss_compat/holdout/run_holdout.py --native
.venv/Scripts/python.exe -B run/oss_compat/compare_m12.py
.venv/Scripts/python.exe -B run/oss_compat/verify_m12.py
```

---

# M11｜Phase 2 全量回归与开源 KiCad 多层板压测

2026-12-21（UTC+8） · Windows · PCBPhys `phase2-base` @ `2c6f62c` · 只读验收

**回归未全绿，真实板的主要瓶颈在几何和走线覆盖。** 7 块板都返回了结果，草稿全部通过请求 schema。5 块返回完整几何、层叠和端子清单，2 块仅读到部分信息。3 块有可用的局部结果，另 4 块全部拒算。两轮均为 **0 次 Crash、0 次未捕获 Python 异常、0 次超时**。

默认后端共 119 项分析，**0 ok、11 partial、108 abstain**。所有 68 项差分分析均拒算。优先核实两处 GND 禁布区边界及短线分段对拓扑识别的影响，前者涉及 42 项拒算，后者有 27 项可直接定位到同网短连接。没有做实物验证或独立 DRC，尚不能认定这些走线合格或违规。

## 1. Phase 2 回归

运行 `.venv\Scripts\python.exe -m pytest -q`，使用现有 `build\core\pcbphys_core.dll` 和单线程数值库。**3,025 项，2,963 passed，62 failed，0 skipped，0 errors，231.97 秒，退出码 1**。完整节点、首处失败和检验条件见 [FULL_TEST_REPORT.txt](FULL_TEST_REPORT.txt)。

- 已知的 23 项全部复现，分别为 `test_core_evidence.py` 9 项、`test_physics_evidence.py` 14 项。
- 另外 39 项分布于 `test_loop_lab.py` 23 项、`test_lab.py` 11 项、`test_review_demo.py` 2 项，以及 `test_calibration07.py`、`test_eye_ngspice.py`、`test_stream_windows.py` 各 1 项。逐组复核均先遇到保存证据的版本或指纹不匹配。未发现独立的数值越界断言失败，被前置校验挡住的断言仍未验证。
- 当前检出含 M7–M10，本地 `main` 指向较早的 `d2a43cd`。开跑前已有 295 个 `artifacts/` 文件与 HEAD 不同。保留该工作区，未切换分支、还原或刷新证据。与上轮的失败数量差值不能单独用来判定功能回归。

## 2. 真实板兼容性总表

板名链接指向固定提交的原始工程板文件，协议链接指向同一提交的授权说明。顺序为实际执行顺序。C / R / U 依次为已解析电容、已解析电阻和未解析候选。耗时单位为秒。

| 板文件 | 协议 | 铜层 | 焊盘 / 过孔 | C / R / U | 空任务读板 | 草稿校验 | 整板求解 | 总耗时 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| [RP2040 Stamp](https://github.com/solderparty/rp2040_stamp_hw/blob/6e66f7d09e7ca63cd3de8618840c5d307c2fb4cb/rp2040_stamp.kicad_pcb) | [CERN-OHL-1.2](https://github.com/solderparty/rp2040_stamp_hw/blob/6e66f7d09e7ca63cd3de8618840c5d307c2fb4cb/LICENSE.md) | 4 | 324 / 81 | 14 / 8 / 0 | partial | 通过 | abstain | 2.08 |
| [One-Air-Max](https://github.com/KiCad/kicad-source-mirror/blob/78e859cd821c05c41dcd30d00fa159e2d9425838/demos/openair-max/One-Air-Max.kicad_pcb) | [CC BY-SA 4.0](https://github.com/KiCad/kicad-source-mirror/blob/78e859cd821c05c41dcd30d00fa159e2d9425838/demos/openair-max/LICENSE.txt) | 4 | 655 / 410 | 57 / 64 / 28 | ok | 通过 | partial | 6.63 |
| [Tiny Tapeout Demo](https://github.com/KiCad/kicad-source-mirror/blob/78e859cd821c05c41dcd30d00fa159e2d9425838/demos/tiny_tapeout/tinytapeout-demo.kicad_pcb) | [Apache-2.0](https://github.com/KiCad/kicad-source-mirror/blob/78e859cd821c05c41dcd30d00fa159e2d9425838/demos/tiny_tapeout/LICENSE.txt) | 4 | 757 / 405 | 48 / 46 / 3 | ok | 通过 | partial | 20.64 |
| [Glasgow revC3](https://github.com/GlasgowEmbedded/glasgow/blob/b7056fd5d5db812dcb26d409b611742820b80c04/hardware/boards/glasgow/revC3/glasgow.kicad_pcb) | [0BSD OR Apache-2.0](https://github.com/GlasgowEmbedded/glasgow/blob/b7056fd5d5db812dcb26d409b611742820b80c04/docs/manual/src/license.rst) | 4 | 1149 / 416 | 4 / 55 / 105 | partial | 通过 | abstain | 8.44 |
| [HDMI–MIPI Bridge](https://github.com/antmicro/hdmi-mipi-bridge/blob/6c683289a3191ee6c92cf4f9065ca9b6cb2c0784/antmicro-hdmi-mipi-bridge-hw.kicad_pcb) | [Apache-2.0](https://github.com/antmicro/hdmi-mipi-bridge/blob/6c683289a3191ee6c92cf4f9065ca9b6cb2c0784/LICENSE) | 4 | 514 / 312 | 0 / 0 / 80 | ok | 通过 | abstain | 18.74 |
| [CM5 Minima](https://github.com/KiCad/kicad-source-mirror/blob/78e859cd821c05c41dcd30d00fa159e2d9425838/demos/cm5_minima/CM5_MINIMA_3.kicad_pcb) | [CERN-OHL-S-2.0](https://github.com/KiCad/kicad-source-mirror/blob/78e859cd821c05c41dcd30d00fa159e2d9425838/demos/cm5_minima/LICENSE.txt) | 6 | 633 / 444 | 17 / 19 / 4 | ok | 通过 | partial | 39.13 |
| [Cynthion](https://github.com/greatscottgadgets/cynthion-hardware/blob/40cbd9df5fc5237e8046e6e7c6f387bdbd8d226e/cynthion.kicad_pcb) | [CERN-OHL-P-2.0](https://github.com/greatscottgadgets/cynthion-hardware/blob/40cbd9df5fc5237e8046e6e7c6f387bdbd8d226e/LICENSE) | 6 | 1472 / 651 | 77 / 100 / 33 | ok | 通过 | abstain | 11.85 |

焊盘和过孔分别按原板 footprint 中的 `pad` 和顶层 `via` 记录计数，包含无铜焊盘等。它们与几何清单的 `copper_pads` 和包含镀通孔的 `plated_holes` 口径不同。原板 7 个文件均按上游 Git 对象校验。固定提交、原始下载 URL、许可 URL、SHA-256 及文件大小见 [sources.json](run/oss_compat/sources.json)。

### 读板明细

| 板型 | KiCad 文件版本 | 直线 | 走线圆弧 | 铜焊盘 | 层叠铜层 | 端子网络 | 端子数 | C/R 候选 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| RP2040 核心模块 · RP2040 Stamp | 20210623 | 523 | 0 | — | — | — | — | 22 |
| ESP32-C6 传感与供电板 · One-Air-Max | 20241229 | 1638 | 16 | 646 | 4 | 156 | 644 | 149 |
| 芯片演示板 · Tiny Tapeout Demo | 20241229 | 2143 | 0 | 753 | 4 | 114 | 750 | 97 |
| FPGA 接口分析板 · Glasgow revC3 | 20221018 | 4715 | 0 | — | — | — | — | 164 |
| 视频桥接板 · HDMI–MIPI Bridge | 20221018 | 1643 | 324 | 498 | 4 | 145 | 498 | 80 |
| 计算模组载板 · CM5 Minima | 20250513 | 1884 | 200 | 617 | 6 | 220 | 611 | 40 |
| USB 协议分析仪 · Cynthion | 20221018 | 3484 | 138 | 1398 | 6 | 375 | 1393 | 210 |

端子网络和端子数分别为 `discovery.geometry.terminals_by_net` 的键数与各列表长度之和。破折号表示字段未返回。Stamp、Glasgow 的 `geometry` 包含失败诊断，独立读取其原板保存的层叠均可得到 4 层。原因在于 `kicad_layout.py:52–62` 先构建完整布局，再添加端子和层叠。无源候选仍有独立输出。

### 草稿与候选

| 板名 | 差分 route | 单端 + 串扰 | 电源岛 | 去耦候选 | 岛内去耦 | 缺走线暂缓 | 超上限暂缓 |
|---|---:|---:|---:|---:|---:|---:|---:|
| RP2040 Stamp | 2 | 2 | 0 | 9 | 0 | 0 | 0 |
| One-Air-Max | 2 | 6 | 41 | 29 | 5 | 2 | 0 |
| Tiny Tapeout Demo | 1 | 8 | 0 | 43 | 0 | 0 | 0 |
| Glasgow revC3 | 14 | 0 | 0 | 0 | 0 | 0 | 0 |
| HDMI–MIPI Bridge | 18 | 2 | 50 | 0 | 0 | 11 | 0 |
| CM5 Minima | 18 | 14 | 64 | 16 | 8 | 17 | 3 |
| Cynthion | 13 | 19 | 0 | 53 | 0 | 0 | 11 |
| **合计** | 68 | 51 | 155 | 150 | 13 | 30 | 14 |

- 电源岛按 `review.pdn_pairs` 的相邻电源/回流层重叠区计，同一电源可有多个区域。去耦按 `review.decoupling` 计，岛内去耦按各板重叠区列出的位号去重。三列均为候选，草稿没有施加电流或自动执行 PDN 求解。
- Stamp、Glasgow 的 0 岛受布局失败影响。Cynthion 的 0 岛伴随 33 条铺铜复核提示。Tiny Tapeout 没有发现带已填充铜层的供电候选。不能由这些 0 推断实板没有供电平面。
- 44 项暂缓没有进入求解分母。`draft.py:174–183` 对缺少走线的候选暂缓，每板最多放入 32 项。Cynthion 的 `/Clock and Miscellaneous/CLOCK_60MHZ`、CM5 的 `/USB/CC1` 和 `/USB/CC2` 均因上限暂缓。

## 3. 原样求解结果

主统计取默认 Python 调用。最后一列是另启进程、显式激活已有 DLL 后复跑的整板时间，不重复计入分析数。各阶段为 API 调用耗时，草稿含 schema 校验。整板计时还含进程启动、导入、写出结果及退出，单位均为秒。

| 板名 | 项数 | ok | partial | abstain | 建议 | 读板 | 草稿 | 求解 | 整板 | DLL 整板 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RP2040 Stamp | 4 | 0 | 0 | 4 | 4 | 0.31 | 0.48 | 0.31 | 2.08 | 1.85 |
| One-Air-Max | 8 | 0 | 2 | 6 | 206 | 1.44 | 2.04 | 2.01 | 6.63 | 6.33 |
| Tiny Tapeout Demo | 9 | 0 | 6 | 3 | 420 | 2.46 | 1.54 | 15.53 | 20.64 | 20.43 |
| Glasgow revC3 | 14 | 0 | 0 | 14 | 14 | 2.40 | 2.57 | 2.43 | 8.44 | 7.98 |
| HDMI–MIPI Bridge | 20 | 0 | 0 | 20 | 20 | 5.81 | 6.18 | 5.78 | 18.74 | 19.26 |
| CM5 Minima | 32 | 0 | 3 | 29 | 2509 | 2.31 | 2.76 | 32.78 | 39.13 | 38.53 |
| Cynthion | 32 | 0 | 0 | 32 | 32 | 3.53 | 3.87 | 3.50 | 11.85 | 11.44 |
| **合计** | 119 | 0 | 11 | 108 | 3205 | — | — | — | 107.50 | 105.82 |

- 51 项单端含串扰任务有 11 项部分可用、40 项拒算。11 项中仅 3 项得到直线截面窗口，共 4 个。One-Air-Max 的 `route_5`、`route_6` 覆盖长度约 13.00%、11.49%，Tiny Tapeout 的 `route_4` 约 10.70%。其余 8 项仅有局部串扰或换层证据。119 项的 `verdict` 均为 `inconclusive`。
- 68 项差分中，47 项在返回路线明细前受阻，另 21 项有路线明细，但 `windows_ok=0` 且 `skew_mm=null`。直接使用草稿，没有人为追加 circuit、S 参数、power_loop 或 PDN 请求。本轮不能评价这些专项分析在真实板上的精度。
- 3,205 条建议包括 2,334 条 `model_review`、520 条 `reference_gap`、351 条 `crosstalk`。CM5 单板 2,509 条，含 1,940 条模型复核。建议数不能直接当作独立硬件缺陷数。
- 两轮 7 份 discovery 和 7 份草稿逐一相同。逐项状态、原因集合及每板建议数一致。Tiny Tapeout 的 6 条和 CM5 的 4 条建议中，串扰证据浮点数有微差，绝对差最大约 2.45×10⁻¹³。这个对照只检验当前样本和输出字段的一致性。

### 拒算原因 Top 5

只统计 `status=abstain` 的 108 项。每项的 `reasons` 内同一代码只记一次，可同时出现多个代码。并列按代码字母升序取前 5 项，次数不应相加作为拒算项数。

| 范围 | 原因 × 涉及分析数 |
|---|---|
| **全样本** | `keepout_conflict` ×42、`off_centre_contact` ×29、`probe_outside_arm` ×29、`side_contact` ×28、`ambiguous_pad_tap` ×24 |
| RP2040 Stamp | `model_or_input_error` ×4 |
| One-Air-Max | `ambiguous_pad_tap` ×3、`ambiguous_pairing` ×2、`curved_trace` ×2、`nearby_copper` ×2、`reference_gap` ×2 |
| Tiny Tapeout Demo | `off_centre_contact` ×3、`probe_outside_arm` ×3、`ambiguous_arms` ×2、`ambiguous_pad_tap` ×2、`nearby_copper` ×2 |
| Glasgow revC3 | `invalid_track` ×14 |
| HDMI–MIPI Bridge | `keepout_conflict` ×13、`uncertain_arc_contact` ×7 |
| CM5 Minima | `off_centre_contact` ×25、`probe_outside_arm` ×25、`side_contact` ×25、`ambiguous_pad_tap` ×19、`ambiguous_pairing` ×18 |
| Cynthion | `keepout_conflict` ×29、`unsupported_net_tie` ×2、`uncertain_arc_contact` ×1 |

## 4. 阻塞问题、疑似误拒与异常清单

**异常清单为空。** 7 块板 × 2 轮均正常退出。下列数量均只计默认轮。108 项拒算中，72 项在布局或模型前置检查返回 `result=null`，其余 36 项有走线明细但未得到可用结果。`board/__init__.py:171–176,185–190` 会把预期的模型或输入异常转为结构化拒算或只读诊断，`routes.py:285–295` 则按覆盖情况决定状态。两种路径都没有异常越过 API。

### 4.1 优先核实的几何和求解阻塞

按受影响的分析数和能否定位到单一原因排序。源码位置除另注明外均相对 `src/pcbphys/board/`。同一项可命中多个原因，修复一个阻塞后仍可能遇到其他限制。

| 顺序 | 影响与性质 | 复现板和现场 | 判断与建议 |
|---|---|---|---|
| 1 | `keepout_conflict` 42 项，疑似边界精度导致的整网误拒 | Cynthion 29 项，如 `route_1`，原板第 30062、30574 行。HDMI–MIPI 13 项，如 `route_2`，第 100072、100092 行。两板各一处 F.Cu 禁铺区与 GND 保存填充相交。 | `kicad_layout.py:457–475` 以相交面积 > 1e-14 mm² 等条件登记冲突，随后按网拒算。先复核原始铺铜边界、坐标精度和局部关联范围。详见下方测量。 |
| 2 | 4 类接触和探测条件合计涉及 34 个不同拒算项，部分疑似由走线分段放大 | CM5 28、Tiny Tapeout 3、One-Air-Max 3，均可从 `route_1` 的 USB 差分对复现。CM5 首处 B.Cu 坐标 (95.868001, 47.047) mm。 | `route_graph.py:194–222,262–272` 判侧接、偏心和多接入点，`route_vias.py:29–35,97–112` 检查接入臂和探测空间。优先核实连续短段，保留真实分支和无空间放置探针时的限制。 |
| 3 | `invalid_track` 14 项，同一无关网络的零长段阻断整板 | Glasgow 全部 14 项。原板第 25001 行，/SCL 在 B.Cu 的起止点均为 (88.3, 113.5) mm，宽 0.15 mm。第 24998 行同网过孔同心，外径 0.6 mm，钻孔 0.3 mm。 | `kicad_layout.py:286–289,342–347` 抛出 `Nonpositive or ambiguous track`。零长记录确实存在。应先判断是否完全冗余，避免非目标网的一条记录使 USB 等分析全部失效。 |
| 4 | `uncertain_arc_contact` 8 项，圆弧接触不确定 | HDMI–MIPI 7 项，如 `route_1` 的 CSI1_CLK_N，原板第 99307 行。Cynthion 1 项，`route_12` 的 PHY_D-，第 25223 行。 | `kicad_layout.py:422–435` 要求接触超出离散弦误差。优先对临界弧段做局部精细复核，现有证据不足以认定误拒。 |
| 5 | `unsupported_net_tie` 5 项，已有明确模型限制 | One-Air-Max 的 `route_3/4` 涉及 JP2.1、JP3.1，Cynthion 的 `route_3/5` 涉及 R1.2、R42.3，Tiny Tapeout 另 1 项同时有其他原因。 | `kicad_obstacles.py:91–122` 不推断不同网名间的导通。前 4 项无路线明细。跨网连接和实装状态需独立证据。 |
| 6 | `model_or_input_error` 4 项，确定的旧格式兼容缺口 | RP2040 Stamp 全部 4 项。文件版本 20210623，第 11120 行 Edge.Cuts 为 `gr_arc (start …) (end …) (angle -90)`。 | `kicad_curves.py:38–40` 强制读 `mid`，`src/pcbphys/kicad.py:26` 报 `Expected one nonempty (mid ...) in KiCad gr_arc`。可通过独立的旧圆弧解码与端点校验加固。 |

**禁布区复核。** Cynthion 的保留区 `f567040a…` 与 GND 填充 `1fcb97e5…:2` 相交约 3.0494×10⁻⁷ mm²。HDMI–MIPI 的 `7cbfddbf…` 与 `e9df6abb…:1` 相交约 9.2784×10⁻⁶ mm²。仅在内存中对禁铺区副本做内缩测量，两板内缩 1 nm 仍相交，2 nm 时交叠面积均为 0。该测量没有参与求解。它表明冲突集中在极窄边界，未证明可以取消禁布区检查。需与 KiCad 原生几何或 DRC 进一步对照。

**线段复核。** 28 项含 `side_contact` 的拒算中，按两条直线的对象 ID 去重得到 276 对。219 对的端点之间还存在一条同网同层、精确连接的线段，跨 27 项分析，分别为 One-Air-Max 6/6 对、Tiny Tapeout 9/11 对、CM5 204/259 对。其中 12 对的中间段与至少一个相邻段同宽共线。One-Air-Max 的 `/USB_D+` 在 B.Cu 由一条 0.125 mm 长、0.2 mm 宽的直段连接两端，三个记录的 ID 前缀依次为 `047902cc`、`2d1e6bb9`、`2b79baee`。这提示可以先检查短连接是否产生重复拓扑告警，未排除真实分支或侧向导通。

**保守拒算边界。** `ambiguous_pairing` 与 `reference_gap` 各见于 21 项，`unpaired_branch` 见于 16 项。`route_pair.py:185,218–229` 在拓扑不唯一时跳过配对窗口，缺参考铜、分支、多接入点和过短的过孔直臂都可能使局部窗口无效。观察到 `reference_gap` 仅说明指定层投影有缺口，不能据此认定没有回流路径。没有将这些原因全部归为误拒。

### 4.2 草稿与无源识别的独立问题

以下以器件候选、复核提示或暂缓任务为单位，不并入拒算统计。

1. **无源值识别。** 762 个候选中，217 个电容、292 个电阻已解析，253 个未解析。其中 `invalid_value` 211 个、`expected_two_terminals` 32 个、`unknown_package` 31 个、`do_not_populate` 15 个，可重叠。`components.py:24–54,202–212` 只接受特定标称值格式。Glasgow 的 `u1` 73 个、`4u7` 14 个，HDMI–MIPI 的 `C_100n_0402`、`R_10k_0402` 等共 80 个均未解出。One-Air-Max 可见 `0.1uF/50V`，Cynthion 可见 `8.06k±1%`。建议先支持可明确识别的工程写法，保留 DNP、多端阵列和单位歧义的保护。
2. **整层铜文字影响电源岛。** Cynthion 原板第 22140–22155 行的 6 个铜层数字被 `kicad_obstacles.py:38–40,72–76` 分别包围为整板外框 (104, 64)–(160, 120) mm。`plane_pair.py:43–54` 和 `draft.py:119–122` 产生 25 条关联文字对象的铺铜复核提示，另有 8 条未解析铜提示。尽管发现 53 个去耦候选，草稿未列出重叠岛。建议区分已知局部文字范围和确实无法确定的字体边界。
3. **候选误识别和排序。** `components.py:21` 把 One-Air-Max 的连接器 CE1、CO2（原板第 11364、20551 行）以及 CM5 的 CN1（第 27844 行）纳入未解析无源候选，三者都未进入数值求解。`discovery.py:269–270` 与 `draft.py:20–36` 会对完整层级网名分词。CM5 的 `/PCIe-M2/M2_LX` 和 `/PCIe-M2/FB` 同获数字角色，被选为 `route_28/29`，同时另有 3 项因上限暂缓。可复核层级名对角色和优先级的影响。

## 5. 复现与只读核对

在 PCBPhys 根目录执行以下命令。第一条运行默认后端，第二条为 DLL 复核，第三条仅复核几何标记。可在前两条命令末尾添加单个样本键，如 `hdmi`。临时文件均保存在 Git 忽略的 `run/oss_compat/`。

```powershell
.venv\Scripts\python.exe -B run\oss_compat\run_compat.py
.venv\Scripts\python.exe -B run\oss_compat\run_compat.py --native
.venv\Scripts\python.exe -B run\oss_compat\check_markers.py
```

[压测脚本](run/oss_compat/run_compat.py) 按 `stamp, openair, tiny, glasgow, hdmi, cm5, cynthion` 顺序分别启动独立进程。每板限时 60 秒，覆盖全部阶段。先将包含 `"analyses": {}` 的完整请求传给 `board.solve(request)`，再执行 `board.draft_task(path)`、`jsonschema.validate(job, board.schema_for('request'))` 和 `board.solve(job)`。原样传入同一草稿字典，不改网络、层叠、目标或模型参数。脚本单列超时、异常堆栈及非正常进程退出。

[默认轮](run/oss_compat/m11/python-60s/) 和 [DLL 轮](run/oss_compat/m11/native-60s/) 的 `<键>.json` 为摘要，`.read.json`、`.draft.json`、`.schema.json`、`.solve.json` 分别保留逐阶段结果。完整几何测量见 [marker_checks.log](run/oss_compat/marker_checks.log)。耗时为单次顺序运行观察值，未用于比较后端性能。样本量和选择方式不足以推断所有开源工程的总体通过率。

受保护目录在运行前、pytest 后和压测后逐文件核对。路径、SHA-256、修改时间均一致，覆盖 `src/` 420 个、`native/` 75 个、`tests/` 247 个、`artifacts/` 636 个文件及现有 DLL。7 块下载板的内容与修改时间均未改变。未提交 Git。

---

# M13 + M14｜格式兼容、局部降级与共面接地截面

2026-12-22（UTC+8） · Windows · 默认 Python 后端 · 沿用上文 15 份原板和草稿生成流程。Holdout 已参与问题定位，本节是固定样本回归，不能作为新一轮独立盲测。

**15/15 块板完成全流程，0 次进程崩溃、0 次超时、0 次未捕获 API 异常。** 15 份自动草稿全部通过 schema 检查，空任务读板为 13 `ok`、2 `partial`。M12 的 Holdout 流程完成率为 7/8，本轮为 8/8。

**Dev 的差分阻抗窗口从 0 增到 40 个，Holdout 从 0 增到 13 个。** 按两轮各自的默认草稿，在 M12 原有的 182 项中，可用结果从 32 项增至 57 项，25 项由 `abstain` 转成 `partial`，没有原可用项退化。全部可用项均为 `partial`，全部分析的 `verdict` 均为 `inconclusive`。窗口合格只说明局部模型通过检查。

| 指标 | Dev 7 板 M12 → 本轮 | Holdout 原 63 项 M12 → 本轮 | Holdout 本轮含 FOC |
|---|---:|---:|---:|
| 可用项数 | 31/119 → 41/119 | 1/63 → 16/63 | 16/68 |
| 可用率 | 26.05% → 34.45% | 1.59% → 25.40% | 23.53% |
| 拒算项数 | 88 → 78 | 62 → 47 | 52 |
| 无路线明细 | 18 → 18 | 57 → 11 | 16 |
| 可用差分 / 单端 | 16 / 15 → 26 / 15 | 1 / 0 → 7 / 9 | 7 / 9 |
| 有长度差与名义时延差的差分项 | 16 → 16 | 1 → 5 | 5 |
| 有差分阻抗窗口的分析项 | 0 → 15 | 0 → 5 | 5 |
| 差分窗口数（本轮 CPWG） | 0 → 40（35） | 0 → 13（13） | 13（13） |
| 单端窗口数（本轮 CPWG） | 4 → 19（15） | 0 → 22（22） | 22（22） |

**分母说明**　逐项核对分析 ID 和信号网，包括差分两腿的顺序。Dev 的 119 个分析请求与 M12 逐项相同。Holdout 共同的 63 个请求里，49 个完全相同，其余 14 个仅 `clearance_mm` 变化。FOC 首次完成读板、草稿、schema 和求解 API 全流程，新增 5 项单端任务。其 KiCad 5 旧 `module` 几何仍未支持，5 项全部结构化拒算。按至少一项可用统计，Dev 保持 6/7 板，Holdout 从 1/8 增至 3/8 板。

**固定请求对照**　由于 BLE 与 LTE 缺少可用叠层，M12 草稿统一使用 1.0 mm 净空。本轮按逐层参数计算，BLE 1 项为 0.39 mm，LTE 9 项为 0.50 mm、4 项为 6.33 mm。用 M12 原始草稿逐项复算这 14 项，仍全部拒算。由此，严格同参数的 Holdout 可用项为 **14/63（22.22%）**，差分窗口仍为 13 个。默认流程多出的 2 项来自 LTE 的 0.50 mm 净空，均为单端。没有手工改动正式回放请求。

| 样本 | 板 | 分析项 | 可用 M12 → 本轮 | 本轮拒算 | 差分窗口（CPWG） | 单端窗口（CPWG） |
|---|---|---:|---:|---:|---:|---:|
| Dev | RP2040 Stamp | 4 | 0 → 0 | 4 | 0 | 0 |
| Dev | One-Air-Max | 8 | 3 → 4 | 4 | 3（0） | 3（0） |
| Dev | Tiny Tapeout Demo | 9 | 6 → 6 | 3 | 0 | 15（14） |
| Dev | Glasgow revC3 | 14 | 5 → 5 | 9 | 0 | 0 |
| Dev | HDMI–MIPI Bridge | 20 | 2 → 2 | 18 | 0 | 0 |
| Dev | CM5 Minima 3 | 32 | 9 → 17 | 15 | 33（31） | 1（1） |
| Dev | Cynthion | 32 | 6 → 7 | 25 | 4（4） | 0 |
| Holdout | RoboMotor | 3 | 0 → 0 | 3 | 0 | 0 |
| Holdout | OpenRX Lite | 4 | 0 → 0 | 4 | 0 | 0 |
| Holdout | STM32 音频频谱仪 | 4 | 0 → 0 | 4 | 0 | 0 |
| Holdout | pico-ice | 6 | 1 → 1 | 5 | 0 | 0 |
| Holdout | Isolated USB Hub | 32 | 0 → 13 | 19 | 13（13） | 19（19） |
| Holdout | nRF54 BLE Sensor | 1 | 0 → 0 | 1 | 0 | 0 |
| Holdout | Koppar LTE Modem | 13 | 0 → 2 | 11 | 0 | 3（3） |
| Holdout | Thruster Controller V2 | 5 | 未生成 → 0 | 5 | 0 | 0 |

CM5 `route_2` 得到 10 个 CPWG 窗口，合计重叠长度约 25.583 mm，两腿平面长度覆盖率 46.14%。左右地铜净距各 0.2005 mm，局部差分阻抗约 94.36 Ω。探针不足与参考投影缺口仍然可见。Dev 新增的 10 项可用结果全来自拓扑未解但局部截面成立的差分对，不能据此增加可签核的偏斜样本数。Holdout 新增可用项集中在 Hub 13 项和 LTE 2 项。OpenRX 的圆角板框现可读，但 4 项仍因板边限制拒算。音频板的环形焊盘和电机板的自交铺铜继续拒算。

## 物理边界与使用约定

- **格式**。KiCad 5 的符号网名仅转换 S 表达式中的 Symbol，仍检查重复 ID、重名、空名和行内名称。新版封装接受明确平移、旋转和单位比例，拒绝冲突的 `at`、缩放和未知变换。圆角板框使用与弧一致的 0.0001 mm 弦高限，保留板边保护距离。
- **总厚残差**。仅路由筛查使用原存逐层参数。LTE 为 1.6000 − 1.5842 = 0.0158 mm，BLE 为 1.6062 − 1.5382 = 0.0680 mm，二者最近口径均含双面阻焊。阻焊不进入铜中心层距和场模型。14 项都带 `conditional_nominal_stackup`、`thickness_check` 与 `signoff_eligible=false`，没有重分配残差。独立严格叠层入口、DC 等模型仍保留原校验。LTE 的 `route_7` 和 `route_10` 共得到 3 个单端窗口。BLE 的 SWDCLK 有路线明细，邻铜和参考面条件仍未通过。
- **局部与整路**。差分配对沿每个直段独立筛选。同一 CAD 记录在抽头处分成多段时保留全部候选。未尝试、无重叠和真实多候选分别用 `not_attempted`、`uncoupled`、`ambiguous_pairing`。拓扑不唯一时只保留铜长清单和合格局部值，路径长度及偏斜置空。探针不足记录直臂和可放置区间，不移动探针。Hub 的 `route_3`、`route_4` 合计 5 个差分窗口，均不输出端到端偏斜。
- **参考网冲突**。首次回放发现 Hub 和 LTE 的参考网仍分别被远端 net tie 和禁布区冲突整体拦截。对影响范围可确定的这两类参考网问题，将整组焊盘凸包或完整禁布区投影至所有层，按模型净空剔除，原铜不动。保留冲突标记，未推断跨网导通。仅允许独立的局部筛查、几何量和明确标注的名义估算，阻止相关换层认证、整路级联与导出。信号网冲突、范围未知的缺陷仍严格处理。
- **CPWG**。只识别同层、同参考网、两侧等距的连续保存铺铜。窗口沿纵向避开端部和断口，保留至少 3 倍局部最大介质层距的侧向地铜宽度，并检查原净空、相邻参考面与其他障碍。用 P2 横向有限元和分层导纳算子，在真空与介质求解中均把地铜上下表面和侧壁设为零电位。差分取二倍奇模阻抗。结果写入 `basis=grounded_coplanar` 与 `geometry.coplanar_gap_mm=[左, 右]`。显式 SI 段可用单个 `coplanar_gap_mm` 指定两边相等的净距。该模型假定理想共面接地，未验证地铜缝合电感、槽线模、有限地宽误差或全通道响应。单边、不对称或异网邻铜不按 CPWG 处理。现有 DLL 没有此边界参数，共面场计算使用 Python P2 实现。
- **AI 评分**。`summary.quantities`、窗口逐量记录、两腿覆盖区间和最长直段盲区分开报告。覆盖率分母为两腿平面铜长之和，分子为有效配对重叠长度的两倍。`board.compare_pair(before, after, target_ohm=100)` 接收两个差分分析的 `result`，正增益代表改善。输入假设不同、原可测区消失、新增参考缺口或未验证过孔等情况会拒绝判优，未知增益为 `null`。该比较要求原坐标可对应，改线导致区间不可比时需复核。没有用置信百分数替代缺失的物理证据。

## 验收与复现

1. M13 阶段 [219 项测试](run/oss_compat/m14/m13b.log) 通过后再开发 M14。最终 [40 个文件、1,089 项测试](run/oss_compat/m14/accepted.log) 全部通过，覆盖 board、route、si、planes、kicad、multilayer、stream 契约、caprange、已有兼容测试及 [M13 契约](tests/test_m13_contract.py)、[CPWG 截面](tests/test_cpwg_section.py)。原分支用例现要求危险区外有窗口、端到端偏斜为空。两条防作弊用例分别构造铜长相抵的开路支桩和移除最差窗口参考铜后表面误差下降的情况，两者均不能获得改善评分。此次未跑全仓。
2. 对称带状线零厚度极限使用独立保角映射解对照。取半线宽 a = 0.07 mm、层距 h = 0.0994 mm、相对介电常数 4.45、侧隙 g = 0.05 / 0.10 / 0.20 mm，令 k = tanh(πa/2h) / tanh(π(a+g)/2h)。按 SciPy 椭圆积分参数约定，C = 4ε₀εᵣ K(k²) / K(1−k²)。三个点的最大相对误差约 0.0014%。另测有限铜厚、远距极限、加密网格、非对称阻断、异网侵入及断口，数值回归阈值 1%。原有 13 份 SI 样例的状态和规格一致，已返回截面的静态阻抗、电容、真空电容和飞行时间相对历史记录最大变化为 0。实板回放的 48 个差分 CPWG 窗口，网格加密与计算域对照的最大模态相对变化分别为 0.0076% 和 0.0785%（向上取整）。上述检查不构成实板精度保证。
3. 旧 SI 报告记录的版本为 0.7.0。为使篡改原板的负例先报告板文件不符，[证据审计](tools/si_audit.py) 先核对板摘要，再检查版本、代码、输入与整份报告摘要。没有跳过版本检查，没有重刷历史证据，也未将旧报告声明为本版生成。
4. [Dev](run/oss_compat/m14/dev/python/) 与 [Holdout](run/oss_compat/m14/holdout/python/) 均使用 M12 的 `run_compat.run` 独立子进程，保留原板 SHA-256 检查、空任务、自动草稿、schema 校验和原样求解。冻结的 333 份源码及测试文件在运行前后一致。两组 `code_sha256` 均为 `79abb3cc973d4541b64e0fafdb448e0479a1cc150f14c0220064fb1ec513fdd5`。本轮 15 板比较使用默认后端，原生接口另有单元测试。回放与 pytest 存在并行负载，单板超时限从 M12 的 60 秒调为 240 秒，不能据此宣称满足原耗时预算。最终单板最长为 CM5 的 54.26 秒，Holdout 最长为 pico-ice 的 41.25 秒。
5. 逐文件核对历史 `artifacts/` 636 个文件、M12 两组默认轮输出及 15 份原板，合计 737 份，SHA-256 与修改时间均未变化。[逐板核对](run/oss_compat/m14/verified.log)与[数值对照](run/oss_compat/m14/physics.log)等新增记录保存在本地 Git 忽略的 `run/oss_compat/m14/`，未覆盖 M12 目录。

从 PCBPhys 根目录执行本地回放，输出写入本轮专用目录。

```powershell
.\.venv\Scripts\python.exe -B run/oss_compat/m14/replay.py dev
.\.venv\Scripts\python.exe -B run/oss_compat/m14/replay.py holdout
.\.venv\Scripts\python.exe -B run/oss_compat/m14/fixed.py
.\.venv\Scripts\python.exe -B run/oss_compat/m14/check.py
.\.venv\Scripts\python.exe -B run/oss_compat/m14/physics.py
```
