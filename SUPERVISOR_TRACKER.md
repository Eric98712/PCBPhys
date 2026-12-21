# PCBPhys 工程化主线进度账本（<1 GHz 真实 4/6 层板）

> 本文件由监工（Gemini 主对话）维护，用于在每次开新子对话派活和定期巡检时保持主线一致，防止上下文腐蚀与过度防御性空转。

## 总目标
让 `PCBPhys` 能稳定、直接地评测 **1 GHz 以下的真实 4 层 / 6 层商业 PCB（KiCad & 嘉立创专业版）**，减少无意义的过度拒判，同时守住物理底线（误差按 1%–2% 工程级把关，不刷历史 `artifacts/`）。

## Phase 1：基础物理与读板打通（已完成）

- [x] **M1：真实 KiCad 图元与封装基础兼容**
  - 已完成：圆/矩/圆角矩/椭圆/自定义焊盘、NPTH 机械孔扣除、镀槽解析直流模型、圆弧离散、只读端子清单（`terminals_by_net`）、`auto_mesh` 预算重试与 `docs/engineering.md`。
- [x] **M2：带孔洞/反焊盘的电源与地平面 FEM（`planes/fem.py`）**
  - 已完成：`_refine_rims` 孔边局部加密、`_domain` 严格拓扑与端口重叠校验、`thin_gap` 窄颈校验、原生 C++17 对齐，以及 `tests/test_planes_perforated.py`。
- [x] **M3：真实走线端到端单端级联通道 + `<1 GHz` 自动过孔准静态模型（`board/route_auto_via.py` + `route_network.py`）**
  - 已完成：`<1 GHz` 准静态自动过孔 $\pi$ 模型、`<= 0.05 λ` 电长度检查、4/6 层带 45° 转角换层通道 `.s2p`/HTML 导出与 `tests/test_route_auto_via.py`。
- [x] **M4：差分对整网追踪与 skew 检查 + 多邻线分段并行串扰（`board/route_pair.py` + `route_parallel.py` + `coupling/local.py`）**
  - 已完成：两线差分对整网追踪（45° 转角、局部 $Z_{\text{diff}}$、覆盖率、对内 mm/ps skew、差分过孔对与回流孔检查）及多邻线局部串扰排序与 `sum_abs`/`rss_abs` 汇总。
- [x] **M5：无源器件/封装自动提取与 `<1 GHz` 一键审板任务草稿（`board/components.py` + `board/draft.py`）**
  - 已完成：KiCad/嘉立创两脚无源器件解析、英制封装防公制误判、DNP 保守 `unresolved`、`draft_task()` / `--draft` 一键生成合法任务草稿。
- [x] **M6：Phase 1 全量测试回归与阶段收口**
  - 已完成（`FULL_TEST_REPORT.txt`）：`2,933/2,956` 通过，仅 23 项旧版 `artifacts/` 源码指纹锁（预期行为），功能与物理零回归。

## Phase 2：真实商业工程闭环深化（4 个合并子任务）

- [/] **M7：真板带孔 PDN + 去耦电容自动接通 + 多电源岛重叠区抽取（`board/` + `planes/` + `draft.py`）**
  - 合并：真板带孔平面自动提取、非共轮廓多电源岛按有效重叠区建网、自动挂载 M5 识别的跨接去耦电容跑 PDN 阻抗曲线。
- [ ] **M8：跨串联端接电阻整通道拼接 + 真实板防误拒判打磨（`board/route_*`）**
  - 合并：串联源端匹配电阻（如 `22R`/`33R`）透传拼通多网通道 + 放宽真实板低边数/微偏心反焊盘及短距正交跨线扫入 `5h` 窗口的过度拒判。
- [ ] **M9：DC-DC 开关电源热回路专项体检 + 结构化“可改线”修复建议（`board/` + `magnetic` + `report`）**
  - 合并：Buck/Boost 电源热回路电感与 SW→FB/ADC 耦合专项入口 + 将所有超限/缺失 marker 翻译成可直接给工程师和 AI 消费的结构化 `recommendations`。
- [ ] **M10：差分对端到端 4 端口 `.s4p` 级联与共模转换（$S_{cd21}$）评估（`board/route_pair.py` + `route_network.py`）**
  - 独立进阶：带转弯/换层的真实差分对端到端 4 端口混合模式 S 参数（$S_{dd21}$ / $S_{dd11}$ / $S_{cd21}$）与差分过孔对自动模型。
