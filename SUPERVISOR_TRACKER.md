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

- [x] **M7：真板带孔 PDN + 去耦电容自动接通 + 多电源岛重叠区抽取（`board/plane_pair.py` + `planes/overlap.py`）**
  - 已完成验收：支持异形电源岛与相邻地平面按有效投影重叠区建网、保留过孔反焊盘/NPTH/槽孔内孔、支持嘉立创 `BOARD_CUTOUT` 投影与 `auto_decoupling: true` 自动挂 M5 跨接电容；`tests/test_board_perforated_pdn.py` 覆盖 8 孔 L 形电源岛与去耦前后判定翻转，零触碰 `artifacts/`。
- [x] **M8：跨串联端接电阻整通道拼接 + 真实板防误拒判打磨（`board/route_series.py` + `route_auto_via.py` + `route_windows.py`）**
  - 已完成合入与验收：支持 `CLK_MCU --[R1 22R/33R]-- CLK` 跨网端到端追踪与串联电阻两端口级联（`|S21|` 与 `2*Z0/(2*Z0+R)`、`S11` 与 `R/(2*Z0+R)` 在 `1%` 内吻合，满足无源/互易性并导出 `.s2p`），无效阻值/多脚器件保守 `abstain` 标原坐标 marker；真实板微偏心/多边形反焊盘与短距正交跨线放宽已落地，零触碰 `artifacts/`。
- [x] **M9：DC-DC 开关电源热回路专项体检 + 结构化“可改线”修复建议（`board/power_loop.py` + `board/recommendations.py`）**
  - 已完成验收：新增 `kind: "power_loop"` 专项分析（紧凑 4 mm vs 拉长 18 mm Buck 回路 `loop_nh` 与 `dc_resistance_ohm` 提升 >3 倍且与解析直流公式 2% 内吻合，`provenance.scope = "pcb_copper_only"` 明确排除 MOSFET 寄生，检出 `SW→FB` 耦合段并随拉距衰减 >50%）；新增结构化 `recommendations` 建议层（覆盖缺回流孔/过远、skew 补偿 mm、跨槽、串扰、PDN 超限并做去重与 HTML 转义），`tests/test_board_power_loop.py` 与 `tests/test_board_recommendations.py` 全覆盖，零触碰 `artifacts/`。
- [x] **M10：差分对端到端 4 端口 `.s4p` 级联与共模转换（$S_{cd21}$）评估（`board/route_pair_network.py` + `tests/test_route_diff_s4p.py`）**
  - 已完成合入与验收：支持 4/6 层带 45° 转角、非耦合引出段、八边形反焊盘与对称差分过孔对的 7 段 4×4 级联网络，严格校验无源性（$\le 1+10^{-8}$）、互易性（$S=S^T$）、DC 环路电阻极限、混合模式 $S_{dd21}/S_{dd11}/S_{cd21}$（对称通道 $|S_{cd21}| < 10^{-9}$，+5 mm skew 时 900 MHz 处 $|S_{cd21}|$ 与解析式 $\sin(\pi f \cdot \Delta t)$ 在 2% 内吻合）及标准 `.s4p` 导出回读；工作区零冲突、零触碰 `artifacts/`。

## Phase 3：全量回归与真实开源 PCB 兼容性压测

- [x] **M11：Phase 2 全量 `pytest` 回归 + 真实开源 4/6 层 KiCad PCB 批量兼容性压测**
  - 已完成（`FULL_TEST_REPORT.txt` + `OSS_COMPAT_REPORT.md`）：全量 `2,963/3,025` 通过（62 项失败全为旧版 `artifacts/` 指纹锁，0 数值越界）；7 块真实开源 4/6 层 KiCad 板 × 2 轮（Python + DLL）全部 **0 Crash、0 超时、草稿 100% 过 Schema**，精准摸出 5 大真板阻塞卡点。
- [x] **M12：真实开源板 Top 5 通用兼容性加固 + 扩展盲测集（Holdout）防过拟合验证**
  - 已完成验收（`tests/test_oss_hardening.py` 62 项 + 相关套件 670/670 全绿，零触碰 `artifacts/`）：Dev 7 板读板 `ok` 5→7、可用分析 11→31（差分 0→16）、无源解析 509→705、电源岛 155→244；已升级版本号至 `v0.9.0` 并干净提交。

## Phase 4：辩论共识落地——分级降级契约与共面地铜（CPWG）突破

- [x] **M13：Holdout 前置读取/叠层解耦 + 解除 `route_pair.py:185` 整网连坐 + 防作弊契约（`board/route_contract.py` + `tests/test_m13_contract.py`）**
  - 已完成验收：修复 KiCad 5 无引号网名（`foc` 首次跑通全流程）、KiCad 2026 封装 `transform`/圆角 `gr_rect`；解耦总厚残差（按原存逐层值出条件估算 `conditional_nominal_stackup`、`signoff_eligible=false`，绝不缩放介质）；拆掉整网连坐并固化两条防作弊回归测试（加支桩不改善 skew、挖参考铜制造盲区不改善阻抗）。
- [x] **M14：同层共面地铜（CPWG）2D 截面建模（`si/section.py` + `board/route_coplanar.py` + `tests/test_cpwg_section.py`）**
  - 已完成验收：40 个测试文件 / **1,089 项测试全绿**；与保角映射椭圆积分解最大相对误差 `0.0014%`；15/15 块真实开源板 **0 Crash、0 超时、0 未捕获异常**；Dev 差分 $Z_{\text{diff}}$ 窗口 `0 → 40`（35 个 CPWG，CM5 `route_2` 突破 10 个窗口 / 94.36 Ω），Holdout 原 63 项可用率 `1.59% → 25.40%`（差分窗口 `0 → 13`）。零触碰 `artifacts/`。
