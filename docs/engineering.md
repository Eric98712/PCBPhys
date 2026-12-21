# 从工程文件到可信的计算结果

用 `pcbphys.board` 直接读保存好的板。无需拆线，也无需把器件删掉。先看板上的铜和端子，再给要测的端口、电流和材料。每个任务独立返回结果。同一块板可以算出某段电源铜的压降，同时因参考层缺铜而拒绝一项信号分析。

## 第一步，读板

将下面的内容保存为 `inspect.json`，放在 KiCad 板旁，换成实际文件名。

```json
{
  "format": "pcbphys.board/1",
  "name": "端点核对",
  "project": "main.kicad_pcb",
  "source": "按工程中已保存的铜和层叠读取",
  "analyses": {}
}
```

```sh
python -m pcbphys.board inspect.json -o ../run/inventory.json --html ../run/inventory.html
```

结果放在工程目录之外。先创建输出目录。程序只读输入。KiCad 用户请在保存前重新填充所有区域，检查实际层叠和铜厚。文件本身无法证明填充仍然有效。嘉立创专业版的工程入口和 `thickness_unit` 见[读板说明](board.md#直接读带器件的工程)。

- `critical_nets` 给出候选网络和筛选依据。名称只能帮助选网，电流方向、波形和器件模型需要另行给出。
- `discovery.geometry` 列出铜焊盘、槽孔、非金属孔、填充、走线弧和内部开口。若出现 `unavailable`，查看 `reason` 和 `marker`。清单可读也可能缺失可靠层叠。
- 只读清单里还有 `terminals_by_net` 和 `stackup`，可按网络查端子并核对叠层。若 `stackup.unavailable` 非空，请先补齐工程中的层叠数据。焊盘有网络名称也可能受 `net_exclusions` 中的几何问题影响。
- 单一焊盘可以用 `J1.1`。重号、空号、重复位号要查 `physical_pads` 中的 `pad_id`，按网络、层和毫米坐标确认。原始编号无法唯一定位时会返回 `ambiguous_pad` 和 `choices`。不要取列表第一项当作默认端子。没有唯一 UUID 时，后缀取决于局部几何或封装位置，移动或换封装后应重新读取。
- `bounded_obstacles` 列出影响尚不明确的对象、保守范围和原始定位点。范围可能比实际铜大。带字形的铜层文字会阻止穿过该层的相关求解。未知几何没有可靠边界时，整个几何读取可能失败。
- `pruned_lands` 表示设置了移除未使用层焊环。程序保留标称焊盘和钻孔的最大范围，不推断实际保留的环。相交任务及所属网络拒算。普通无关网络仍可提取。若板框无法唯一闭合，`marker.gap_mm` 给出最近的端点距离，另列两端坐标和闭合容差。

## 第二步，指定要量的量

下例直接运行随仓库提供的任务。第一项同时评估 KiCad 双线和直流导通，第二项计算六层板的板内部分电感。脚本中的 `--core` 可配合[本机编译的 C++ 库](native-core.md)使用。

```sh
python -m pcbphys.board examples/board/kicad.json --auto-mesh 1600000 -o run/link.json --html run/link.html
python -m pcbphys.board examples/board/magnetic-six.json --auto-mesh 1600000 -o run/magnetic.json --html run/magnetic.html
```

将 [kicad.json](../examples/board/kicad.json) 的 `analyses` 换成你的网络和端口。直流需要两端的实际接触范围、源和负载方向、各端口电流以及确认过的镀铜厚度。通孔直径按成品内径处理，KiCad 通孔器件默认从顶面接触。偏心孔的定位点是孔心，铜盘中心另记为 `land_at_mm`。磁场任务的端口方向决定互感符号，外部器件、封装和线缆的回路贡献需要另外建模，见[磁场说明](magnetic.md)。

### 选中网络后保留什么

| 对象 | 处理与限制 |
|---|---|
| 直流与磁场 | 只网格化所选网络，保留其全部铜和孤岛。异网、未分配铜、钻孔和未知范围仍参与接触检查。不会自动合并同名孤岛、替短接片接线或推断外部回路。 |
| 焊盘与孔 | 支持常用圆、矩形、圆角矩形、椭圆和部分由多边形、实心圆或直线笔画构成的自定义焊盘。纯锡膏开窗不作端子。无名铜仍参与筛查。机械孔从完整包住它的已保存填充中扣除。边界交叠和不确定的铜环保守拒算。 |
| 镀槽 | 轴向直流模型采用实际槽轴和孔径。成品孔径为 d、直边长度为 L、镀厚为 t，镀铜截面积为 πt(d+t)+2tL。薄壁模型和磁场模型遇到选中网内的槽孔会返回 `slot_model`。盲埋孔不作普通通孔计算。 |
| 弧线与板框 | 按起点、中点和终点求弧长，中心线离散弦高上限为 0.1 µm。仅板框允许唯一配对、间隙至多 0.1 µm 的端点闭合，间距记入 `profile_joins`。铜走线不做吸附。板内开口必须闭合且互不相交。 |
| 铺铜和禁布区 | 已保存的填充才可证明有铜。缺少填充、自交设计边界或填充越界时，保留影响范围。保留区按所属层和禁用的对象类别筛查。 |
| 信号与眼图 | 同一份板上检查信号、相邻参考铜、净空、过孔和板边。含弯折或分支时用 `route` 查看区段、阻挡点、总长和覆盖率。弧长计入总长，未建模的圆弧不算已覆盖长度。只有满足条件的直线窗口才有相应局部阻抗或 S 参数。 |

独立的 `read_kicad` 和部分单模型命令保留原来的严格输入限制。带器件工程请从 `pcbphys.board` 进入。这里的筛查只针对请求所需的几何和边界条件，不能替代整板制造规则检查。

## 第三步，控制网格和拒算

直流及磁场任务可在请求内加入以下字段。命令行的 `--auto-mesh MAX_NODES` 或 Python 的 `board.with_auto_mesh(task, max_nodes=1600000)` 可一次应用到多个适用任务。

```json
{
  "auto_mesh": true,
  "settings": {
    "levels": 2,
    "max_nodes": 1600000,
    "relative_tolerance": 0.01,
    "absolute_tolerance_ohm": 1e-7
  }
}
```

- 节点数上限按每次求解生效，默认 250000，最高 2000000。命令行可替换未指定的默认上限。任务里已经写明的更小上限始终生效。节点数不能直接换算成内存上限，端口、稀疏分解和磁场网格也需要内存。
- 开启后最多四次尝试，含孔周离散预检。程序可增加孔周边数、改变初始边长和局部加密轮数。遇到预算不足最多两次增大起始边长。每次正式求解保留原有激励、层级数、误差容限、守恒和支路校验。几何、材料或端口错误不会触发换网格重试。
- `auto_mesh: false` 禁用重试。显式 `adaptive_passes: 0`、单层级和 `shell` 保持固定策略。省略 `auto_mesh` 时沿用轻量重试，见[网格说明](board.md#孔多铺铜面积大的板如何设置网格)。
- 在 `analyses.<名称>.mapping.mesh_attempts` 查看每次设置、节点数或失败原因。`unresolved_branch` 可带过孔坐标、激励端口、变化量与限值。网格不稳定的位置用于数值排查，不能直接认定为设计缺陷。
- 读取 `status` 后再读结果。只有 `ok` 的任务才可把数值反馈给优化器。`abstain` 表示证据不足，不能赋零压降或零耦合。某个任务成功也不等于整板满足指标。只有给定阈值才有相应的合格性判断。报告不能证明实物已经通过测试。

## DC-DC 热回路与改线建议

在 `analyses` 中增加一项 `power_loop`。以下示例假定 Buck 的 VIN 和 PGND 分别由两段板内铜连接。每个端口都沿该支路的实际电流方向填写，每个焊盘只用一次。Boost 应按实际换流路径选取输出电容与开关、整流器件的焊盘。各端口的正负端必须通过板内铜导通，不能跨过器件。

```json
{
  "kind": "power_loop",
  "contacts": [
    {"id": "in", "pad_id": "CIN.1"},
    {"id": "vin", "pad_id": "U1.1"},
    {"id": "pgnd", "pad_id": "U1.2"},
    {"id": "return", "pad_id": "CIN.2"}
  ],
  "ports": [
    {"id": "feed", "positive": "in", "negative": "vin"},
    {"id": "back", "positive": "pgnd", "negative": "return"}
  ],
  "plating_um": 25,
  "max_loop_nh": 8,
  "switch_node": "SW",
  "sensitive_nets": ["FB", "ADC"],
  "reference_net": "GND",
  "clearance_mm": 1.0,
  "crosstalk": {"max_gap_mm": 1.0},
  "reference_ohm": 50,
  "sweep": {"stop_hz": 900000000, "points": 51}
}
```

- `result.port_order` 给出 `partial_nh` 的行列顺序。对角线为支路自感，非对角线为带符号的互感。各端口按同一单位电流激励，`loop_nh = self_sum_nh + mutual_sum_nh`，互项已包含对称的两项。`dc_resistance_ohm` 是该组合的总直流电阻。仅计入固定直流分流下的板内铜和孔筒，排除外部闭合路径、器件及封装寄生。未给 `max_loop_nh` 时返回 `not_evaluated`，预算落在数值变化范围内时返回 `inconclusive`。
- 同时省略 `switch_node` 和 `sensitive_nets` 可只算电感。耦合筛查默认采用 50 Ω 匹配端口，扫频 0 至 1 GHz 共 101 点。`crosstalk.max_gap_mm` 控制搜索净距，`clearance_mm` 控制两线外侧的参考面余量。查看 `result.crosstalk.segments` 和按敏感网索引的 `nearest_by_net`。每段的 `peak_abs` 取 NEXT 和 FEXT 幅度比的最大值，不能直接换算成采样脚电压。未找到同层平行段时没有峰值。若有区段拒算，检查 `excluded` 与坐标标记，整体为 `abstain`。独立电感检查已确认的超限仍保留。
- `board.solve()` 顶层的 `recommendations` 与 HTML 共用一份建议。`error` 对应超限，`warning` 提示几何或局部耦合复查，`info` 用于模型和数值提示。依据中的 `analysis` 可回查原任务。`at_mm` 取标记点、区段中点或观测端，无坐标依据时为 `null`。补孔半径仅在请求给出距离约束时使用。差分补长按几何等长估计，需另行复算时延。所有建议均须通过净距和连通性检查后再用于改板。

## 复核

```sh
python -m pytest tests/test_board_kicad_layout.py tests/test_board_mesh_policy.py
```

用例包括旋转偏心焊盘、同号或空号端点、跨层机械孔、镀槽解析电阻、近远障碍、曲线覆盖率、节点耗尽和严格容差拒算。设置 `PCBPHYS_TEST_CORE` 指向本机 C++ 库可同时复核原生后端。
